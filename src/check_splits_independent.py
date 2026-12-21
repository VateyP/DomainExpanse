"""Independent audit of the sealed held-out set and the development splits. Imports nothing from this project's other scripts (no config, split_tools, baselines).
Checks: (H) SHA-256 gates: sealed_heldout.csv, dev_splits.csv and dev_set.csv match the values frozen in docs/analysis_plan.md; (S) the sealed file carries identifiers only (domain, position, mutant, regime), no scores; sealed vs development: every raw single is in exactly one of the two, no sealed item is in dev_set.csv or dev_splits.csv,
sealed C domains are whole and share no Pfam clan/family or CATH topology with any development domain, sealed B groups are whole and no sealed B (domain, position) appears in development, sealed A variants are not at a sealed B position;
(A) every development variant is in exactly one fold; (B) no (domain, position) is in more than one fold; (C) no domain is in more than one fold, and no shared label links a test domain to a training domain (C-whole and C-30: domain disjointness);
(G) the baseline and evaluation code cannot read the sealed file and cannot import final_eval (static scans of all sources, runtime attempts), final_eval.py does not import the guard, refuses without --confirm without touching the run log, and passes its synthetic self-test; (B0) the pair-mean baseline is recomputed with separate plain-Python code for the development domains with the fewest and the most variants in every regime and compared with the logged rho.
Inputs: data/processed/{sealed_heldout,dev_set,dev_splits,domain_labels}.csv; the raw ProteinGym CSVs (singles = mutant without ':'); docs/analysis_plan.md (frozen hashes); results/baselines_per_domain.csv (logged B0 values); the baseline scripts' source text.
Output: printed report (log: results/logs/check_splits_independent.txt); exit status 1 if any check fails. Writes no data file. Includes corruption self-tests (in-memory copies) that must be caught."""
import csv, glob, hashlib, math, os, re, subprocess, sys
from collections import defaultdict
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = lambda *a: os.path.join(ROOT, *a)
REGIMES = {"A": "fold_A", "B": "fold_B", "C_primary": "fold_C_primary", "C_whole": "fold_C_whole", "C_30": "fold_C_30"}
SINGLE = re.compile(r"^[A-Z]\d+[A-Z]$")
GUARDED_SCRIPTS = ["baselines.py", "baseline_metrics.py", "baseline_bootstrap.py", "baseline_figure.py", "evaluate.py", "compare_baselines.py", "config.py"]

def read_csv(path):
    with open(path, newline="") as f: return list(csv.DictReader(f))
sha = lambda path: hashlib.sha256(open(path, "rb").read()).hexdigest()
key = lambda r: (r["DMS_filename"], r["mutant"])

def load_inputs():
    dev = read_csv(P("data/processed/dev_splits.csv")); dev_set = read_csv(P("data/processed/dev_set.csv")); sealed = read_csv(P("data/processed/sealed_heldout.csv")); raw = {}
    for p in sorted(glob.glob(P("data/raw/DMS_ProteinGym_substitutions/*Tsuboyama_2023*.csv"))):
        fn = os.path.basename(p)
        for r in read_csv(p):
            if ":" not in r["mutant"] and SINGLE.match(r["mutant"]): raw[(fn, r["mutant"])] = float(r["DMS_score"])
    fn_of = {}
    for (fn, m) in raw: fn_of[re.sub(r"_Tsuboyama_2023_.*", "", fn)] = fn
    for r in sealed: r["DMS_filename"] = fn_of.get(r["domain"], ""); r["sealed_regime"] = r["regime"]        # the sealed file has identifiers only; the filename and the regime alias are derived here
    return dev, dev_set, sealed, raw

def labels_by_domain():
    L = {}
    for r in read_csv(P("data/processed/domain_labels.csv")):
        L[r["domain"]] = {x.split(":")[0] for x in r["pfam_clan"].split(";") if x} | {"CATH:" + x for x in r["cath_topology_T"].split(";") if x}     # clan id, or family id when no clan; CATH topology
    return L

def check_hashes():
    plan = open(P("docs/analysis_plan.md")).read(); errs = []; out = []
    for name in ["sealed_heldout", "dev_splits", "dev_set"]:
        m = re.search(name + r"\.csv`[^\n]*?sha256 `([0-9a-f]{64})`", plan)
        if not m: errs.append(f"H: no frozen sha256 for {name}.csv in the plan"); continue
        actual = sha(P("data/processed", name + ".csv")); out.append(f"{name}.csv {actual[:16]}... {'matches' if actual == m.group(1) else 'DIFFERS from'} the plan")
        if actual != m.group(1): errs.append(f"H: {name}.csv sha256 differs from the plan ({actual} vs {m.group(1)})")
    return errs, out

SEALED_COLUMNS = ["domain", "position", "mutant", "regime"]

def check_sealed_format(header):
    """The sealed file must carry identifiers only: exactly domain, position, mutant, regime (no score, no filename, no group)."""
    return [] if header == SEALED_COLUMNS else [f"S: the sealed file's columns are {header}, expected exactly {SEALED_COLUMNS} (identifiers only, no scores)"]

def check_sealed(sealed, dev_set, dev, raw, L):
    errs = []; sk = [key(r) for r in sealed]; dk = [key(r) for r in dev_set]; vk = [key(r) for r in dev]
    if len(set(sk)) != len(sk): errs.append("S: duplicated keys inside the sealed file")
    if len(set(dk)) != len(dk): errs.append("S: duplicated keys inside dev_set.csv")
    if set(sk) & set(dk): errs.append(f"S: {len(set(sk) & set(dk))} sealed items appear in dev_set.csv")
    if set(sk) & set(vk): errs.append(f"S: {len(set(sk) & set(vk))} sealed items appear in dev_splits.csv")
    if set(dk) != set(vk): errs.append("S: dev_set.csv and dev_splits.csv hold different variants")
    if set(sk) | set(dk) != set(raw) or len(sk) + len(dk) != len(raw): errs.append(f"S: sealed + dev ({len(sk)} + {len(dk)}) does not equal the raw singles ({len(raw)}) exactly once each")
    if any(r["DMS_filename"] == "" for r in sealed): errs.append("S: a sealed domain has no raw file")
    badpos = [r for r in sealed if r["position"] != r["mutant"][1:-1]]
    if badpos: errs.append(f"S: {len(badpos)} sealed rows whose position does not match the mutant")
    dev_doms = {r["domain"] for r in dev_set}; dev_pos = {(r["domain"], r["position"]) for r in dev_set}
    byreg = defaultdict(list)
    for r in sealed: byreg[r["sealed_regime"]].append(r)
    c_doms = {r["domain"] for r in byreg["C"]}; info = [f"sealed variants by regime: " + ", ".join(f"{k} {len(v):,}" for k, v in sorted(byreg.items())) + f"; sealed total {len(sealed):,}; development {len(dev_set):,}; raw {len(raw):,}"]
    if c_doms & dev_doms: errs.append(f"S: sealed C domains also in development: {sorted(c_doms & dev_doms)}")
    for d in c_doms:                                                  # whole domains
        n_raw = sum(1 for k in raw if k[0].startswith(d + "_" + "Tsuboyama_2023")); n_s = sum(1 for r in byreg["C"] if r["domain"] == d)
        if n_raw != n_s: errs.append(f"S: sealed C domain {d} is not whole ({n_s} of {n_raw} variants sealed)")
    leaks = [(a, b, sorted(L[a] & L[b])) for a in sorted(c_doms) for b in sorted(dev_doms) if L[a] & L[b]]
    if leaks: errs.append(f"S: {len(leaks)} sealed-C/development domain pairs share a Pfam clan/family or CATH topology, e.g. {leaks[:2]}")
    info.append(f"sealed C: {len(c_doms)} whole domains; {len(c_doms) * len(dev_doms):,} sealed/development domain pairs examined, {len(leaks)} share a label")
    b_groups = {(r["domain"], r["position"]) for r in byreg["B"]}; shared_pos = b_groups & dev_pos
    if shared_pos: errs.append(f"S: {len(shared_pos)} sealed B (domain, position) groups also appear in development, e.g. {sorted(shared_pos)[:2]}")
    all_by_pos = defaultdict(int)
    for (fn, m) in raw: all_by_pos[(re.sub(r"_Tsuboyama_2023_.*", "", fn), m[1:-1])] += 1
    for g in b_groups:
        if sum(1 for r in byreg["B"] if (r["domain"], r["position"]) == g) != all_by_pos[g]: errs.append(f"S: sealed B group {g} is not whole")
    a_at_b = [r for r in byreg["A"] if (r["domain"], r["position"]) in b_groups]
    if a_at_b: errs.append(f"S: {len(a_at_b)} sealed A variants lie at a sealed B position")
    info.append(f"sealed B: {len(b_groups)} whole (domain, position) groups, {len(shared_pos)} also in development; sealed A: {len(byreg['A']):,} variants, {len(a_at_b)} at a sealed B position")
    return errs, info

def check_A(dev, raw):
    errs = []; keys = [key(r) for r in dev]
    if len(set(keys)) != len(keys): errs.append(f"A: {len(keys) - len(set(keys))} duplicated (file, mutant) rows in dev_splits.csv")
    if not set(keys) <= set(raw): errs.append(f"A: {len(set(keys) - set(raw))} dev_splits rows are not raw singles")
    bad = [r["fold_A"] for r in dev if r["fold_A"] not in {"0", "1", "2", "3", "4"}]
    if bad: errs.append(f"A: {len(bad)} rows with a missing or out-of-range fold")
    cnt = defaultdict(int)
    for r in dev: cnt[r["fold_A"]] += 1
    return errs, f"development rows {len(dev):,}; unique keys {len(set(keys)):,}; each in exactly one fold; fold sizes {dict(sorted(cnt.items()))}"

def groups_in_multiple_folds(S, col, keyf):
    seen = defaultdict(set)
    for r in S: seen[keyf(r)].add(r[col])
    return {k: v for k, v in seen.items() if len(v) > 1}, len(seen)

def check_B(dev):
    multi, n = groups_in_multiple_folds(dev, "fold_B", lambda r: (r["domain"], r["position"]))
    return ([f"B: {len(multi)} (domain, position) pairs appear in more than one fold, e.g. {list(multi.items())[:2]}"] if multi else []), f"{n:,} (domain, position) groups, each in exactly one fold" if not multi else f"{n:,} groups"

def check_C(dev, L):
    errs = []; info = []; dom_fold = {}
    for col in ["fold_C_primary", "fold_C_whole", "fold_C_30"]:
        multi, n = groups_in_multiple_folds(dev, col, lambda r: r["domain"])
        if multi: errs.append(f"{col}: {len(multi)} domains appear in more than one fold: {list(multi)[:3]}")
        info.append(f"{col}: {n} domains, each in exactly one fold" if not multi else f"{col}: FAIL")
    for r in dev: dom_fold[r["domain"]] = r["fold_C_primary"]
    doms = sorted(dom_fold); cross = same = 0; leaks = []
    for i, a in enumerate(doms):
        for b in doms[i + 1:]:
            shared = L[a] & L[b]
            if dom_fold[a] != dom_fold[b]:
                cross += 1
                if shared: leaks.append((a, b, sorted(shared)))
            elif shared: same += 1
    if leaks: errs.append(f"C primary: {len(leaks)} domain pairs on opposite sides share a label, e.g. {leaks[:3]}")
    info.append(f"C primary label check: {cross:,} train/test domain pairs examined, {len(leaks)} share a Pfam clan/family or CATH topology; {same} same-fold pairs do share a label (expected: bundles are kept together)")
    return errs, info

def check_guard():
    errs = []; info = []
    for f in GUARDED_SCRIPTS:
        t = open(P("src", f)).read()
        if re.search(r"sealed_heldout|SEALED_FILE", t): errs.append(f"G: {f} names the sealed file")
    info.append(f"static scan: none of {len(GUARDED_SCRIPTS)} scripts ({', '.join(GUARDED_SCRIPTS)}) names the sealed file")
    code = "import sys; sys.path.insert(0, %r); import baselines, pandas as pd\ntry:\n    pd.read_csv(%r); print('READ')\nexcept PermissionError:\n    print('BLOCKED')" % (P("src"), P("data/processed/sealed_heldout.csv"))
    r = subprocess.run([sys.executable, "-I", "-c", code], capture_output=True, text=True)
    if "BLOCKED" not in r.stdout: errs.append(f"G: a read of the sealed file from code that imports baselines was not blocked ({r.stdout.strip()} {r.stderr.strip()[-100:]})")
    info.append(f"runtime test: reading the sealed file after importing baselines -> {r.stdout.strip()}")
    may_open = {"seal_heldout.py", "check_splits_independent.py", "final_eval.py"}; mention_only = {"no_sealed.py", "write_plan.py", "reconcile_bundle.py"}       # may open it / may only mention it in text
    token = re.compile(r"sealed_heldout|SEALED_FILE"); namers = []; opener_lines = []
    for f in sorted(glob.glob(P("src", "*.py"))):
        base = os.path.basename(f); lines = open(f).read().split("\n")
        if any(token.search(l) for l in lines): namers.append(base)
        if base in mention_only: opener_lines += [f"{base}:{i + 1}" for i, l in enumerate(lines) if token.search(l) and re.search(r"read_|open\(|PROCESSED|Path\(|sha256\(", l) and base != "no_sealed.py"]
    if set(namers) - may_open - mention_only: errs.append(f"G: scripts other than {sorted(may_open | mention_only)} name the sealed file: {sorted(set(namers) - may_open - mention_only)}")
    if opener_lines: errs.append(f"G: a mention-only script appears to open the sealed file: {opener_lines}")
    info.append(f"scripts in src/ that name the sealed file: {namers}; may open it: {sorted(may_open)}; may only mention it in text (no open/read on the same line, checked): {sorted(mention_only)}")
    fe = open(P("src", "final_eval.py")).read()
    if re.search(r"^\s*(import|from)\s+(no_sealed|baselines)\b", fe, flags=re.M): errs.append("G: final_eval.py imports the guard or baselines")
    for f in GUARDED_SCRIPTS + ["dev_splits.py", "sealed_vs_dev_descriptive.py"]:
        if re.search(r"\bfinal_eval\b", open(P("src", f)).read()): errs.append(f"G: {f} refers to final_eval")
    r = subprocess.run([sys.executable, "-I", "-c", "import sys; sys.path.insert(0, %r); import baselines\ntry:\n    import final_eval; print('IMPORTED')\nexcept ImportError:\n    print('BLOCKED')" % P("src")], capture_output=True, text=True)
    if "BLOCKED" not in r.stdout: errs.append(f"G: final_eval could be imported from guarded code ({r.stdout.strip()} {r.stderr.strip()[-100:]})")
    info.append(f"runtime test: importing final_eval after importing baselines -> {r.stdout.strip()}")
    log = P("results/final_eval_runs.log"); before = os.path.exists(log) and open(log).read()
    r = subprocess.run([sys.executable, "-I", P("src", "final_eval.py")], capture_output=True, text=True); after = os.path.exists(log) and open(log).read()
    if r.returncode != 2 or before != after: errs.append(f"G: final_eval.py without --confirm did not refuse cleanly (exit {r.returncode}) or changed the run log")
    info.append(f"final_eval.py without --confirm: exit {r.returncode}, run log {'unchanged' if before == after else 'CHANGED'} ({'present' if os.path.exists(log) else 'absent'})")
    r = subprocess.run([sys.executable, "-I", P("src", "final_eval.py"), "--self-test"], capture_output=True, text=True)
    if r.returncode != 0: errs.append(f"G: final_eval.py --self-test failed: {r.stdout.strip()}")
    info.append(f"final_eval.py --self-test (synthetic data only): exit {r.returncode}")
    return errs, info

def spearman(x, y):
    def ranks(v):
        order = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]: j += 1
            for k in range(i, j + 1): r[order[k]] = (i + j) / 2 + 1
            i = j + 1
        return r
    rx, ry = ranks(x), ranks(y); mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry)); den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry)); return num / den

def b0_rho(S, raw, regime_col, domains):
    """Pair-mean baseline, written separately from src/baselines.py: dictionaries, no pandas."""
    rows = [(r["domain"], r["DMS_filename"], r["mutant"], r[regime_col]) for r in S]; out = {}
    for f in sorted({r[3] for r in rows}):
        pair, mt, tot = defaultdict(lambda: [0.0, 0]), defaultdict(lambda: [0.0, 0]), [0.0, 0]
        for d, fn, m, fold in rows:
            if fold == f: continue
            y = raw[(fn, m)]; k = (m[0], m[-1]); pair[k][0] += y; pair[k][1] += 1; mt[m[-1]][0] += y; mt[m[-1]][1] += 1; tot[0] += y; tot[1] += 1
        for d, fn, m, fold in rows:
            if fold != f or d not in domains: continue
            k = (m[0], m[-1]); p = pair[k][0] / pair[k][1] if pair[k][1] else (mt[m[-1]][0] / mt[m[-1]][1] if mt[m[-1]][1] else tot[0] / tot[1])
            out.setdefault(d, []).append((raw[(fn, m)], p))
    return {d: spearman([a for a, b in v], [b for a, b in v]) for d, v in out.items()}

def check_B0(dev, raw):
    cnt = defaultdict(int)
    for r in dev: cnt[r["domain"]] += 1
    doms = [min(sorted(cnt), key=cnt.get), max(sorted(cnt), key=cnt.get)]           # rule fixed beforehand: fewest and most development variants
    logged = {(r["regime"], r["method"], r["subset"], r["domain"]): float(r["rho"]) for r in read_csv(P("results/baselines_per_domain.csv"))}; errs = []; lines = []
    for reg, col in REGIMES.items():
        new = b0_rho(dev, raw, col, set(doms))
        for d in doms:
            old = logged[(reg, "B0 pair mean", "all", d)]; diff = abs(new[d] - old); lines.append(f"{reg:10s} {d:12s} independent rho {new[d]:+.10f} | logged {old:+.10f} | |diff| {diff:.2e}")
            if diff > 1e-9: errs.append(f"B0 {reg} {d}: independent {new[d]:.12f} vs logged {old:.12f}")
    return errs, doms, lines

def run_data_checks(dev, dev_set, sealed, raw, L):
    errs = []
    e, i = check_sealed(sealed, dev_set, dev, raw, L); errs += e; [print("S:", x) for x in i]
    e, i = check_A(dev, raw); errs += e; print("A:", i)
    e, i = check_B(dev); errs += e; print("B:", i)
    e, i = check_C(dev, L); errs += e; [print("C:", x) for x in i]
    return errs

def self_test(dev, dev_set, sealed, raw, L):
    """Prove the checks can fail: corrupt copies in memory and confirm each corruption is caught."""
    import contextlib, io
    def quiet(dev2, dev_set2, sealed2, L2=L):
        with contextlib.redirect_stdout(io.StringIO()): return run_data_checks(dev2, dev_set2, sealed2, raw, L2)
    cp = lambda X: [dict(r) for r in X]; res = {}
    d1 = cp(dev_set) + [dict(sealed[0])]; res["a sealed item copied into dev_set.csv (sealed leakage)"] = any("S:" in e for e in quiet(dev, d1, sealed))
    d2 = cp(dev) + [dict(dev[0], **{k: sealed[0][k] for k in ["domain", "DMS_filename", "mutant", "position"]}, fold_A="0", fold_B="0")]; res["a sealed variant copied into dev_splits.csv"] = any("S:" in e for e in quiet(d2, dev_set, sealed))
    sb = next(r for r in sealed if r["sealed_regime"] == "B")
    d3 = cp(dev_set) + [dict(domain=sb["domain"], DMS_filename=sb["DMS_filename"], mutant=("X" + sb["position"] + "Y"), position=sb["position"])]; res["a development variant at a sealed B position"] = any("S:" in e for e in quiet(dev, d3, sealed))
    sc = next(r for r in sealed if r["sealed_regime"] == "C"); L2 = {k: set(v) for k, v in L.items()}; some_dev = next(iter({r["domain"] for r in dev_set})); L2[some_dev] = L2[some_dev] | L2[sc["domain"]]
    res["a development domain given a label of a sealed C domain"] = any("share a Pfam clan" in e for e in quiet(dev, dev_set, sealed, L2))
    d5 = cp(dev); d5[0]["fold_B"] = str((int(d5[0]["fold_B"]) + 1) % 5); res["a variant moved to another fold inside a (domain, position) group (B)"] = any(e.startswith("B:") for e in quiet(d5, dev_set, sealed))
    d6 = cp(dev); fd = d6[0]["domain"]; k = 0
    for r in d6:
        if r["domain"] == fd and k < 5: r["fold_C_primary"] = str((int(r["fold_C_primary"]) + 1) % 5); k += 1
    res["one development domain split across folds (C)"] = any("more than one fold" in e for e in quiet(d6, dev_set, sealed))
    d7 = cp(dev); a = next(r for r in d7 if r["domain"] == fd); other = next(d for d in L if d != fd and L[d] & L[fd] and any(r["domain"] == d and r["fold_C_primary"] == a["fold_C_primary"] for r in d7))
    for r in d7:
        if r["domain"] == other: r["fold_C_primary"] = str((int(r["fold_C_primary"]) + 1) % 5)
    res["a label-sharing domain moved across the C boundary"] = any("share a label" in e for e in quiet(d7, dev_set, sealed))
    res["one raw single dropped from dev_splits.csv (A and S)"] = any(e.startswith(("A:", "S:")) for e in quiet(cp(dev)[1:], cp(dev_set)[1:], sealed))
    res["a score column present in the sealed file header"] = bool(check_sealed_format(SEALED_COLUMNS + ["DMS_score"]))
    res["the sealed file header missing the regime column"] = bool(check_sealed_format(SEALED_COLUMNS[:3]))
    for k, v in res.items(): print(f"  self-test: {k}: {'caught' if v else 'NOT CAUGHT'}")
    return [f"self-test not caught: {k}" for k, v in res.items() if not v]

def main():
    errs = []
    e, i = check_hashes(); errs += e; [print("H:", x) for x in i]
    dev, dev_set, sealed, raw = load_inputs(); L = labels_by_domain()
    errs += check_sealed_format(open(P("data/processed/sealed_heldout.csv")).readline().strip().split(","))
    errs += run_data_checks(dev, dev_set, sealed, raw, L)
    e, i = check_guard(); errs += e; [print("G:", x) for x in i]
    e, doms, lines = check_B0(dev, raw); errs += e; print("B0 independent recomputation, domains", doms, "(fewest and most development variants)"); [print("  " + x) for x in lines]
    print("\nself-tests (corrupted in-memory copies; the real files are untouched):"); errs += self_test(dev, dev_set, sealed, raw, L)
    print("\nRESULT:", "ALL CHECKS PASSED" if not errs else "FAILED"); [print("  -", e) for e in errs]
    sys.exit(1 if errs else 0)

if __name__ == "__main__":
    main()

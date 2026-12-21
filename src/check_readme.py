"""Day 13: check a README draft against the project files. Reads the draft and saved files only; changes nothing; nothing is modelled, scored or downloaded; the sealed identifier file is not opened (guard in no_sealed.py).

WHAT:  (1) PATHS    every path written in backticks or in a link must exist (relative to the repository root).
       (2) NUMBERS  the two tables (development scores with the leakage gap; sealed scores) are compared cell by cell with results/model_comparison.csv and results/final_eval_summary.csv (three decimals);
                    counts and statements (56 development domains, 11,341 sealed variants, 17.2%, 65,887, 64, 8 sealed C domains, 270 runs, number of C components, the position-mean and recall statements,
                    the sealed-run date) are recomputed from saved files.
       (3) FACTS    the sealed predictions still have the hashes recorded when the sealed run started; model and split scripts changed after that run (file times); licence fields of ESM-2 and 3Dmol.js;
                    the viewer starts from the repository root at /viewer/ and has no download button; the subtitle and the "not peer reviewed" label required by the brief; the pip packages in environment.yml.
       Each line is OK, FLAG (the draft disagrees with a file, or a statement has no file behind it) or INFO (a fact to read). Exit code 1 if any FLAG.
Inputs:  the README draft (--file), results/*.csv, results/final_eval_runs.log, docs/analysis_plan.md, environment.yml, viewer/, ../PROJECT_BRIEF.md.
Outputs: results/logs/check_readme.txt (the printout).
Usage:   python -I src/check_readme.py [--file ../README_skeleton.md]"""
import argparse, functools, hashlib, pathlib, re, sys, threading, time, urllib.request
from datetime import datetime, timezone
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import RESULTS, ROOT
import no_sealed; no_sealed.install()

OUT, FLAGS = [], []
def say(kind, text):
    OUT.append(f"{kind:5} {text}"); print(OUT[-1])
    if kind == "FLAG": FLAGS.append(text)
def f3(x): return f"{x:.3f}"
def g3(x): return f"{x:+.3f}"
def nums(line): return re.findall(r"[+-]?\d+\.\d+", line)

def section(text, n):
    m = re.search(rf"^## {n}\..*?(?=^## \d+\.|\Z)", text, re.S | re.M); return m.group(0) if m else ""

def check_paths(text, root):
    body = re.sub(r"```.*?```", "", text, flags=re.S); found = set()
    for t in re.findall(r"`([^`\n]+)`", body) + re.findall(r"\]\(([^)\s]+)\)", body):
        t = t.strip()
        if t.startswith(("http", "doi")) or " " in t or "[" in t or "*" in t: continue
        if "/" in t or re.search(r"\.(py|csv|md|png|ipynb|yml|json|txt|log)$", t): found.add(t)
    for t in sorted(found):
        p = root / t
        say("OK" if p.exists() else "FLAG", f"path {t}: " + ("exists" if p.exists() else "NOT FOUND from the repository root"))

def check_tables(text):
    mc = pd.read_csv(RESULTS / "model_comparison.csv").set_index("model"); fs = pd.read_csv(RESULTS / "final_eval_summary.csv")
    s2 = section(text, 2); rows = {l.split("|")[1].strip().split(" ")[0]: l for l in s2.splitlines() if re.match(r"\| (B0|M1|M2)\b", l)}
    for m in ("B0", "M1", "M2"):
        r = mc.loc[m]; exp = [f3(r.rho_mean_A), f3(r.rho_mean_B), f3(r.rho_mean_C_primary), g3(r.leakage_gap_A_minus_C_primary)] + ([f3(r.gap_ci_lo), f3(r.gap_ci_hi)] if m != "B0" else [])
        got = nums(rows[m]) if m in rows else []
        got = [x.lstrip("+") if i < 3 else x for i, x in enumerate(got)][:len(exp)]
        ok = got == exp; say("OK" if ok else "FLAG", f"table 2, {m}: draft {got} vs model_comparison.csv {exp}")
        if m == "M2":
            diff = r.rho_mean_A - r.rho_mean_C_primary
            say("INFO", f"M2 gap from unrounded means {diff:.4f} (saved gap {r.leakage_gap_A_minus_C_primary:.4f}): the rounded A and C differ by {float(f3(r.rho_mean_A)) - float(f3(r.rho_mean_C_primary)):.3f}, the gap is the difference of the unrounded means, so +0.109 is right and 0.110 would be wrong")
    s3 = section(text, 3)
    for m in ("M1", "M2"):
        l = next((x for x in s3.splitlines() if x.startswith(f"| {m} ")), ""); got = nums(l)
        exp = [f3(fs[(fs.model == m) & (fs["subset"] == "all") & (fs.regime == r)].rho_mean.iloc[0]) for r in ("A", "B", "C")]
        say("OK" if got == exp else "FLAG", f"table 3 (sealed), {m}: draft {got} vs final_eval_summary.csv {exp}")
    return mc, fs

def check_counts(text, mc, fs):
    S = pd.read_csv(RESULTS / "sealed_summary.csv").set_index("regime"); sealed = int(S.loc["total sealed", "variants"]); dev = int(S.loc["development", "variants"])
    def has(s): return s in text
    say("OK" if has(f"{sealed:,} variants ({S.loc['total sealed', 'share_of_all'] * 100:.1f}%)") else "FLAG", f"sealed set {sealed:,} variants, {S.loc['total sealed', 'share_of_all'] * 100:.1f}% (sealed_summary.csv)")
    say("OK" if has(f"{sealed + dev:,} single substitutions") and has("64 stability assays") else "FLAG", f"{sealed + dev:,} single substitutions in {int(S.loc['total sealed', 'domains'])} domains (sealed_summary.csv)")
    n_dom = int(S.loc["development", "domains"]); say("OK" if has(f"over {n_dom} development domains") else "FLAG", f"{n_dom} development domains (sealed_summary.csv)")
    say("OK" if int(S.loc["C", "domains"]) == 8 and has("8 domains") else "FLAG", f"sealed C: {int(S.loc['C', 'domains'])} domains, {int(S.loc['C', 'variants']):,} variants; sealed B: {int(S.loc['B', 'variants']):,} variants (draft: about 2,000)")
    rc = pd.read_csv(RESULTS / "m1_run_counts.csv"); tot = int(rc.outer_fold_runs.sum()); g = rc.groupby("group", sort=False).outer_fold_runs.sum().to_dict()
    say("INFO", f"270 outer-fold runs: the saved total is {tot}, but it counts every run, including the canary and diagnostic runs; real M1 + real M2 are {g.get('real M1', 0) + g.get('real M2', 0)}; by group {g}")
    comp = pd.read_csv(RESULTS / "dev_components.csv"); plan = (ROOT / "docs" / "analysis_plan.md").read_text()
    say("FLAG" if "26 components" in text else "OK", f"components: dev_components.csv has {len(comp)} bundles for the {n_dom} development domains (regime C primary); the number 26 is from the archived 64-domain design (analysis_plan.md: '26 components' in the Day 3 section) - draft says 26")
    bm = pd.read_csv(RESULTS / "baselines_metrics.csv"); m1 = pd.read_csv(RESULTS / "m1_metrics.csv")
    pm = bm[(bm.method.str.startswith("POS_MEAN")) & (bm.regime == "A") & (bm["subset"] == "all")].rho_mean.iloc[0]; m1A = mc.loc["M1", "rho_mean_A"]
    say("OK" if f3(pm) in text and pm > m1A else "FLAG", f"position-mean diagnostic in A: {f3(pm)} (draft says 0.731, above M1's {f3(m1A)}: {pm > m1A}); M2's A is {f3(mc.loc['M2', 'rho_mean_A'])}, above it")
    for r in ("B", "C_primary"):
        a = m1[(m1.regime == r) & (m1["subset"] == "all")].recall_mean.iloc[0]; b = bm[(bm.method == "B0 pair mean") & (bm.regime == r) & (bm["subset"] == "all")].recall_mean.iloc[0]
        say("OK" if a < b else "FLAG", f"top-10% recall, regime {r}: M1 {f3(a)} vs B0 {f3(b)} (draft: M1 below B0 in B and C)")
    say("FLAG", "statement 'M1's A score is largely a position effect': no saved file tests it (the position-mean diagnostic is only a reference score in A); needs a file behind it or softer wording")
    d = lambda m, r: (mc.loc[m, "rho_mean_" + r], fs[(fs.model == m) & (fs["subset"] == "all") & (fs.regime == r.replace("_primary", ""))].rho_mean.iloc[0])
    say("FLAG" if "matched development" in text else "OK", "sealed-versus-development sentences ('Sealed C matched development C', 'Sealed B was lower'): numbers are "
        + "; ".join(f"{m} C dev {f3(d(m, 'C_primary')[0])} vs sealed {f3(d(m, 'C_primary')[1])}, B dev {f3(d(m, 'B')[0])} vs sealed {f3(d(m, 'B')[1])}" for m in ("M1", "M2"))
        + ". The notebook, the viewer and the limitation 'sealed values must not be compared with development values' keep the two apart (different domains in C)")

def check_facts(text, root):
    log = (RESULTS / "final_eval_runs.log").read_text().splitlines(); start = next(l for l in log if " START " in l); done = next(l for l in log if " DONE " in l)
    t0 = datetime.strptime(start.split()[0], "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc)
    say("OK" if t0.strftime("%Y-%m-%d") == "2026-12-13" and "13 December 2026" in text else "FLAG", f"sealed run: one START ({start.split()[0]}) and one DONE line ({done.split()[0]})")
    for tag, fn in (("predictions_m1", "sealed_predictions_m1.csv"), ("predictions_m2", "sealed_predictions_m2.csv")):
        want = re.search(tag + r"=\S+ sha256=([0-9a-f]{64})", start).group(1); got = hashlib.sha256((RESULTS / fn).read_bytes()).hexdigest()
        say("OK" if want == got else "FLAG", f"{fn}: SHA-256 equals the value logged when the sealed run started")
    late = [f"{p.name} ({datetime.fromtimestamp(p.stat().st_mtime).strftime('%m-%d %H:%M')})" for n in ("train_m1", "train_m2", "features", "features_m2", "predict_sealed", "final_eval", "eval_m1", "eval_m2", "dev_splits", "split_tools", "config", "baselines")
            for p in [ROOT / "src" / f"{n}.py"] if p.exists() and datetime.fromtimestamp(p.stat().st_mtime, timezone.utc) > t0]
    say("INFO" if late else "OK", "model, split and evaluation scripts with a file time after the sealed run started (the file time says a file was saved, not what changed): " + (", ".join(late) if late else "none"))
    rec = pd.read_csv(RESULTS / "esm2_model_record.csv").set_index("field").value
    say("OK" if rec["licence"] == "mit" and "35M" in text and rec["model"].endswith("t12_35M_UR50D") else "FLAG", f"ESM-2: model {rec['model']}, licence field '{rec['licence']}' (esm2_model_record.csv); the citation of the ESM-2 paper is not in any file")
    lib = (root / "viewer" / "lib" / "3Dmol-min.js").read_text()[:200]; lic = (root / "viewer" / "lib" / "3Dmol.LICENSE.txt").read_text()
    say("OK" if "3dmol v3.0.0" in lib and "BSD-3-Clause" in lic and "3Dmol.js 3.0.0 (BSD-3)" in text else "FLAG", "3Dmol.js: file header v3.0.0, licence file says BSD-3-Clause")
    env = (root / "environment.yml").read_text()
    say("OK" if all(p in env for p in ("- pip:", "torch==2.15.0", "transformers==5.27.1", "huggingface_hub==2.7.0", "safetensors==0.8.0")) else "FLAG", "environment.yml lists the four pip packages (not tested by building a new environment)")
    import json
    idx = json.loads((root / "viewer" / "data" / "index.json").read_text())["domains"]; roles = pd.Series([d["split_role"] for d in idx]).value_counts().to_dict()
    say("OK" if roles == {"dev_oof": 56, "sealed_final": 8} else "FLAG", f"viewer index: {roles} (draft: out-of-fold for development domains, final model for the 8 sealed C domains)")
    page = (root / "viewer" / "index.html").read_text()
    say("OK" if not re.search(r"download\s*=|createObjectURL|Blob\(", page) and "No download-CSV button" in text else "FLAG", "viewer has no download button")
    brief = (root.parent / "PROJECT_BRIEF.md").read_text(); sub = re.search(r'Subtitle to use in the README and viewer header: "([^"]+)"', brief).group(1)
    say("OK" if sub in text else "FLAG", f"required subtitle '{sub}' appears in the draft")
    say("OK" if "not peer reviewed" in text.lower() else "FLAG", "the label 'independent project, not peer reviewed' (brief section 1) appears in the draft")
    say("INFO", f"command 'python': {'found at ' + str(pathlib.Path(sys.executable).parent.parent) if False else 'python on this computer is ' + (__import__('shutil').which('python') or 'missing') + ', python3 is ' + (__import__('shutil').which('python3') or 'missing')}; the viewer page's own message uses python3")
    srv = ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(type("Q", (SimpleHTTPRequestHandler,), {"log_message": lambda *a: None}), directory=str(root))); threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        any_pdb = next((root / "viewer" / "structures").glob("*.pdb")).name; codes = {}
        for p in ("viewer/", "viewer/index.html", "viewer/data/index.json", "viewer/lib/3Dmol-min.js", "viewer/structures/" + any_pdb):
            try:
                with urllib.request.urlopen(f"http://127.0.0.1:{srv.server_address[1]}/{p}", timeout=10) as r: r.read(); codes[p] = r.status
            except Exception as e: codes[p] = str(e)[:40]
    finally: srv.shutdown()
    say("OK" if all(v == 200 for v in codes.values()) else "FLAG", f"server started in the repository root: {codes} (draft: open http://localhost:8000/viewer/; the page needs a browser to draw, tested in step 12b-5)")

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0]); ap.add_argument("--file", default=str(ROOT.parent / "README_skeleton.md")); a = ap.parse_args()
    text = pathlib.Path(a.file).read_text(); say("INFO", f"checking {a.file} against the repository at {ROOT}")
    check_paths(text, ROOT); mc, fs = check_tables(text); check_counts(text, mc, fs); check_facts(text, ROOT)
    say("INFO", f"{len(FLAGS)} FLAG line(s)"); (RESULTS / "logs" / "check_readme.txt").write_text("\n".join(OUT) + "\n"); sys.exit(1 if FLAGS else 0)

if __name__ == "__main__":
    main()

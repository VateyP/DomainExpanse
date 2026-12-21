"""Reproducibility check, step 1 (fresh-copy test): can someone who has only the files GitHub would show read, rebuild and view what the README says?

What:    1. copies exactly the files git would upload (tracked, or untracked and not ignored) into a new empty temporary folder, so nothing that is ignored comes along;
         2. compiles every .py file of the copy (a syntax error anywhere is reported);
         3. rebuilds the main figure in the copy with src/main_figure.py and compares the plotted values (results/figures/main_leakage_values.csv) with the stored file in the repository
            (criterion fixed before the run: same columns and rows, every number equal within 1e-9; the picture's hash is reported, not a criterion);
         4. scans the copy for paths a stranger cannot have: references to ignored folders and absolute paths of the author's machine, in the viewer page, the notebook, the docs and the scripts
            (criterion: the viewer page, the notebook, main_figure.py and the docs contain no reference to an ignored folder or machine path, and no script outside the list KEPT_PATH_SCRIPTS holds a machine path; scripts that read the ignored data folders are only counted, because pipeline scripts must read data that the earlier steps create; the kept scripts are listed as INFO);
         5. checks the notebook: it is valid JSON, its saved cells have outputs, and every results/ file it names exists in the copy;
         6. serves the copy's viewer/ on a spare local port, fetches the files the page needs, loads one domain in headless Chrome and counts the strip cells
            (criterion: the number of cells equals the number of positions in the domain's JSON file).
         --self-test damages the copy in five ways (a syntax error; a changed stored value; a results file named by the notebook removed; the domain's viewer file removed; a changed script given the interpreter path back) and checks that each is reported.
         No model is trained, nothing is scored, no data file is read except the saved results, the sealed identifier file is not touched, nothing is committed or uploaded.
Inputs:  the repository folder (the file list comes from git); Google Chrome for part 6.
Outputs: results/logs/check_fresh_copy.txt (no absolute paths). The temporary copy is deleted at the end (--keep leaves it and prints its name).
Run:     python -I src/check_fresh_copy.py [--self-test] [--keep] [--domain CSN4_MOUSE] [--chrome PATH]
"""
import argparse, functools, hashlib, json, pathlib, py_compile, re, shutil, subprocess, sys, tempfile, threading, urllib.request
from http.server import ThreadingHTTPServer, SimpleHTTPRequestHandler
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
IGNORED_PLACES = ["data/processed", "data/raw", "superseded", "results/ui_fix", "results/layout_check", "results/screenshots", "docs/ui_fix_list"]
ABSOLUTE = ["/Users" + "/", "/opt" + "/anaconda3"]     # written in two pieces so that this file does not contain them
# Scripts that keep the author's interpreter path in their header on purpose (the sealed pipeline, the training and evaluation of M1 and M2 and their diagnostics, the split scripts, the model inputs, and five
# scripts that read their results); the README says to replace the path with "python" after activating the environment. Listed as INFO. Any other script that holds a path is a FLAG.
KEPT_PATH_SCRIPTS = set("""final_eval predict_sealed sealed_vs_dev_descriptive archive_first_draw beta_feasibility reconcile_bundle train_m1 train_m2 eval_m1 eval_m2 uncertainty_m1
diag_centred_canary diag_centred_canary_m2 diag_domain_mean diag_global_permutation diag_report diag_report2 canary_report_m2 canary_report_m2_5seed features features_m2 embed_wt
baselines_folds compare_models count_m1_runs check_fold_ranges feature_provenance""".split())
OUT = []


def say(level, text):
    line = f"{level:5s} {text}"; print(line); OUT.append(line)


def file_list():
    r = subprocess.run(["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"], cwd=ROOT, capture_output=True, text=True, check=True)
    return sorted({f for f in r.stdout.split("\0") if f})


def make_copy(files):
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="fresh_copy_")); cp = tmp / "domainexpanse"
    for f in files:
        dst = cp / f; dst.parent.mkdir(parents=True, exist_ok=True); shutil.copy2(ROOT / f, dst)
    return tmp, cp


def part_compile(cp):
    bad = []; files = sorted((cp / "src").glob("*.py"))
    for f in files:
        try: py_compile.compile(str(f), cfile=str(cp / "__pycache__" / (f.name + "c")), doraise=True)
        except py_compile.PyCompileError as e: bad.append(f"{f.name}: {str(e).strip().splitlines()[-1][:120]}")
    ok = not bad; say("OK" if ok else "FLAG", f"2. compile: {len(files)} scripts in the copy, {len(bad)} with a syntax error" + ("" if ok else ": " + "; ".join(bad)))
    return ok


def part_figure(cp, stored_override=None):
    stored = pd.read_csv(ROOT / "results" / "figures" / "main_leakage_values.csv") if stored_override is None else stored_override
    r = subprocess.run([sys.executable, "-I", "src/main_figure.py"], cwd=cp, capture_output=True, text=True, timeout=300)
    if r.returncode != 0: say("FLAG", "3. main figure: main_figure.py failed in the copy: " + (r.stderr.strip().splitlines() or ["no message"])[-1][:200]); return False
    new = pd.read_csv(cp / "results" / "figures" / "main_leakage_values.csv")
    if list(new.columns) != list(stored.columns) or len(new) != len(stored): say("FLAG", f"3. main figure: columns or rows differ ({len(new)} rows against {len(stored)} stored)"); return False
    worst = 0.0; same = True
    for c in stored.columns:
        if pd.api.types.is_numeric_dtype(stored[c]): worst = max(worst, float((new[c] - stored[c]).abs().max()))
        else: same &= bool((new[c].astype(str) == stored[c].astype(str)).all())
    ok = same and worst <= 1e-9
    h = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()[:12]
    png = "picture hash " + ("equal" if h(cp / "results" / "figures" / "main_leakage.png") == h(ROOT / "results" / "figures" / "main_leakage.png") else "differs (reported only)")
    say("OK" if ok else "FLAG", f"3. main figure: rebuilt in the copy; {len(new)} plotted values compared with the stored file, largest difference {worst:.2e}, text columns {'equal' if same else 'DIFFER'}; {png}")
    return ok


def text_files(cp):
    for sub, pat in (("src", "*.py"), ("notebooks", "*.ipynb"), ("docs", "*.md"), ("viewer", "index.html")): yield from sorted((cp / sub).glob(pat))


def part_paths(cp):
    must_be_clean = {"index.html", "results_overview.ipynb", "main_figure.py"} | {p.name for p in (cp / "docs").glob("*.md")}
    bad, info_ignored, info_abs, info_logs, info_kept = [], {}, [], [], []
    for f in text_files(cp):
        t = f.read_text(errors="ignore"); hits = {p: t.count(p) for p in IGNORED_PLACES + ABSOLUTE if p in t}
        if f.name in must_be_clean and hits: bad.append(f"{f.name}: " + ", ".join(f"{p} x{n}" for p, n in hits.items()))
        elif f.suffix == ".py":
            ig = [p for p in hits if p in IGNORED_PLACES]
            if ig: info_ignored[f.name] = ig
            if any(p in hits for p in ABSOLUTE):
                info_abs.append(f.name)
                if f.stem in KEPT_PATH_SCRIPTS: info_kept.append(f.name)
                else: bad.append(f"{f.name}: a path of the author's machine")
    for f in sorted((cp / "results" / "logs").glob("*.txt")):
        if any(p in f.read_text(errors="ignore") for p in ABSOLUTE): info_logs.append(f.name)
    say("OK" if not bad else "FLAG", f"4. paths: viewer page, notebook, main_figure.py, docs and every script not on the kept list {'contain no reference to an ignored folder or an absolute path' if not bad else 'contain: ' + '; '.join(bad)}")
    only_data = [n for n, ig in info_ignored.items() if set(ig) <= {"data/processed", "data/raw"}]
    other = {n: ig for n, ig in info_ignored.items() if n not in only_data}
    say("INFO", f"4. scripts that read or write data/processed or data/raw (created by earlier steps or by the user): {len(only_data)}; scripts that name another ignored place: {len(other)}" + ("" if not other else " (" + "; ".join(f"{n}: {', '.join(v)}" for n, v in sorted(other.items())) + ")"))
    say("INFO", f"4. scripts whose text contains an absolute path of the author's machine (for example a Run: line): {len(info_abs)}, all of them on the list of scripts left unchanged on purpose: {len(info_kept) == len(info_abs)}; saved printouts in results/logs that contain one: {len(info_logs)}")
    say("INFO", f"4. scripts left with the interpreter path in their header on purpose (final-model, sealed, split and M1/M2 training and evaluation scripts; the README says to replace the path with python): {len(info_kept)}: " + ", ".join(sorted(n[:-3] for n in info_kept)))
    return not bad


def part_notebook(cp):
    nb = cp / "notebooks" / "results_overview.ipynb"
    try: d = json.loads(nb.read_text())
    except Exception as e: say("FLAG", f"5. notebook: not valid JSON ({str(e)[:80]})"); return False
    code = [c for c in d.get("cells", []) if c.get("cell_type") == "code"]; with_out = [c for c in code if c.get("outputs")]
    named = sorted({m for m in re.findall(r"results/[A-Za-z0-9_./-]+\.(?:csv|md|log|txt|png)", nb.read_text())})
    missing = [m for m in named if not (cp / m).exists()]
    ok = not missing and len(with_out) == len(code)
    say("OK" if ok else "FLAG", f"5. notebook: valid; {len(code)} code cells, {len(with_out)} with saved output; {len(named)} results files named, {len(missing)} missing from the copy" + ("" if not missing else ": " + ", ".join(missing)))
    return ok


class Quiet(SimpleHTTPRequestHandler):
    def log_message(self, *a): pass


def part_viewer(cp, domain, chrome):
    vd = cp / "viewer"; jf = vd / "data" / f"{domain}.json"
    srv = ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=str(vd))); port = srv.server_address[1]; threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        struct = next((vd / "structures").glob("*.pdb")).name if (vd / "structures").exists() else "missing.pdb"
        codes = {}
        for p in ("", "index.html", "data/index.json", f"data/{domain}.json", "lib/3Dmol-min.js", "structures/" + struct):
            try:
                with urllib.request.urlopen(f"http://127.0.0.1:{port}/{p}", timeout=10) as r: r.read(); codes[p or "/"] = r.status
            except Exception as e: codes[p or "/"] = getattr(e, "code", "error")
        files_ok = all(v == 200 for v in codes.values())
        say("OK" if files_ok else "FLAG", f"6. viewer files served from the copy's viewer/ folder: {len(codes)} requested, {sum(v == 200 for v in codes.values())} answered 200" + ("" if files_ok else f" ({codes})"))
        if not pathlib.Path(chrome).exists(): say("FLAG", "6. viewer in Chrome: not run (Chrome not found at the given path)"); return False
        want = len(json.loads(jf.read_text())["positions"]) if jf.exists() else -1
        r = subprocess.run([chrome, "--headless=new", "--disable-gpu", "--virtual-time-budget=30000", "--dump-dom", f"http://127.0.0.1:{port}/index.html#{domain}"], capture_output=True, text=True, timeout=300)
        got = len(set(re.findall(r'data-pos="(\d+)"', r.stdout)))
        ok = files_ok and want > 0 and got == want
        say("OK" if ok else "FLAG", f"6. viewer in Chrome (headless, no GPU) for {domain}: {got} strip cells drawn, {want} positions in its data file")
        return ok
    finally: srv.shutdown()


def damages(cp, domain):
    """Yield (name, apply, undo, part) damage tests."""
    def edit(path, fn):
        p = cp / path; old = p.read_bytes(); p.write_bytes(fn(old)); return lambda: p.write_bytes(old)
    def remove(path):
        p = cp / path; old = p.read_bytes(); p.unlink(); return lambda: p.write_bytes(old)
    nbnames = sorted(set(re.findall(r"results/[A-Za-z0-9_./-]+\.csv", (cp / "notebooks" / "results_overview.ipynb").read_text())))
    yield "a syntax error added to a script", lambda: edit("src/flags.py", lambda b: b + b"\ndef broken(:\n"), "compile"
    yield "a stored plotted value changed", None, "figure"
    yield "a results file named by the notebook removed", lambda: remove(nbnames[0]), "notebook"
    yield "the domain's viewer data file removed", lambda: remove(f"viewer/data/{domain}.json"), "viewer"
    yield "a changed script given its interpreter path back", lambda: edit("src/export_ranking.py", lambda b: b + b"\n# " + (ABSOLUTE[1] + "/envs/x/bin/python").encode() + b"\n"), "paths"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0]); ap.add_argument("--self-test", action="store_true"); ap.add_argument("--keep", action="store_true")
    ap.add_argument("--domain", default="CSN4_MOUSE"); ap.add_argument("--chrome", default=CHROME); a = ap.parse_args()
    files = file_list(); tmp, cp = make_copy(files); say("INFO", f"1. copy: {len(files)} files, the ones git would upload, copied into a new empty folder")
    parts = {"compile": lambda: part_compile(cp), "figure": lambda: part_figure(cp), "paths": lambda: part_paths(cp), "notebook": lambda: part_notebook(cp), "viewer": lambda: part_viewer(cp, a.domain, a.chrome)}
    results = {k: f() for k, f in parts.items()}; fail = not all(results.values())
    if a.self_test:
        say("INFO", "self-test: five damages to the copy, each must be reported")
        for name, apply, part in damages(cp, a.domain):
            mark = len(OUT)
            if part == "figure":
                stored = pd.read_csv(ROOT / "results" / "figures" / "main_leakage_values.csv"); col = next(c for c in stored.columns if pd.api.types.is_float_dtype(stored[c])); stored.loc[0, col] = stored.loc[0, col] + 0.01
                ok = part_figure(cp, stored_override=stored); undo = lambda: None
            else:
                undo = apply(); ok = parts[part]()
            undo(); caught = not ok; del OUT[mark:]
            say("OK" if caught else "FLAG", f"self-test: {name}: " + ("reported" if caught else "NOT reported")); fail |= not caught
    say("RESULT", "FRESH COPY: ALL CHECKS PASSED" if not fail else "FRESH COPY: AT LEAST ONE CHECK FAILED (see FLAG lines)")
    (ROOT / "results" / "logs").mkdir(exist_ok=True); (ROOT / "results" / "logs" / "check_fresh_copy.txt").write_text("\n".join(OUT) + "\n")
    if a.keep: print("kept:", tmp)
    else: shutil.rmtree(tmp, ignore_errors=True)
    sys.exit(1 if fail else 0)


if __name__ == "__main__": main()

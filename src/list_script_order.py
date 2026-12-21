"""List the scripts that are uploaded in src/, in the order the project Log first names them, with what each does and where its output is.

What:    for every script in src/ that is part of the upload list (git: tracked or untracked, not ignored), finds the first line of the Log (section "## 12. Log" of the project brief) that names it
         ("src/<name>.py" or "<name>.py"), takes the date of that Log entry, and reads the script's own header (docstring): the first sentence for "what it does" and the "Outputs:" lines for
         "where the output is". When a header has no "Outputs:" line, the output column lists (a) the files the code writes with to_csv / write_text / savefig / write_bytes where the path can be
         read from the code (fixed folder names and the path constants of src/config.py; computed names such as f-strings are not resolved) and (b) the saved printout results/logs/<script>.txt if it exists.
         Sorted by (date, line of first mention). Scripts the Log never names are listed last, in alphabetical order. The order is the order of FIRST MENTION in the Log,
         which is when a script was written or first run; it is not a tested run order, and some scripts (for example the viewer tests) are run many times.
         Nothing in the Log other than script names and entry dates is used, and the dates only decide the order; they are not written to the outputs. A schedule label such as "Day 5:" at the start of a header sentence is removed.
Inputs:  src/*.py (headers), the project brief file (--brief; default: PROJECT_BRIEF.md one folder above the repository), the repository's .gitignore (through git).
Outputs: results/script_order.csv (order, script, what, outputs), docs/script_order.md (the same as a markdown table), results/logs/list_script_order.txt.
Run:     python -I src/list_script_order.py [--brief PATH]
Test:    python -I src/list_script_order.py --self-test
"""
import sys, re, ast, csv, argparse, subprocess, tempfile, pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATE = re.compile(r"^\s*(?:-\s+|#{3}\s+)?\**\s*(\d{4}-\d{2}-\d{2})\b")      # "- 2026-12-11", "### 2026-12-12 (Day 3 ...", "**2026-12-15, Day 11 ..."
LABEL = re.compile(r"^\s*([A-Za-z][A-Za-z /-]{0,20}):\s")


def upload_scripts(root):
    out = subprocess.run(["git", "ls-files", "--cached", "--others", "--exclude-standard", "src"], cwd=root, capture_output=True, text=True, check=True).stdout.split("\n")
    return sorted(pathlib.PurePosixPath(p).stem for p in out if p.endswith(".py") and p.count("/") == 1)


def log_mentions(brief_text, names):
    """name -> (date, line number) of the first mention inside the Log section."""
    lines = brief_text.split("\n"); start = next((i for i, l in enumerate(lines) if re.match(r"^##\s+12\.\s+Log", l)), None)
    if start is None: raise SystemExit("no '## 12. Log' heading found in the brief")
    first = {}; date = "unknown"
    pats = {n: re.compile(r"(?<![A-Za-z0-9_])" + re.escape(n) + r"\.py(?![A-Za-z0-9_])") for n in names}
    for i in range(start + 1, len(lines)):
        m = DATE.match(lines[i]); date = m.group(1) if m else date
        for n, p in pats.items():
            if n not in first and p.search(lines[i]): first[n] = (date, i + 1)
    return first


SEALED_NAME = "sealed" + "_held" + "out"                    # the sealed identifier file must not be named in any generated document


def redact(text):
    text = re.sub(r"(?:data/processed/)?" + SEALED_NAME + r"(?:\.csv)?", "the sealed identifier file", text)
    return text


def neutral(text):
    """Remove the schedule label ("Day 5:", "Day 8 step 6 (viewer clarity pass):") that some headers start with; nothing else is changed."""
    return re.sub(r"^Day \d+[^:]{0,70}:\s*", "", text)


def header(path):
    doc = ast.get_docstring(ast.parse(path.read_text())) or ""
    lines = doc.split("\n"); first = lines[0].strip() if lines else ""
    m = re.match(r"^(.*?[.!?])(\s|$)", first); what = (m.group(1) if m else first)
    if len(what) > 230: what = what[:227].rstrip() + "..."
    outs = []; grab = False
    for l in lines[1:]:
        lab = LABEL.match(l)
        if lab: grab = lab.group(1).strip().lower() in ("outputs", "output"); l = l[lab.end() - 1:] if grab else l
        elif not l.strip() or not l.startswith((" ", "\t")): grab = False if not l.strip() else grab
        if grab and l.strip(): outs.append(l.strip())
    if not outs:                                                    # "Inputs: ... Outputs: ..." written on one line
        m = re.search(r"\bOutputs?:\s*([^\n]+)", doc)
        if m: outs = [m.group(1).strip()]
    text = " ".join(outs).replace("|", "/")
    if len(text) > 260: text = text[:257].rstrip() + "..."
    return neutral(redact(what.replace("|", "/"))), redact(text) or "not stated in the script header"


def _chain(node, env):
    """Relative path text of  NAME / "a" / "b"  or a plain string, or None when it cannot be read from the code."""
    if isinstance(node, ast.Constant) and isinstance(node.value, str): return node.value
    if isinstance(node, ast.Name): return env.get(node.id)
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
        a, b = _chain(node.left, env), _chain(node.right, env)
        return None if a is None or b is None else (a + "/" + b).lstrip("/")
    return None


def config_paths(root):
    env = {"ROOT": ""}
    for node in ast.parse((root / "src" / "config.py").read_text()).body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            v = _chain(node.value, env)
            if v is not None: env[node.targets[0].id] = v
    return env


def written_files(path, env):
    out = []; tree = ast.parse(path.read_text()); env = dict(env)
    for node in ast.walk(tree):                                   # local path constants, for example RESULTS = ROOT / "results"
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            v = _chain(node.value, env)
            if v is not None and node.targets[0].id not in env: env[node.targets[0].id] = v
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr in ("to_csv", "write_text", "write_bytes", "savefig", "to_json") and node.args:
            v = _chain(node.args[0], env)
            if node.func.attr in ("write_text", "write_bytes") and isinstance(node.func.value, (ast.BinOp, ast.Name)): v = _chain(node.func.value, env)
            if v and "/" in v and not v.startswith("superseded/") and v not in out: out.append(v)
    return out


def build(root, brief_text):
    names = upload_scripts(root); first = log_mentions(brief_text, names); rows = []
    for n in names:
        what, outs = header(root / "src" / f"{n}.py"); d = first.get(n)
        if outs == "not stated in the script header":
            found = written_files(root / "src" / f"{n}.py", config_paths(root)); log = f"results/logs/{n}.txt"; parts = []
            if found: parts.append("writes " + ", ".join(found[:6]) + (" and more" if len(found) > 6 else "") + " (read from the code)")
            if (root / log).exists(): parts.append("printout " + log)
            outs = "; ".join(parts).replace("|", "/") if parts else outs
        rows.append(dict(first_logged=d[0] if d else "not named in the Log", line=d[1] if d else 10**9, script=f"src/{n}.py", what=what, outputs=outs))
    rows.sort(key=lambda r: (r["first_logged"] == "not named in the Log", r["first_logged"], r["line"], r["script"]))
    for i, r in enumerate(rows, 1): r["order"] = i
    return rows


def write(root, rows):
    with open(root / "results" / "script_order.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["order", "script", "what", "outputs"])
        for r in rows: w.writerow([r["order"], r["script"], r["what"], r["outputs"]])
    md = ["| # | Script | What it does | Where its output is |", "|---|---|---|---|"]
    for r in rows: md.append(f"| {r['order']} | `{r['script']}` | {r['what']} | {r['outputs']} |")
    (root / "docs" / "script_order.md").write_text("\n".join(md) + "\n")


def self_test():
    with tempfile.TemporaryDirectory() as t:
        root = pathlib.Path(t); (root / "src").mkdir(); (root / "docs").mkdir(); (root / "results").mkdir()
        subprocess.run(["git", "init", "-q"], cwd=root, check=True)
        (root / ".gitignore").write_text("src/hidden.py\n")
        for n, doc in [("alpha", "Day 1: do alpha. More.\n\nOutputs: results/a.csv\n         and results/a.txt\nRun:     x"), ("beta", "Does beta."), ("hidden", "Hidden."), ("gamma", "Gamma one.\nOutputs: g.csv")]:
            (root / "src" / f"{n}.py").write_text(f'"""{doc}"""\n' + ("x.to_csv(RESULTS / 'b.csv')\n" if n == "beta" else ""))
        (root / "src" / "config.py").write_text('"""Config."""\nROOT = Path(__file__).resolve().parents[1]\nRESULTS = ROOT / "results"\n')
        brief = "## 11. x\nsrc/gamma.py here\n## 12. Log\n- 2026-12-02 (b) uses src/beta.py\n- 2026-12-03 (a) src/alpha.py then alpha.py_x\nmore src/gamma.py\n"
        rows = build(root, brief); write(root, rows)
        got = [(r["script"], r["first_logged"]) for r in rows if r["script"] != "src/config.py"]
        want = [("src/beta.py", "2026-12-02"), ("src/alpha.py", "2026-12-03"), ("src/gamma.py", "2026-12-03")]
        ok_order = got == want
        alpha = next(r for r in rows if r["script"] == "src/alpha.py")
        ok_text = alpha["what"] == "do alpha." and alpha["outputs"] == "results/a.csv and results/a.txt"
        ok_none = next(r for r in rows if r["script"] == "src/beta.py")["outputs"] == "writes results/b.csv (read from the code)" and next(r for r in rows if r["script"] == "src/config.py")["outputs"] == "not stated in the script header"
        ok_hidden = all("hidden" not in r["script"] for r in rows) and redact("writes data/processed/" + SEALED_NAME + ".csv (x)") == "writes the sealed identifier file (x)"
        for name, ok in [("order by first mention in the Log (mention before the Log heading ignored)", ok_order), ("first sentence read with its schedule label removed; continued Outputs lines read", ok_text), ("missing Outputs: files written are read from the code, otherwise stated as not stated", ok_none), ("ignored script left out; the sealed identifier file name is redacted", ok_hidden)]:
            print(f"self-test: {name}: {'PASS' if ok else 'FAIL'}")
        return ok_order and ok_text and ok_none and ok_hidden


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--brief", default=str(ROOT.parent / "PROJECT_BRIEF.md")); ap.add_argument("--self-test", action="store_true"); a = ap.parse_args()
    if a.self_test: raise SystemExit(0 if self_test() else 1)
    rows = build(ROOT, pathlib.Path(a.brief).read_text()); write(ROOT, rows)
    unnamed = [r["script"] for r in rows if r["first_logged"] == "not named in the Log"]
    text = [f"scripts in the upload list: {len(rows)}; named in the Log: {len(rows) - len(unnamed)}; not named: {len(unnamed)}"] + [f"  not named: {u}" for u in unnamed]
    text.append("wrote results/script_order.csv and docs/script_order.md")
    (ROOT / "results" / "logs" / "list_script_order.txt").write_text("\n".join(text) + "\n"); print("\n".join(text))


if __name__ == "__main__":
    main()

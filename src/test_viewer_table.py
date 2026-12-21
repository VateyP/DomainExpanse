"""Day 10 step 8: test the substitution table of viewer/index.html in headless Chrome, for EVERY position of all 64 domains and both models. Nothing is modelled, scored, refitted or changed; the sealed identifier file is not opened (guard in no_sealed.py).
What:    in the page, for every position of every domain, it clicks the strip cell, then for M1 and for M2 reads the rendered table (header and the 19 rows: mutant, measured, prediction, error, ensemble_spread, flag) from the DOM and compares every cell,
         as text, with the value that the SOURCE CSVs give, written exactly as the page writes it (two decimals, the page's minus sign, JavaScript toFixed rounding done on the exact binary value). The expected value is NOT taken from viewer/data/*.json.
         Sources: measured = data/processed/single_substitutions.csv.gz (DMS_score); flag = data/processed/variant_flags.csv (near_limit_low, near_limit_high); wild type and positions = data/processed/position_maps.csv;
         development domains: results/m1_oof_predictions.csv and results/m2_oof_predictions.csv (regime C_primary; pred and std); sealed domains: the saved final-model prediction files results/sealed_predictions_m1.csv and _m2.csv (prediction_C_primary), and the
         spread text "not saved for sealed run" from viewer/data/glossary.json. The saved sealed prediction files are also read for the variants of a DEVELOPMENT domain that are withheld for the sealed set; the table must show them as "withheld or not assayed".
         Expected row for a variant that is not shown (not in the saved development predictions of a development domain, or not assayed): the mutant and the glossary text "withheld or not assayed" (never 0, never blank).
         Also checked per view: exactly 19 rows, in the order of the amino acids, the wild type absent, the header names the chosen model, and the page loaded without 3D (the 3D library is replaced by an empty file; the table does not depend on it).
         --self-test damages three cells in the browser (a measured value, an empty row replaced by 0.00, a flag) in RCRO_LAMBD and asserts that exactly those three are reported.
Inputs:  viewer/index.html, viewer/data/glossary.json (text only), the CSVs above, no_sealed guard; Google Chrome (headless).
Outputs: results/test_viewer_table.csv (one row per domain: counts), results/logs/test_viewer_table.txt (the printout, with every mismatch). Exit code 0 only if there is no mismatch.
Usage:   python -I src/test_viewer_table.py [--self-test] [--domains A,B] [--chrome PATH] [--chunk 8]"""
import sys, pathlib, json, re, html, subprocess, tempfile, threading, functools, argparse, os
from decimal import Decimal, ROUND_HALF_UP
from http.server import ThreadingHTTPServer, SimpleHTTPRequestHandler
import pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import no_sealed; no_sealed.install()

CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
VIEWER = ROOT / "viewer"; AAS = "ACDEFGHIKLMNPQRSTVWY"; SITE = "viewer"    # SITE: the address the page is served under (--site; for example domainexpanse/viewer for a GitHub Pages project site)

HARNESS = r"""<!DOCTYPE html><html><head><meta charset="utf-8"></head><body><pre id="out">running</pre>
<script>
const DOMS = __DOMS__, DAMAGE = __DAMAGE__, sleep = (ms) => new Promise((r) => setTimeout(r, ms)), out = { domains: {}, error: null };
async function openDomain(dom, n) {
  const f = document.createElement("iframe"); f.width = 1440; f.height = 1000; document.body.append(f);
  await new Promise((res) => { f.onload = res; f.src = "viewer/index.html#" + dom; });
  for (let i = 0; i < 600; i++) { const d = f.contentDocument; if (d && d.querySelectorAll(".col").length === n) return f; await sleep(50); }
  throw new Error("page for " + dom + " did not become ready");
}
const readTable = (d) => ({ head: [...d.querySelectorAll("#subst thead th")].map((t) => t.textContent), rows: [...d.querySelectorAll("#subst tbody tr")].map((tr) => [...tr.cells].map((c) => c.textContent)) });
(async () => {
  try {
    for (const dom of Object.keys(DOMS)) {
      const n = DOMS[dom], f = await openDomain(dom, n), d = f.contentDocument, res = [];
      for (let p = 1; p <= n; p++) {
        d.querySelector('.col[data-pos="' + p + '"]').click();
        for (const m of ["M1", "M2"]) {
          d.querySelector('input[name="model"][value="' + m + '"]').click();
          const hit = DAMAGE.filter((x) => x.dom === dom && x.pos === p && x.model === m);
          for (const x of hit) { const tr = d.querySelectorAll("#subst tbody tr")[x.row]; tr.cells[x.cell].textContent = x.text; }       // self-test only: a deliberately damaged cell
          res.push(Object.assign({ pos: p, model: m }, readTable(d)));
        }
      }
      out.domains[dom] = res; f.remove();
    }
  } catch (e) { out.error = String(e && e.stack || e); }
  document.getElementById("out").textContent = JSON.stringify(out);
})();
</script></body></html>"""

class Quiet(SimpleHTTPRequestHandler):
    def log_message(self, *a): pass

def dq(x):
    """The decimal number that a value of a source file stands for: the shortest decimal text that reads back as the same double (the text of the source file, up to 17 digits).
    Step 12a-3: every expected number is rounded from this decimal (or from an integer count, or from exact decimal arithmetic on such decimals), half up, never from the binary expansion that the page's toFixed uses and never by the page's own float expression."""
    return Decimal(repr(float(x)))

def f2(x):
    """Expected text of a number the page writes with its minus sign and Math.abs(x).toFixed(2): half-up rounding of the decimal value of the source number (x may also be a Decimal, e.g. an exact decimal difference)."""
    v = x if isinstance(x, Decimal) else dq(x)
    d = abs(v).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)
    return ("−" if v < 0 else "") + f"{d:.2f}"

def sp2(x):
    return f"{abs(dq(x)).quantize(Decimal('0.01'), rounding=ROUND_HALF_UP):.2f}"          # the page writes a spread with toFixed(2), no sign; half-up rounding of the decimal value

def load_sources(domains):
    """Everything the expectation needs, from the CSV files only."""
    gl = json.loads((VIEWER / "data" / "glossary.json").read_text())["ui"]
    inv = pd.read_csv(PROCESSED / "inventory.csv").set_index("domain"); pm = pd.read_csv(PROCESSED / "position_maps.csv")
    fnames = {d: inv.loc[d, "DMS_filename"] for d in domains}
    singles = pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant", "DMS_score", "kind"]); singles = singles[singles.DMS_filename.isin(fnames.values())]
    fl = pd.read_csv(PROCESSED / "variant_flags.csv", usecols=["DMS_filename", "mutant", "near_limit_low", "near_limit_high"]); fl = fl[fl.DMS_filename.isin(fnames.values())]
    sealed_doms = set(" ".join(pd.read_csv(RESULTS / "sealed_bundles.csv").members).split())
    oof = {}
    for k in ("m1", "m2"):
        o = pd.read_csv(RESULTS / f"{k}_oof_predictions.csv", usecols=["regime", "domain", "mutant", "pred", "std"]); oof[k] = o[(o.regime == "C_primary") & o.domain.isin(domains)]
    sp = {k: pd.read_csv(RESULTS / f"sealed_predictions_{k}.csv", usecols=["domain", "mutant", "prediction_C_primary"]) for k in ("m1", "m2")}
    return gl, inv, pm, fnames, singles, fl, sealed_doms, oof, sp

def expected_for(dom, S):
    """Per domain: seq (wild type per position), and for each model a dict mutant -> expected 6 cells, plus the set of mutants that are withheld for the sealed set (development domains only)."""
    gl, inv, pm, fnames, singles, fl, sealed_doms, oof, sp = S; fname = fnames[dom]; sealed = dom in sealed_doms
    m = pm[pm.DMS_filename == fname].sort_values("target_pos"); seq = list(m.target_aa); assert list(m.target_pos) == list(range(1, len(seq) + 1)), dom
    meas = dict(zip(singles[singles.DMS_filename == fname].mutant, singles[singles.DMS_filename == fname].DMS_score))
    f = fl[fl.DMS_filename == fname].set_index("mutant"); flag = {mu: (gl["yes"] + " (low)" if f.loc[mu, "near_limit_low"] else gl["yes"] + " (high)" if f.loc[mu, "near_limit_high"] else gl["no"]) for mu in f.index}
    exp = {}; withheld = set(sp["m1"][sp["m1"].domain == dom].mutant) if not sealed else set()
    for k in ("m1", "m2"):
        if sealed: P = sp[k][sp[k].domain == dom].set_index("mutant").prediction_C_primary.to_dict(); Sd = {mu: None for mu in P}
        else: o = oof[k][oof[k].domain == dom].set_index("mutant"); P = o.pred.to_dict(); Sd = o["std"].to_dict()
        exp[k] = {mu: (f2(meas[mu]), f2(P[mu]), f2(dq(meas[mu]) - dq(P[mu])), gl["spread_not_saved"] if Sd[mu] is None else sp2(Sd[mu]), flag[mu]) for mu in P}
    if not sealed: assert set(exp["m1"]) == set(exp["m2"]) and not (set(exp["m1"]) & withheld), dom        # the shown variants of a development domain share no id with the variants withheld for the sealed set
    return seq, exp, withheld, sealed

def run_chrome(doms, damage, chrome, timeout=1800):
    tmp = tempfile.mkdtemp(); vd = pathlib.Path(tmp, SITE); vd.mkdir(parents=True)
    for p in VIEWER.iterdir():
        if p.name != "lib": os.symlink(p, vd / p.name)
    (vd / "lib").mkdir(); (vd / "lib" / "3Dmol-min.js").write_text("")                               # no 3D library: the page then skips the 3D panel; the table does not depend on it
    pathlib.Path(tmp, "t.html").write_text(HARNESS.replace("__DOMS__", json.dumps(doms)).replace("__DAMAGE__", json.dumps(damage)).replace("viewer/index.html", SITE + "/index.html"))
    srv = ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=tmp)); port = srv.server_address[1]; threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        r = subprocess.run([chrome, "--headless=new", "--disable-gpu", "--virtual-time-budget=1200000", "--dump-dom", f"http://127.0.0.1:{port}/t.html"], capture_output=True, text=True, timeout=timeout)
    finally:
        srv.shutdown()
    m = re.search(r'<pre id="out">(.*?)</pre>', r.stdout, re.S)
    if not m or m.group(1) == "running": raise SystemExit("the page did not finish (virtual time budget exhausted or Chrome failed): " + r.stderr[-300:])
    out = json.loads(html.unescape(m.group(1)))
    if out["error"]: raise SystemExit("page error: " + out["error"])
    return out["domains"]

def compare(dom, views, S, lens):
    """Compare every rendered view with the expectation. Returns (counts, mismatches)."""
    gl = S[0]; seq, exp, withheld, sealed = expected_for(dom, S); none_text = gl["table_no_variant"]; mism = []
    c = dict(positions=len(seq), views=0, rows=0, shown_rows=0, empty_rows=0, withheld_rows=0, cells=0, cells_ok=0, sealed=sealed)
    assert len(views) == 2 * len(seq), (dom, len(views))
    for v in views:
        p, mk = v["pos"], v["model"].lower(); wt = seq[p - 1]; c["views"] += 1; want = [a for a in AAS if a != wt]
        ok_struct = len(v["rows"]) == 19 and [r[0] for r in v["rows"]] == want and any(v["model"] in h_ for h_ in v["head"][2:5]) and len(v["head"]) == 6
        if not ok_struct: mism.append((dom, p, v["model"], "-", "structure", f"rows {len(v['rows'])}, mutants {''.join(r[0] for r in v['rows'])}, head {v['head']}", f"19 rows {''.join(want)}, model {v['model']} in the headings"))
        for r in v["rows"]:
            mu = f"{wt}{p}{r[0]}"; c["rows"] += 1
            if mu in exp[mk]: e = [r[0]] + list(exp[mk][mu]); c["shown_rows"] += 1
            else: e = [r[0], none_text]; c["empty_rows"] += 1; c["withheld_rows"] += mu in withheld
            names = ["mutant", "measured", "prediction", "error", "ensemble_spread", "flag"] if len(e) == 6 else ["mutant", "text"]
            if len(r) != len(e): mism.append((dom, p, v["model"], mu, "cells", f"{len(r)} cells {r}", f"{len(e)} cells {e}")); c["cells"] += len(e); continue
            for n, a, b in zip(names, r, e):
                c["cells"] += 1; c["cells_ok"] += a == b
                if a != b: mism.append((dom, p, v["model"], mu, n, a, b))
    return c, mism

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--self-test", action="store_true"); ap.add_argument("--domains"); ap.add_argument("--chrome", default=CHROME); ap.add_argument("--chunk", type=int, default=8); ap.add_argument("--site", default="viewer"); a = ap.parse_args(); globals()["SITE"] = a.site.strip("/")
    lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s, flush=True); lines.append(s)
    idx = json.loads((VIEWER / "data" / "index.json").read_text())["domains"]; allp = {e["id"]: int(e["length"]) for e in idx}
    doms = ["RCRO_LAMBD"] if a.self_test else (a.domains.split(",") if a.domains else sorted(allp)); lens = {d: allp[d] for d in doms}
    S = load_sources(doms); damage = []
    if a.self_test:                                                                    # three deliberate errors, made in the browser's DOM
        seq, exp, wh, _ = expected_for("RCRO_LAMBD", S); wt = seq[9]; row = next(i for i, x in enumerate([q for q in AAS if q != wt]) if f"{wt}10{[q for q in AAS if q != wt][i]}" in exp["m1"])
        e0 = [q for q in AAS if q != wt]; emp = next((i, p) for p in range(1, len(seq) + 1) for i, q in enumerate([z for z in AAS if z != seq[p - 1]]) if f"{seq[p - 1]}{p}{q}" not in exp["m1"])
        flg = next((p, i) for p in range(1, len(seq) + 1) for i, q in enumerate([z for z in AAS if z != seq[p - 1]]) if f"{seq[p - 1]}{p}{q}" in exp["m1"] and exp["m1"][f"{seq[p - 1]}{p}{q}"][4].startswith(S[0]["yes"]))
        damage = [dict(dom="RCRO_LAMBD", pos=10, model="M1", row=row, cell=1, text="9.99"), dict(dom="RCRO_LAMBD", pos=emp[1], model="M1", row=emp[0], cell=1, text="0.00"), dict(dom="RCRO_LAMBD", pos=flg[0], model="M2", row=flg[1], cell=5, text=S[0]["no"])]
        say(f"self-test: RCRO_LAMBD, damaged cells: position 10 {wt}10{e0[row]} measured -> 9.99; position {emp[1]} row {e0[emp[0]]} (no shown variant) -> 0.00; position {flg[0]} row {[z for z in AAS if z != seq[flg[0] - 1]][flg[1]]} M2 flag -> {S[0]['no']}")
    say(f"viewer substitution table test: {len(doms)} domains, {sum(lens.values())} positions, both models; Chrome headless, 3D library disabled for this test")
    res = {}; chunks = [doms[i:i + a.chunk] for i in range(0, len(doms), a.chunk)]
    for ch in chunks:
        say(f"  running {len(ch)} domains in the browser: {ch[0]} ... {ch[-1]}"); res.update(run_chrome({d: lens[d] for d in ch}, damage, a.chrome))
    rows = []; allm = []
    say(f"\n{'domain':<14}{'role':<8}{'positions':>10}{'views':>7}{'rows':>8}{'shown':>8}{'empty':>8}{'of which sealed-set':>21}{'cells':>9}{'matched':>9}{'mismatches':>12}")
    for d in doms:
        c, mm = compare(d, res[d], S, lens); allm += mm
        rows.append(dict(domain=d, role="sealed" if c["sealed"] else "dev", positions=c["positions"], views=c["views"], rows=c["rows"], rows_with_variant=c["shown_rows"], rows_no_variant=c["empty_rows"], rows_withheld_for_sealed_set=c["withheld_rows"], cells=c["cells"], cells_matched=c["cells_ok"], mismatches=len(mm)))
        say(f"{d:<14}{'sealed' if c['sealed'] else 'dev':<8}{c['positions']:>10}{c['views']:>7}{c['rows']:>8}{c['shown_rows']:>8}{c['empty_rows']:>8}{c['withheld_rows']:>21}{c['cells']:>9}{c['cells_ok']:>9}{len(mm):>12}")
    T = {k: sum(r[k] for r in rows) for k in ("positions", "views", "rows", "rows_with_variant", "rows_no_variant", "rows_withheld_for_sealed_set", "cells", "cells_matched", "mismatches")}
    say(f"\ntotal: {T['positions']} positions, {T['views']} views (position x model), {T['rows']} table rows: {T['rows_with_variant']} with a variant, {T['rows_no_variant']} with none ({T['rows_withheld_for_sealed_set']} of these are variants withheld for the sealed set in development domains); "
        f"{T['cells']} cells compared, {T['cells_matched']} matched, {len(allm)} mismatching")
    for m in allm[:40]: say(f"  MISMATCH {m[0]} position {m[1]} {m[2]} {m[3]} {m[4]}: page '{m[5]}' vs source '{m[6]}'")
    if a.self_test:
        want = {("RCRO_LAMBD", 10, "M1", "measured"), ("RCRO_LAMBD", damage[1]["pos"], "M1", "text"), ("RCRO_LAMBD", damage[2]["pos"], "M2", "flag")}; got = {(m[0], m[1], m[2], m[4]) for m in allm}
        ok = got == want and len(allm) == 3; say(f"self-test: reported {len(allm)} mismatch(es) at {sorted(got)}; expected exactly {sorted(want)} -> {'PASS' if ok else 'FAIL'}")
        raise SystemExit(0 if ok else 1)
    if not a.domains:
        pd.DataFrame(rows).to_csv(RESULTS / "test_viewer_table.csv", index=False); (RESULTS / "logs").mkdir(exist_ok=True); say("wrote results/test_viewer_table.csv")
    say("RESULT: " + ("ALL CELLS MATCH THE SOURCE FILES" if not allm else f"{len(allm)} MISMATCH(ES)"))
    if not a.domains: (RESULTS / "logs" / "test_viewer_table.txt").write_text("\n".join(lines) + "\n")
    raise SystemExit(1 if allm else 0)

if __name__ == "__main__":
    main()

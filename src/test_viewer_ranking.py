"""Day 10 step 9: test the ranking panels of viewer/index.html in headless Chrome, and the legend under the strip, for all 64 domains. Nothing is modelled, scored, refitted or changed; the sealed identifier file is not opened (guard in no_sealed.py).
PART 1 (ranking): every ranking is RECOMPUTED here from the source CSVs and compared, as text, with what the page renders; the expected values are NOT taken from viewer/data/*.json or ranking.json.
   Sources: measured = data/processed/single_substitutions.csv.gz (DMS_score); flag = data/processed/variant_flags.csv; development predictions = results/m1_oof_predictions.csv and m2_oof_predictions.csv (regime C_primary; pred, std);
   sealed predictions = the saved final-model files results/sealed_predictions_m1.csv and _m2.csv (prediction_C_primary), which are also used to know which variants of a development domain are withheld (they must appear in no list);
   saved recall = results/m1_per_domain.csv, m2_per_domain.csv (C_primary), final_eval_sealed.csv (C); saved means = m1_metrics.csv, m2_metrics.csv, final_eval_summary.csv. Words come from viewer/data/glossary.json (templates) and the index file (badge label).
   Per domain, for M1 and M2, with flagged variants excluded and included: the per-domain list with "all k" rows (rank, mutant, prediction, ensemble_spread or "not saved for sealed run", measured, flag), the heading, the badge, the recall line (saved value, k, n) and
   the "showing" line; the default view (20 rows, flagged excluded); the exact header text; both GLOBAL lists (development and sealed separately, 50 rows each, domain column, badges, notes, saved mean recall), which are read again in every domain's page
   (so they must not depend on the selected domain); no withheld variant and no sealed variant in a development list and vice versa; the click on a row of the per-domain list (position and mutant selected); in the first domain of each browser run also the click on the first
   row of each global list (domain loaded, position and mutant selected). The recall of every DEVELOPMENT domain is also recomputed from the out-of-fold predictions and the measured values and compared with the saved value (the sealed recall is only compared with the saved file here: nothing is re-scored).
PART 2 (strip layout and legend, changed in step 12b-1): with the real page (3D library on, software WebGL) in an iframe of exactly 1440x780 and exactly 1280x650, for every domain, as the page loads (the Legend dropdown closed; PART 2 criteria are listed in the log):
   the strip has at most 3 rows (the distinct tops of its columns; step 12b-2); the colour scale line (#legend) spans the main area (its left and right edges equal those of the panel's content box, 1.5 px) and lies directly under the controls row (0 to 20 px) and above the strip row; the heading Sequence strip (text from glossary.json, ui.h_strip) is shown above the strip;
   the Legend dropdown (#keybox) is closed and its title is the glossary text ui.h_legend, lies under the strip inside the strip panel, and, when the strip panel and the 3D panel are side by side: if the strip panel (strip plus the closed dropdown) is the shorter one, the bottom edge of the dropdown equals the bottom edge of the 3D note area (the Structure notes dropdown) within 2 px; if the strip panel is the taller one (a long strip), the dropdown lies directly under the last strip row (at most 8 px below it);
   then the dropdown is opened and: the key (#key) has its 5 items in two columns (symbols left, texts in one straight column) and 1 range line; the residue-numbering line (#strip-range) is directly under the strip, outside the key and above the dropdown, does not overflow itself, none of its items lies outside it, and no ancestor clips it. Criterion fixed before the run: all of these hold for all 64 domains at both sizes.
   NOT a criterion (reported only): whether the Legend title lies inside the window without scrolling. With the enlarged strip a domain of more than about 40 residues needs scrolling to reach it; the earlier criterion (the whole key inside the window without scrolling) cannot hold any more and was replaced by the criteria above.
SELF-TESTS (--self-test): part 1 damages in the browser a measured cell of the per-domain list, a spread cell of the global development list, and swaps the first two mutants of the list (RCRO_LAMBD) and asserts that exactly those mismatches are reported;
   part 2 damages the page in six ways (the strip column left at half width, giving an empty band; the key clipped to 20 px when open; the Legend dropdown moved above the strip; the scale line narrowed to 400 px; the Sequence strip heading hidden; the strip forced into 8 columns) and asserts that each is reported at both sizes, and that the undamaged page passes.
Inputs:  viewer/index.html, viewer/data/glossary.json, index.json (text), the CSVs above, no_sealed guard; Google Chrome (headless).
Outputs: results/test_viewer_ranking.csv (one row per domain: counts), results/test_viewer_legend.csv (one row per domain and size: measurements), results/logs/test_viewer_ranking.txt (the printout, with every mismatch). Exit code 0 only if there is no mismatch and no legend failure.
Usage:   python -I src/test_viewer_ranking.py [--self-test] [--only ranking|legend] [--domains A,B] [--chrome PATH] [--chunk 8]"""
import sys, pathlib, json, re, html, math, subprocess, tempfile, threading, functools, argparse, os
from decimal import Decimal, ROUND_HALF_UP
from http.server import ThreadingHTTPServer
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import no_sealed; no_sealed.install()
from test_viewer_table import Quiet, f2, sp2, dq, CHROME, VIEWER, AAS

HEADER = "Ranked by predicted folding stability only"      # the header the owner asked for, typed here on purpose (not read from the glossary)
GLOBAL_HEADING, VAL_HEADING = "Global rankings", "Validation: how the models were scored"
GLOBAL_ROWS = 50; MODELS = ("M1", "M2"); FLAGS = ("exclude", "include"); ROLES = ("dev_oof", "sealed_final"); SIZES = ((1440, 780), (1280, 650))

R_HARNESS = r"""<!DOCTYPE html><html><head><meta charset="utf-8"></head><body><pre id="out">running</pre>
<script>
const DOMS = __DOMS__, DAMAGE = __DAMAGE__, GCLICK = __GCLICK__, sleep = (ms) => new Promise((r) => setTimeout(r, ms)), out = { domains: {}, error: null };
async function waitFor(fn, what) { for (let i = 0; i < 800; i++) { try { if (fn()) return; } catch (e) {} await sleep(50); } throw new Error("timeout: " + what); }
async function openDomain(dom, n) { const f = document.createElement("iframe"); f.width = 1440; f.height = 1000; document.body.append(f); await new Promise((res) => { f.onload = res; f.src = "viewer/index.html#" + dom; }); await waitFor(() => f.contentDocument.querySelectorAll(".col").length === n && f.contentDocument.querySelector("#rank-domain table"), "page " + dom); return f; }
function readList(root) { const t = root.querySelector("table"); if (!t) return { head: [], rows: [] }; return { head: [...t.querySelectorAll("thead th")].map((x) => x.textContent), rows: [...t.querySelectorAll("tbody tr")].map((tr) => [...tr.cells].map((c) => c.textContent)) }; }
function readAll(d) {
  const dm = d.getElementById("rank-domain"), o = { h2: d.querySelector("#rank-sec h2").textContent, drops: ["rankbox", "globalbox", "valbox"].map((id) => { const b = d.getElementById(id); return b.querySelector("summary").textContent + (b.open ? " [open]" : " [closed]"); }).join(" | "), dom: Object.assign({ h3: dm.querySelector("h3").textContent, badgeSealed: dm.querySelector("h3 .badge").classList.contains("sealed"), recall: d.getElementById("rank-recall").textContent, showing: d.getElementById("rank-showing").textContent }, readList(dm)), glob: {} };
  for (const role of ["dev_oof", "sealed_final"]) { const g = d.getElementById("rank-g-" + role); o.glob[role] = Object.assign({ h3: g.querySelector("h3").textContent, badgeSealed: g.querySelector("h3 .badge").classList.contains("sealed"), note: g.querySelectorAll("p.note")[0].textContent, recall: d.getElementById("rank-gm-" + role).textContent }, readList(g)); }
  return o;
}
function damage(d, dom, model, flag) {                                           // self-test only: deliberately damaged cells
  for (const x of DAMAGE.filter((q) => q.dom === dom && q.model === model && q.flag === flag)) {
    const root = x.list === "domain" ? d.getElementById("rank-domain") : d.getElementById("rank-g-" + x.list), tr = root.querySelectorAll("tbody tr")[x.row]; tr.cells[x.cell].textContent = x.text;
  }
}
(async () => {
  try {
    let first = true;
    for (const dom of Object.keys(DOMS)) {
      const n = DOMS[dom], f = await openDomain(dom, n), d = f.contentDocument, res = { default: readAll(d), views: [], click: null, gclick: [] };
      for (const m of ["M1", "M2"]) {
        d.querySelector('input[name="model"][value="' + m + '"]').click();
        for (const fl of ["exclude", "include"]) {
          d.querySelector('input[name="rankflag"][value="' + fl + '"]').click(); const sel = d.getElementById("rank-rows"); sel.value = "k"; sel.dispatchEvent(new Event("change"));
          damage(d, dom, m, fl); res.views.push(Object.assign({ model: m, flag: fl }, readAll(d)));
        }
      }
      d.querySelector('input[name="model"][value="M1"]').click(); d.querySelector('input[name="rankflag"][value="exclude"]').click(); const sel = d.getElementById("rank-rows"); sel.value = "20"; sel.dispatchEvent(new Event("change"));
      const btn = d.querySelector("#rank-domain tbody button"); if (btn) { btn.click(); await sleep(50); const col = d.querySelector('.col[aria-pressed="true"]'), tr = d.querySelector('#subst tr[aria-selected="true"]'); res.click = { mutant: btn.textContent, pos: col ? +col.dataset.pos : null, mut: tr ? tr.dataset.mut : null }; }
      if (first && GCLICK) {
        first = false;
        for (const role of ["dev_oof", "sealed_final"]) {
          const b = d.querySelector("#rank-g-" + role + " tbody button"), want = b.closest("tr").dataset.domain, mutant = b.textContent; b.click();
          await waitFor(() => d.querySelector("#domline b") && d.querySelector("#domline b").textContent === want && d.querySelector('#subst tr[aria-selected="true"]'), "global click " + role);
          const col = d.querySelector('.col[aria-pressed="true"]'), tr = d.querySelector('#subst tr[aria-selected="true"]'); res.gclick.push({ role, domain: want, mutant, shown_domain: d.querySelector("#domline b").textContent, pos: col ? +col.dataset.pos : null, mut: tr ? tr.dataset.mut : null });
        }
      }
      out.domains[dom] = res; f.remove();
    }
  } catch (e) { out.error = String(e && e.stack || e); }
  document.getElementById("out").textContent = JSON.stringify(out);
})();
</script></body></html>"""

L_HARNESS = r"""<!DOCTYPE html><html><head><meta charset="utf-8"></head><body><pre id="out">running</pre>
<script>
const DOMS = __DOMS__, SIZES = __SIZES__, INJECT = __INJECT__, sleep = (ms) => new Promise((r) => setTimeout(r, ms)), out = { rows: [], error: null };
function measure(d, W, H, ready) {
  const win = d.defaultView, R = (id) => d.getElementById(id).getBoundingClientRect(), box = d.getElementById("keybox"), sum = box.querySelector("summary"), viz = d.getElementById("viz"), cs = win.getComputedStyle(viz), vr = viz.getBoundingClientRect();
  const leg = R("legend"), ctl = d.querySelector("#viz .controls").getBoundingClientRect(), strip = R("strip"), srg = R("strip-range"), seq = R("h-strip"), sr = sum.getBoundingClientRect(), p3 = R("panel3d"), sc = R("stripcol"), notes = R("v3d-note"), br = box.getBoundingClientRect();
  return { ready, W, H, wasOpen: box.open, sumText: sum.textContent, seqText: d.getElementById("h-strip").textContent, legL: leg.left, legR: leg.right, innerL: vr.left + parseFloat(cs.paddingLeft) + parseFloat(cs.borderLeftWidth), innerR: vr.right - parseFloat(cs.paddingRight) - parseFloat(cs.borderRightWidth),
    legTop: leg.top, legBottom: leg.bottom, ctlBottom: ctl.bottom, seqLeft: seq.left, seqTop: seq.top, seqBottom: seq.bottom, seqH: seq.height, stripTop: strip.top, stripGap: srg.top - strip.bottom, rangeText: d.getElementById("strip-range").textContent, rangeInKey: d.getElementById("key").contains(d.getElementById("strip-range")), stripBottom: srg.bottom, sumTop: sr.top, sumBottom: sr.bottom, boxBottom: br.bottom, notesBottom: notes.bottom,
    sideBySide: p3.left >= sc.right - 1, boxH: br.height, gapTo3D: p3.left - Math.max(...[...d.querySelectorAll("#strip .col")].map((c) => c.getBoundingClientRect().right)), stripRows: new Set([...d.querySelectorAll("#strip .col")].map((c) => Math.round(c.getBoundingClientRect().top))).size, inStripcol: d.getElementById("stripcol").contains(box), scrollY: d.scrollingElement.scrollTop };
}
async function switched(d, w, n) {                   // choose a domain of another length in the list: the 3D canvas must take the new width of its box
  const b = [...d.querySelectorAll("#list .dom")].find((x) => +x.querySelector(".m").textContent !== n), m = +b.querySelector(".m").textContent; b.click();
  let ok = false; for (let i = 0; i < 1200; i++) { if (d.querySelectorAll(".col").length === m && w.__dx.ready()) { ok = true; break; } await sleep(50); }
  await sleep(300); const box = d.getElementById("v3d"), cv = box.querySelector("canvas");
  return { swReady: ok, swCanvas: cv.getBoundingClientRect().width, swBox: box.clientWidth, swGap: d.getElementById("panel3d").getBoundingClientRect().left - Math.max(...[...d.querySelectorAll("#strip .col")].map((c) => c.getBoundingClientRect().right)) };
}
function measureOpen(d) {
  const key = d.getElementById("key"), r = key.getBoundingClientRect(), win = d.defaultView, kids = [...key.querySelectorAll(".gl, .it > span:last-child, .rng")];   // the items are display:contents, so the symbol, the text and the range line are measured
  const gl = [...key.querySelectorAll(".gl")].map((g) => Math.round(g.getBoundingClientRect().left)), tx = [...key.querySelectorAll(".it")].map((i) => Math.round(i.lastElementChild.getBoundingClientRect().left)), tys = [...key.querySelectorAll(".it")].map((i) => Math.round(i.lastElementChild.getBoundingClientRect().top));
  const o = { oSymLefts: new Set(gl).size, oTextLefts: new Set(tx).size, oTextTops: new Set(tys).size, oItems: key.querySelectorAll(".it").length, oRng: key.querySelectorAll(".rng").length, oSh: key.scrollHeight, oCh: key.clientHeight, oSw: key.scrollWidth, oCw: key.clientWidth, oH: r.height, oClip: [],
    oKidsOut: kids.filter((c) => { const q = c.getBoundingClientRect(); return q.bottom > r.bottom + 1 || q.top < r.top - 1 || q.right > r.right + 1 || q.left < r.left - 1; }).length };
  for (let e = key.parentElement; e && e !== d.documentElement; e = e.parentElement) { const cs = win.getComputedStyle(e); if (cs.overflowX !== "visible" || cs.overflowY !== "visible") { const q = e.getBoundingClientRect(); if (q.bottom < r.bottom - 1 || q.right < r.right - 1) o.oClip.push(e.tagName + "#" + e.id); } }
  return o;
}
(async () => {
  try {
    for (const dom of Object.keys(DOMS)) for (const [W, H] of SIZES) {
      const f = document.createElement("iframe"); f.width = W; f.height = H; f.style.border = "0"; document.body.append(f);
      await new Promise((res) => { f.onload = res; f.src = "viewer/index.html#" + dom; });
      let ready = false; for (let i = 0; i < 1200; i++) { const d = f.contentDocument, w = f.contentWindow; if (d && d.querySelectorAll(".col").length === DOMS[dom] && w.__dx && w.__dx.ready()) { ready = true; break; } await sleep(50); }
      await sleep(300); const d = f.contentDocument;
      if (INJECT) { const st = d.createElement("style"); st.textContent = INJECT; d.head.append(st); await sleep(100); }
      const m1 = measure(d, W, H, ready); d.getElementById("keybox").open = true; await sleep(250); const m2 = measureOpen(d); out.rows.push(Object.assign({ domain: dom }, m1, m2, await switched(f.contentDocument, f.contentWindow, DOMS[dom]))); f.remove();
    }
  } catch (e) { out.error = String(e && e.stack || e); }
  document.getElementById("out").textContent = JSON.stringify(out);
})();
</script></body></html>"""

def fx(x, nd):
    """Expected text of a number the page writes with toFixed(nd) (JavaScript writes "-" before the digits of a negative number, with an ASCII hyphen): half-up rounding of the decimal value of the source number (step 12a-3: not of its binary expansion)."""
    v = dq(x)
    return ("-" if v < 0 else "") + f"{abs(v).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP):.{nd}f}"

def tpl(s, **o):
    return re.sub(r"\{(\w+)\}", lambda m: str(o.get(m.group(1), m.group(0))), s)

# ---------------------------------------------------------------- expectation from the CSVs
def load_sources(domains):
    G = json.loads((VIEWER / "data" / "glossary.json").read_text()); idx = {e["id"]: e for e in json.loads((VIEWER / "data" / "index.json").read_text())["domains"]}
    inv = pd.read_csv(PROCESSED / "inventory.csv").set_index("domain"); fn = {d: inv.loc[d, "DMS_filename"] for d in domains}
    sg = pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant", "DMS_score"]); sg = sg[sg.DMS_filename.isin(fn.values())]
    fl = pd.read_csv(PROCESSED / "variant_flags.csv", usecols=["DMS_filename", "mutant", "near_limit_low", "near_limit_high"]); fl = fl[fl.DMS_filename.isin(fn.values())]
    sealed_doms = set(" ".join(pd.read_csv(RESULTS / "sealed_bundles.csv").members).split())
    oof = {k: pd.read_csv(RESULTS / f"{k}_oof_predictions.csv", usecols=["regime", "domain", "mutant", "pred", "std"]) for k in ("m1", "m2")}
    oof = {k: v[(v.regime == "C_primary") & v.domain.isin(domains)] for k, v in oof.items()}
    sp = {k: pd.read_csv(RESULTS / f"sealed_predictions_{k}.csv", usecols=["domain", "mutant", "prediction_C_primary"]) for k in ("m1", "m2")}
    rec = {k: pd.read_csv(RESULTS / f"{k}_per_domain.csv") for k in ("m1", "m2")}; rec = {k: v[v.regime == "C_primary"] for k, v in rec.items()}
    fe = pd.read_csv(RESULTS / "final_eval_sealed.csv"); fe = fe[fe.regime == "C"]
    mean = {k: pd.read_csv(RESULTS / f"{k}_metrics.csv") for k in ("m1", "m2")}; mean = {k: v[v.regime == "C_primary"] for k, v in mean.items()}
    fs = pd.read_csv(RESULTS / "final_eval_summary.csv"); fs = fs[fs.regime == "C"]
    return dict(G=G, ui=G["ui"], idx=idx, fn=fn, sg=sg, fl=fl, sealed=sealed_doms, oof=oof, sp=sp, rec=rec, fe=fe, mean=mean, fs=fs)

def domain_table(dom, m, S):
    """DataFrame of the variants the viewer shows for a domain and model m ('m1'|'m2'): mutant, pos, aa, pred, std (NaN for sealed), meas, low, high. From the CSVs only."""
    fname = S["fn"][dom]; sealed = dom in S["sealed"]
    if sealed: P = S["sp"][m][S["sp"][m].domain == dom].rename(columns={"prediction_C_primary": "pred"}).assign(std=np.nan)[["mutant", "pred", "std"]]
    else: P = S["oof"][m][S["oof"][m].domain == dom][["mutant", "pred", "std"]]
    t = P.merge(S["sg"][S["sg"].DMS_filename == fname][["mutant", "DMS_score"]], on="mutant", how="left", validate="1:1").merge(S["fl"][S["fl"].DMS_filename == fname][["mutant", "near_limit_low", "near_limit_high"]], on="mutant", how="left", validate="1:1")
    assert not t[["DMS_score", "near_limit_low", "near_limit_high"]].isna().any().any(), dom
    t["pos"] = t.mutant.str[1:-1].astype(int); t["aa"] = t.mutant.str[-1]; t["domain"] = dom; t["aai"] = t.aa.map(AAS.index)
    t["flagged"] = (t.near_limit_low | t.near_limit_high).astype(bool); return t.rename(columns={"DMS_score": "meas"})

def flag_text(r, ui):
    return ui["yes"] + (" (low)" if r.near_limit_low else " (high)") if r.flagged else ui["no"]

def order(t):
    return t.sort_values(["pred", "domain", "pos", "aai"], ascending=[False, True, True, True], kind="stable")

def exp_rows(t, ui, sealed, glob=False):
    return [([str(i + 1)] + ([r.domain] if glob else []) + [r.mutant, f2(r.pred), ui["spread_not_saved"] if sealed or pd.isna(r["std"]) else sp2(r["std"]), f2(r.meas), flag_text(r, ui)]) for i, (_, r) in enumerate(t.iterrows())]

def exp_head(ui, M, sealed, glob=False):
    pl = ui["final_model_pred"] if sealed else ui["out_of_fold_pred"]
    return [ui["th_rank"]] + ([ui["th_domain"]] if glob else []) + [ui["th_mutant"], f"{pl}, {M} ({ui['units']})", f"{ui['th_spread']}, {M}", f"{ui['measured']} ({ui['units']})", ui["th_flag"]]

def saved_recall(dom, M, sub, S):
    m = M.lower()
    if dom in S["sealed"]: r = S["fe"][(S["fe"].model == M) & (S["fe"].domain == dom) & (S["fe"].subset == sub)]
    else: r = S["rec"][m][(S["rec"][m].domain == dom) & (S["rec"][m].subset == sub)]
    assert len(r) == 1, (dom, M, sub); r = r.iloc[0]; n = int(r.n); return n, math.ceil(TOPK_FRAC * n), float(r.recall)

def saved_mean(role, M, sub, S):
    t = S["fs"][(S["fs"].model == M) & (S["fs"].subset == sub)] if role == "sealed_final" else S["mean"][M.lower()][S["mean"][M.lower()].subset == sub]
    assert len(t) == 1, (role, M, sub); t = t.iloc[0]; return int(t.domains), float(t.recall_mean), float(t.recall_sd)

def recompute_recall(t, sub):
    """top-k recall of a DEVELOPMENT domain from the out-of-fold predictions and measured values (k = ceil(TOPK_FRAC n); prediction ties by position then amino acid; measured values have no ties)."""
    t = t if sub == "all" else t[~t.flagged]; n = len(t); k = math.ceil(TOPK_FRAC * n)
    tp = set(order(t).mutant.iloc[:k]); ty = set(t.sort_values("meas", ascending=False, kind="stable").mutant.iloc[:k]); return len(tp & ty) / k

# ---------------------------------------------------------------- browser runs
def serve_and_run(harness, tmp, chrome, timeout, budget):
    pathlib.Path(tmp, "t.html").write_text(harness)
    srv = ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=tmp)); port = srv.server_address[1]; threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        r = subprocess.run([chrome, "--headless=new", "--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--ignore-gpu-blocklist", f"--virtual-time-budget={budget}", "--dump-dom", f"http://127.0.0.1:{port}/t.html"], capture_output=True, text=True, timeout=timeout)
    finally:
        srv.shutdown()
    m = re.search(r'<pre id="out">(.*?)</pre>', r.stdout, re.S)
    if not m or m.group(1) == "running": raise SystemExit("the page did not finish (virtual time budget exhausted or Chrome failed): " + r.stderr[-300:])
    out = json.loads(html.unescape(m.group(1)))
    if out["error"]: raise SystemExit("page error: " + out["error"])
    return out

def run_ranking(doms, damage, gclick, chrome):
    tmp = tempfile.mkdtemp(); vd = pathlib.Path(tmp, "viewer"); vd.mkdir()
    for p in VIEWER.iterdir():
        if p.name != "lib": os.symlink(p, vd / p.name)
    (vd / "lib").mkdir(); (vd / "lib" / "3Dmol-min.js").write_text("")                               # no 3D library for the ranking test: the ranking does not depend on it (the legend test uses the real page)
    return serve_and_run(R_HARNESS.replace("__DOMS__", json.dumps(doms)).replace("__DAMAGE__", json.dumps(damage)).replace("__GCLICK__", json.dumps(gclick)), tmp, chrome, 3000, 2400000)["domains"]

def run_legend(doms, inject, chrome):
    tmp = tempfile.mkdtemp(); os.symlink(VIEWER, pathlib.Path(tmp, "viewer"))
    return serve_and_run(L_HARNESS.replace("__DOMS__", json.dumps(doms)).replace("__SIZES__", json.dumps(SIZES)).replace("__INJECT__", json.dumps(inject)), tmp, chrome, 3000, 2400000)["rows"]

# ---------------------------------------------------------------- comparison
def compare_domain(dom, res, S, E, cnt):
    """Compare every rendered list of one domain with the expectation; returns mismatches as tuples (domain, model, flag, which, row, column, page, source)."""
    ui, G = S["ui"], S["G"]; sealed = dom in S["sealed"]; label = S["idx"][dom]["label"]; mism = []
    def chk(model, flag, which, row, col, a, b):
        cnt["cells"] += 1; cnt["ok"] += a == b
        if a != b: mism.append((dom, model, flag, which, row, col, a, b))
    def chk_list(model, flag, which, got, rows, head):
        cnt["lists"] += 1; chk(model, flag, which, "-", "head", "|".join(got["head"]), "|".join(head)); chk(model, flag, which, "-", "n_rows", str(len(got["rows"])), str(len(rows)))
        names = [h_ for h_ in head]
        for i, (a, b) in enumerate(zip(got["rows"], rows)):
            cnt["rows"] += 1
            if len(a) != len(b): chk(model, flag, which, i + 1, "cells", str(len(a)), str(len(b))); continue
            for n_, x, y in zip(names, a, b): chk(model, flag, which, i + 1, n_, x, y)
    chk("-", "-", "view", "-", "header text", res["default"]["h2"], HEADER)
    chk("-", "-", "view", "-", "three dropdowns, closed at first", res["default"]["drops"], f"{HEADER} [closed] | {GLOBAL_HEADING} [closed] | {VAL_HEADING} [closed]")
    term = next(t["label"] for t in G["terms"] if t["id"] == "top_k_recall")
    for v in res["views"] + [dict(res["default"], model="M1", flag="exclude", default=True)]:
        M, fl = v["model"], v["flag"]; m = M.lower(); inc = fl == "include"; sub = "all" if inc else "unflagged"; subtxt = ui["rank_subset_all"] if inc else ui["rank_subset_unflagged"]; dflt = v.get("default", False)
        t = E[dom][m]; t = t if inc else t[~t.flagged]; n, k, rc = saved_recall(dom, M, sub, S); assert n == len(t), (dom, M, sub, n, len(t))
        tt = order(t); cnt["ranked"] += len(tt)
        want_n = 20 if dflt else min(n, k); want = tt.iloc[:want_n]; which = "domain" + ("/default" if dflt else "")
        D = v["dom"]
        chk_list(M, fl, which, D, exp_rows(want, ui, sealed), exp_head(ui, M, sealed))
        chk(M, fl, which, "-", "heading", D["h3"], tpl(ui["rank_domain_h"], domain=dom, model=M) + label); chk(M, fl, which, "-", "badge dashed", str(D["badgeSealed"]), str(sealed))
        chk(M, fl, which, "-", "recall line", D["recall"], f"{term}: " + tpl(ui["rank_recall_value"], recall=fx(rc, 3), k=k, n=n, subset=subtxt)); chk(M, fl, which, "-", "showing line", D["showing"], tpl(ui["rank_showing"], shown=want_n, n=n, subset=subtxt))
        if dflt: continue
        withheld = set(S["sp"][m][S["sp"][m].domain == dom].mutant) if not sealed else set(); cnt["withheld_checked"] += len(withheld); shown = {r[1] for r in D["rows"]}
        chk(M, fl, which, "-", "withheld variant in list", str(sorted(shown & withheld)), "[]")
        for role in ROLES:                                                                       # the global lists, read again in this domain's page
            L = E["_all"][m][role]; L = L if inc else L[~L.flagged]; gtab = order(L).iloc[:GLOBAL_ROWS]; sl = role == "sealed_final"; Gl = v["glob"][role]
            chk_list(M, fl, "global " + role, Gl, exp_rows(gtab, ui, sl, glob=True), exp_head(ui, M, sl, glob=True))
            dn, mn, sd = saved_mean(role, M, sub, S); counts = E["_counts"][role]
            chk(M, fl, "global " + role, "-", "heading", Gl["h3"], (ui["group_sealed"] if sl else ui["group_dev"]) + (ui["rank_badge_sealed"] if sl else ui["rank_badge_dev"])); chk(M, fl, "global " + role, "-", "badge dashed", str(Gl["badgeSealed"]), str(sl))
            chk(M, fl, "global " + role, "-", "note", Gl["note"], tpl(ui["rank_global_note"], rows=GLOBAL_ROWS, domains=counts["domains"], variants=counts["variants"] if inc else counts["unflagged"], subset=subtxt))
            chk(M, fl, "global " + role, "-", "recall line", Gl["recall"], f"{term}: " + tpl(ui["rank_global_recall"], domains=dn, model=M, subset=subtxt, mean=fx(mn, 3), sd=fx(sd, 3)))
            want_dom_role = set(gtab.domain); chk(M, fl, "global " + role, "-", "domains belong to this set", str(all((d_ in S["sealed"]) == sl for d_ in want_dom_role)), "True")
    return mism

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--self-test", action="store_true"); ap.add_argument("--only", choices=["ranking", "legend"]); ap.add_argument("--domains"); ap.add_argument("--chrome", default=CHROME); ap.add_argument("--chunk", type=int, default=8); a = ap.parse_args()
    lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s, flush=True); lines.append(s)
    idx = json.loads((VIEWER / "data" / "index.json").read_text())["domains"]; allp = {e["id"]: int(e["length"]) for e in idx}
    doms = ["RCRO_LAMBD"] if a.self_test else (a.domains.split(",") if a.domains else sorted(allp)); full = not a.self_test and not a.domains
    fail = False
    # ------------------------------------------------ part 1: ranking
    if a.only != "legend":
        S = load_sources(sorted(allp)); ui = S["ui"]
        # expected tables for all domains (the global lists need all 64), from the CSVs
        E = {d: {m: domain_table(d, m, S) for m in ("m1", "m2")} for d in sorted(allp)}
        E["_all"] = {m: {role: pd.concat([E[d][m] for d in sorted(allp) if (d in S["sealed"]) == (role == "sealed_final")], ignore_index=True) for role in ROLES} for m in ("m1", "m2")}
        E["_counts"] = {role: dict(domains=sum((d in S["sealed"]) == (role == "sealed_final") for d in allp), variants=sum(len(E[d]["m1"]) for d in allp if (d in S["sealed"]) == (role == "sealed_final")), unflagged=sum(int((~E[d]["m1"].flagged).sum()) for d in allp if (d in S["sealed"]) == (role == "sealed_final"))) for role in ROLES}
        damage = []
        if a.self_test:
            t = order(E["RCRO_LAMBD"]["m1"]); k = saved_recall("RCRO_LAMBD", "M1", "all", S)[1]; assert k >= 3
            damage = [dict(dom="RCRO_LAMBD", model="M1", flag="include", list="domain", row=2, cell=4, text="9.99"), dict(dom="RCRO_LAMBD", model="M1", flag="exclude", list="dev_oof", row=4, cell=4, text=ui["spread_not_saved"]),
                      dict(dom="RCRO_LAMBD", model="M2", flag="include", list="domain", row=0, cell=1, text=order(E["RCRO_LAMBD"]["m2"]).mutant.iloc[1]), dict(dom="RCRO_LAMBD", model="M2", flag="include", list="domain", row=1, cell=1, text=order(E["RCRO_LAMBD"]["m2"]).mutant.iloc[0])]
            say("self-test (ranking): RCRO_LAMBD, M1 include: measured of rank 3 -> 9.99; M1 exclude: spread of rank 5 in the global development list -> 'not saved for sealed run'; M2 include: mutants of ranks 1 and 2 swapped")
        say(f"viewer ranking test: {len(doms)} domains, both models, flagged variants excluded and included; Chrome headless, 3D library disabled for this part")
        # recompute of the saved recall (development domains; no browser)
        rc_n = rc_ok = 0; rc_bad = []
        for d in sorted(allp):
            if d in S["sealed"]: continue
            for M in MODELS:
                for sub in ("all", "unflagged"):
                    n, k, r = saved_recall(d, M, sub, S); x = recompute_recall(E[d][M.lower()], sub); rc_n += 1; rc_ok += abs(x - r) < 1e-12
                    if abs(x - r) >= 1e-12: rc_bad.append((d, M, sub, x, r))
        say(f"recall of the 56 development domains recomputed from the out-of-fold predictions and the measured values: {rc_ok} of {rc_n} (domain x model x subset) equal the saved value (|difference| < 1e-12)" + "".join(f"\n  DIFFERENT {b}" for b in rc_bad[:10]))
        res = {}; chunks = [doms[i:i + a.chunk] for i in range(0, len(doms), a.chunk)]
        for ch in chunks:
            say(f"  running {len(ch)} domains in the browser: {ch[0]} ... {ch[-1]}"); res.update(run_ranking({d: allp[d] for d in ch}, damage, True, a.chrome))
        rows = []; allm = []; tot = dict(lists=0, rows=0, cells=0, ok=0, ranked=0, withheld_checked=0); clicks_ok = clicks = 0; gcl = []
        say(f"\n{'domain':<14}{'role':<8}{'lists':>7}{'rows':>8}{'cells':>9}{'matched':>9}{'mismatches':>12}{'row click':>11}")
        for d in doms:
            cnt = dict(lists=0, rows=0, cells=0, ok=0, ranked=0, withheld_checked=0); mm = compare_domain(d, res[d], S, E, cnt); allm += mm
            c = res[d]["click"]; first = order(E[d]["m1"][~E[d]["m1"].flagged]).iloc[0]; cok = c is not None and c["mutant"] == first.mutant and c["pos"] == first.pos and c["mut"] == first.aa; clicks += 1; clicks_ok += cok
            if not cok: allm.append((d, "M1", "exclude", "click", 1, "position+mutant selected", str(c), f"{first.mutant} pos {first.pos}"))
            gcl += res[d]["gclick"]
            for k_ in tot: tot[k_] += cnt[k_]
            rows.append(dict(domain=d, role="sealed" if d in S["sealed"] else "dev", lists=cnt["lists"], rows=cnt["rows"], cells=cnt["cells"], cells_matched=cnt["ok"], mismatches=len(mm) + (0 if cok else 1), row_click_ok=bool(cok)))
            say(f"{d:<14}{rows[-1]['role']:<8}{cnt['lists']:>7}{cnt['rows']:>8}{cnt['cells']:>9}{cnt['ok']:>9}{len(mm):>12}{'ok' if cok else 'FAIL':>11}")
        for g in gcl:                                                                           # global click: first row of each global list (default view: M1, flagged excluded)
            Lg = E["_all"]["m1"][g["role"]]; L = order(Lg[~Lg.flagged]).iloc[0]
            ok = g["domain"] == L.domain and g["mutant"] == L.mutant and g["shown_domain"] == L.domain and g["pos"] == L.pos and g["mut"] == L.aa
            say(f"global-list click ({g['role']}): first row {g['domain']} {g['mutant']} -> page shows {g['shown_domain']}, position {g['pos']}, mutant {g['mut']} -> {'ok' if ok else 'FAIL'}")
            if not ok: allm.append((g["domain"], "M1", "exclude", "global click " + g["role"], 1, "domain+position+mutant selected", str(g), f"{L.domain} {L.mutant}"))
        say(f"\ntotal: {len(doms)} domains, {tot['lists']} lists compared (per-domain views: {tot['ranked']} variants ranked in total over the 4 views of each domain), {tot['rows']} rows, {tot['cells']} cells compared, {tot['ok']} matched, {len(allm)} mismatching; "
            f"{tot['withheld_checked']} withheld-variant lookups (each variant withheld for the sealed set in a development domain, looked for in the per-domain list of each of the 4 views of that domain: none found); per-domain row click ok in {clicks_ok} of {clicks}")
        for m_ in allm[:40]: say(f"  MISMATCH {m_[0]} {m_[1]} flagged {m_[2]} {m_[3]} row {m_[4]} {m_[5]}: page '{m_[6]}' vs source '{m_[7]}'")
        if a.self_test:
            got = sorted({(m_[0], m_[1], m_[2], m_[3], m_[4]) for m_ in allm}); exp_keys = sorted([("RCRO_LAMBD", "M1", "include", "domain", 3), ("RCRO_LAMBD", "M1", "exclude", "global dev_oof", 5), ("RCRO_LAMBD", "M2", "include", "domain", 1), ("RCRO_LAMBD", "M2", "include", "domain", 2)])
            ok = got == exp_keys and len(allm) == 4 and rc_ok == rc_n; say(f"self-test (ranking): reported {len(allm)} mismatch(es) at {got}; expected exactly {exp_keys} -> {'PASS' if ok else 'FAIL'}"); fail |= not ok
        else:
            fail |= bool(allm) or rc_ok != rc_n
            if full: pd.DataFrame(rows).to_csv(RESULTS / "test_viewer_ranking.csv", index=False); say("wrote results/test_viewer_ranking.csv")
            say("RESULT (ranking): " + ("ALL RANKINGS MATCH THE RECOMPUTATION FROM THE SOURCE FILES" if not allm else f"{len(allm)} MISMATCH(ES)"))
    # ------------------------------------------------ part 2: legend
    if a.only != "ranking":
        Gj = json.loads((VIEWER / "data" / "glossary.json").read_text()); n_items = len(Gj["key"]["items"]); H_STRIP = Gj["ui"]["h_strip"]; H_LEGEND = Gj["ui"]["h_legend"]; RANGE_PREFIX = Gj["key"]["range_template"].split("{")[0]
        CRIT = ["no empty band between strip and 3D panel (side by side)", "after choosing another domain: still no band and the 3D canvas fills its box", "strip has at most 3 rows", "scale line spans the main area", "scale line directly under the controls", "heading Sequence strip shown above the strip", "Legend dropdown closed at first and titled Legend", "Legend heading under the strip, inside the strip panel", "Legend dropdown level with Structure notes, or directly under a longer strip",
                "open: 5 items, 1 range line", "open: symbols in one column, texts in one straight column, one row each", "residue-numbering line directly under the strip, not in the key", "open: no overflow of its own", "open: items inside it", "open: not clipped by an ancestor", "3D ready"]
        def judge(r):
            return dict(zip(CRIT, [(not r["sideBySide"]) or -1 <= r["gapTo3D"] <= 14, r["swReady"] and -1 <= r["swGap"] <= 14 and abs(r["swCanvas"] - r["swBox"]) <= 2, r["stripRows"] <= 3, abs(r["legL"] - r["innerL"]) <= 1.5 and abs(r["legR"] - r["innerR"]) <= 1.5, 0 <= r["legTop"] - r["ctlBottom"] <= 20 and r["legBottom"] <= r["seqTop"] + 1,
                 r["seqText"] == H_STRIP and r["seqH"] > 0 and r["seqLeft"] >= 0 and r["seqBottom"] <= r["stripTop"] + 1, (not r["wasOpen"]) and r["sumText"] == H_LEGEND, r["sumTop"] >= r["stripBottom"] - 1 and r["inStripcol"],
                 (not r["sideBySide"]) or (abs(r["boxBottom"] - r["notesBottom"]) <= 2 if r["stripBottom"] + r["boxH"] <= r["notesBottom"] + 1 else r["sumTop"] - r["stripBottom"] <= 8), r["oItems"] == n_items and r["oRng"] == 1, r["oSymLefts"] == 1 and r["oTextLefts"] == 1 and r["oTextTops"] == n_items, r["rangeText"].startswith(RANGE_PREFIX) and 0 <= r["stripGap"] <= 12 and not r["rangeInKey"], r["oSh"] <= r["oCh"] + 1 and r["oSw"] <= r["oCw"] + 1, r["oKidsOut"] == 0, not r["oClip"], r["ready"]]))
        if a.self_test:
            for name, inj in (("key clipped to 20 px when open", "#key{max-height:20px !important;overflow:hidden !important}"), ("Legend dropdown moved above the strip", "#keybox{order:-1 !important;margin-top:0 !important}"),
                              ("scale line narrowed to 400 px", "#legend{width:400px !important}"), ("Sequence strip heading hidden", "#h-strip{display:none !important}"), ("residue-numbering line hidden", "#strip-range{display:none !important}"), ("key texts in a wrapping row again", "#key{display:flex !important;flex-wrap:wrap !important} #key .it{display:inline-flex !important;margin-right:16px}"), ("strip column left at half width (empty band)", "#stripcol{max-width:none !important; flex:1 1 360px !important} #strip{grid-template-columns:repeat(var(--strip-cols),minmax(0,12px)) !important}"), ("strip forced to 8 columns (8 rows)", "#strip{grid-template-columns:repeat(8,minmax(0,30px)) !important}")):
                R = run_legend({"RCRO_LAMBD": allp["RCRO_LAMBD"]}, inj, a.chrome); bad = [(r["W"], r["H"]) for r in R if not all(judge(r).values())]; ok = len(bad) == len(SIZES)
                say(f"self-test (legend): {name}: reported at {bad} of {list(SIZES)} -> {'PASS' if ok else 'FAIL'}"); fail |= not ok
            R = run_legend({"RCRO_LAMBD": allp["RCRO_LAMBD"]}, "", a.chrome); ok = all(all(judge(r).values()) for r in R); say(f"self-test (legend): undamaged page passes at both sizes -> {'PASS' if ok else 'FAIL'}"); fail |= not ok
        else:
            say(f"\nlegend test: {len(doms)} domains at {SIZES[0][0]}x{SIZES[0][1]} and {SIZES[1][0]}x{SIZES[1][1]}; real page, 3D library on (software WebGL); dropdown closed, then opened")
            LR = []
            for i in range(0, len(doms), a.chunk):
                ch = doms[i:i + a.chunk]; say(f"  running {len(ch)} domains in the browser: {ch[0]} ... {ch[-1]}"); LR += run_legend({d: allp[d] for d in ch}, "", a.chrome)
            crit = {}; out = []
            for r in LR:
                j = judge(r); out.append(dict(domain=r["domain"], width=r["W"], height=r["H"], scale_line_left=round(r["legL"], 1), scale_line_right=round(r["legR"], 1), content_left=round(r["innerL"], 1), content_right=round(r["innerR"], 1), strip_bottom=round(r["stripBottom"], 1),
                                              legend_title_top=round(r["sumTop"], 1), legend_title_bottom=round(r["sumBottom"], 1), legend_title_in_window=bool(r["sumTop"] >= 0 and r["sumBottom"] <= r["H"]), open_key_height=round(r["oH"], 1), side_by_side=r["sideBySide"], items=r["oItems"], range_lines=r["oRng"], items_outside=r["oKidsOut"], clipped_by=" ".join(r["oClip"]),
                                              **{k.replace(" ", "_").replace(",", "").replace(":", ""): v for k, v in j.items()}))
                for k, v in j.items(): crit.setdefault((r["W"], r["H"], k), [0, 0]); crit[(r["W"], r["H"], k)][0] += 1; crit[(r["W"], r["H"], k)][1] += bool(v)
            for W, H in SIZES:
                say(f"  {W}x{H}: " + "; ".join(f"{k}: {crit[(W, H, k)][1]}/{crit[(W, H, k)][0]}" for k in CRIT))
                mm = [o for o in out if o["width"] == W]; say(f"     (not a criterion) Legend title inside the window without scrolling: {sum(o['legend_title_in_window'] for o in mm)} of {len(mm)} domains; lowest Legend title bottom {max(o['legend_title_bottom'] for o in mm)} px of {H}; side by side in {sum(o['side_by_side'] for o in mm)} of {len(mm)}; tallest open key {max(o['open_key_height'] for o in mm)} px")
            keys = [k.replace(" ", "_").replace(",", "").replace(":", "") for k in CRIT]
            bad = [o for o in out if not all(o[k] for k in keys)]
            for o in bad[:30]: say(f"  LEGEND FAIL {o['domain']} {o['width']}x{o['height']}: {o}")
            fail |= bool(bad)
            if full: pd.DataFrame(out).to_csv(RESULTS / "test_viewer_legend.csv", index=False); say("wrote results/test_viewer_legend.csv")
            say("RESULT (legend): " + ("SCALE LINE, SEQUENCE STRIP HEADING AND LEGEND DROPDOWN AS DESIGNED IN ALL 64 DOMAINS AT BOTH SIZES" if not bad else f"{len(bad)} domain-size case(s) FAIL"))
    if full: (RESULTS / "logs").mkdir(exist_ok=True); (RESULTS / "logs" / "test_viewer_ranking.txt").write_text("\n".join(lines) + "\n")
    raise SystemExit(1 if fail else 0)

if __name__ == "__main__":
    main()

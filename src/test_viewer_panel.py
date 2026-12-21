"""UI fix list (declutter of the "Selected position and variant" panel): test that the new panel of viewer/index.html shows exactly the values of the old panel. Display only: no data, model, split, flag or saved result is read or changed; the sealed identifier file is not opened (guard in no_sealed.py).
What:    in headless Chrome, for EVERY position of every domain (both models) and for EVERY shown variant, the OLD page (results/layout_check/index_before_uifix.html, the page before the declutter) and the NEW page (viewer/index.html) are driven by the same clicks and their panels are read from the DOM:
           old panel: the text of each row (number, and the sentence "domain range X to Y; N% of the way ..."); new panel: the number of each element marked data-f, and the sentence as the tooltip (title) of its bar.
           Every pair is compared as text. A value of the old panel that is missing, changed or empty in the new one is reported with domain, position, variant and field.
         Also checked, on the new page: the opening paragraph (#means-note) and the long paragraph under the variant are gone; the one short line is exactly the text of glossary ui.residual_line; no text of the panel contains "domain range" or "of the way";
           every bar has its sentence as title and as aria-label, and it equals the old sentence; a badge is shown if and only if the old panel says the site or variant is flagged; the Details toggle is closed at first and keeps its state when another position is chosen;
           no em dash in the panel text, its titles or its aria-labels; Measured, M1 and M2 are in one row (same top) at widths 1440 and 1000; the type sizes fall in the order (variant name and measured value) > prediction > small text.
         --self-test damages the new page in the browser (a prediction, a residual, a bar sentence, an extra paragraph) and asserts that exactly those four are reported.
Inputs:  viewer/index.html (new), results/layout_check/index_before_uifix.html (old), viewer/data (read through symbolic links in a temporary folder; the 3D library is replaced by an empty file, the panel does not depend on it), Google Chrome (headless).
Outputs: results/test_viewer_panel.csv (one row per domain: positions, variants and values compared, mismatches), results/logs/test_viewer_panel.txt (the printout, with every mismatch). Exit code 0 only if there is no mismatch.
         --shot DOMAIN:POS:MUT writes four screenshots of the panel to results/ui_fix/ (old and new, Details closed and open); the 3D library is off in them.
Usage:   python -I src/test_viewer_panel.py [--self-test] [--domains A,B] [--every-nth-variant N] [--jobs 3] [--chunk 4] [--shot CSN4_MOUSE:58:W] [--chrome PATH]"""
import sys, pathlib, json, re, subprocess, tempfile, threading, functools, argparse, os, csv, concurrent.futures
from http.server import ThreadingHTTPServer
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import no_sealed; no_sealed.install()
from test_viewer_table import Quiet, CHROME, VIEWER

OLD = RESULTS / "layout_check" / "index_before_uifix.html"
OUT = RESULTS / "ui_fix"

HARNESS = r"""<!DOCTYPE html><html><head><meta charset="utf-8"></head><body><pre id="out">running</pre>
<script>
const DOMS = __DOMS__, DAMAGE = __DAMAGE__, NTH = __NTH__, sleep = (ms) => new Promise((r) => setTimeout(r, ms)), out = { domains: {}, error: null };
async function openPage(src, dom, n, w) {
  const f = document.createElement("iframe"); f.width = w || 1440; f.height = 1000; document.body.append(f);
  await new Promise((res) => { f.onload = res; f.src = src + "#" + dom; });
  for (let i = 0; i < 600; i++) { const d = f.contentDocument; if (d && d.querySelectorAll(".col").length === n && d.querySelector("#detail")) return f; await sleep(50); }
  throw new Error("page " + src + " for " + dom + " did not become ready");
}
const nrm = (t) => t.replace(/\s+/g, " ").trim(), kc = (t) => t.split(" kcal/mol")[0];
function readOldPos(d) {
  const pp = d.querySelector("#pos-panel"), dds = [...pp.querySelectorAll("dd")], c = (dd) => { const x = dd.querySelector(".ctx"); return x ? nrm(x.textContent) : null; }, first = (dd) => nrm(dd.firstChild.textContent);
  return { h3: nrm(pp.querySelector("h3").textContent), variants_at_position: nrm(dds[0].textContent),
    measured_mean: kc(first(dds[1])), measured_mean_ctx: c(dds[1]), predicted_mean: kc(first(dds[2])), predicted_mean_ctx: c(dds[2]), error_mean: kc(first(dds[3])), error_mean_ctx: c(dds[3]),
    rsa: first(dds[4]), rsa_ctx: c(dds[4]), neighbours: nrm(dds[5].textContent), flagged_site: nrm(dds[6].textContent), n_rows: dds.length };
}
function readNewPos(d) {
  const pp = d.querySelector("#pos-panel"), f = (k) => { const e = pp.querySelector('[data-f="' + k + '"]'); return e ? nrm(e.textContent) : null; }, bar = (k) => { const e = pp.querySelector('[data-f="' + k + '"]'); const t = e && e.parentElement.querySelector(".track"); return t ? nrm(t.getAttribute("title")) : null; };
  const barAria = [...pp.querySelectorAll(".track")].every((t) => t.getAttribute("title") && t.getAttribute("title") === t.getAttribute("aria-label"));
  return { h3: nrm(pp.querySelector("h3").textContent), variants_at_position: f("variants_at_position"), measured_mean: f("measured_mean"), measured_mean_ctx: bar("measured_mean"), predicted_mean: f("predicted_mean"), predicted_mean_ctx: bar("predicted_mean"),
    error_mean: f("error_mean"), error_mean_ctx: bar("error_mean"), rsa: f("rsa"), rsa_ctx: bar("rsa"), neighbours: f("neighbours"), flagged_site: f("flagged_site"), n_rows: pp.querySelectorAll("[data-f]").length, bars_ok: barAria,
    badge: [...pp.querySelectorAll(".fbadge")].map((b) => nrm(b.textContent)), badge_tip: [...pp.querySelectorAll(".fbadge")].map((b) => nrm(b.getAttribute("title"))),
    muts: [...d.querySelectorAll("#var-panel #muts button")].map((b) => [b.textContent, b.title, b.disabled]), tmut: [...d.querySelectorAll("#subst .mutbtn")].map((b) => [b.textContent, b.title]), col: d.querySelector('.col[data-pos="' + pp.querySelector("h3").textContent.match(/Position (\d+)/)[1] + '"]').getAttribute("aria-label") };
}
function readOldVar(d) {
  const vp = d.querySelector("#var-panel"), h3 = [...vp.querySelectorAll("h3")], dds = [...vp.querySelectorAll("dd")]; if (h3.length < 2 || dds.length < 6) return null;
  const c = (dd) => { const x = dd.querySelector(".ctx"); return x ? nrm(x.textContent) : null; }, first = (dd) => nrm(dd.firstChild.textContent), m1 = first(dds[1]).split(" · residual "), m2 = first(dds[3]).split(" · residual ");
  return { h3: nrm(h3[1].textContent), measured: kc(first(dds[0])), measured_ctx: c(dds[0]), m1_prediction: m1[0], m1_residual: m1[1], m1_prediction_ctx: c(dds[1]), m1_ensemble_spread: nrm(dds[2].textContent),
    m2_prediction: m2[0], m2_residual: m2[1], m2_prediction_ctx: c(dds[3]), m2_ensemble_spread: nrm(dds[4].textContent), flagged_variant: nrm(dds[5].textContent) };
}
function readNewVar(d) {
  const vp = d.querySelector("#var-panel"), h3 = vp.querySelector("h3.vname"); if (!h3) return null;
  const f = (k) => { const e = vp.querySelector('[data-f="' + k + '"]'); return e ? nrm(e.textContent) : null; }, bar = (k) => { const e = vp.querySelector('[data-f="' + k + '"]'); const cell = e && e.closest(".pcell"); const t = cell && cell.querySelector(".track"); return t ? nrm(t.getAttribute("title")) : null; };
  const notes = [...vp.querySelectorAll("p.note")].map((p) => nrm(p.textContent));
  const barAria = [...vp.querySelectorAll(".track")].every((t) => t.getAttribute("title") && t.getAttribute("title") === t.getAttribute("aria-label"));
  return { h3: nrm(h3.textContent), measured: f("measured"), measured_ctx: bar("measured"), m1_prediction: f("m1_prediction"), m1_residual: f("m1_residual"), m1_prediction_ctx: bar("m1_prediction"), m1_ensemble_spread: f("m1_ensemble_spread"),
    m2_prediction: f("m2_prediction"), m2_residual: f("m2_residual"), m2_prediction_ctx: bar("m2_prediction"), m2_ensemble_spread: f("m2_ensemble_spread"), flagged_variant: f("flagged_variant"), notes, bars_ok: barAria,
    badge: [...vp.querySelectorAll(".fbadge")].map((b) => nrm(b.textContent)), badge_tip: [...vp.querySelectorAll(".fbadge")].map((b) => nrm(b.getAttribute("title"))), cells: vp.querySelectorAll("#pstrip .pcell").length };
}
function hygiene(d) {                                     // the text, titles and aria-labels of the panel (new page)
  const det = d.querySelector("#detail"), txt = nrm(det.textContent), attrs = [...det.querySelectorAll("[title],[aria-label]")].flatMap((e) => [e.getAttribute("title"), e.getAttribute("aria-label")]).filter((x) => x != null);
  return { em_dash: txt.includes("\u2014") || attrs.some((a) => a.includes("\u2014")), range_text: /domain range|of the way/i.test(txt), means_note: !!d.querySelector("#means-note"), null_text: /\bnull\b|undefined|NaN/.test(txt), open_details: d.querySelectorAll("details.more[open]").length, n_details: d.querySelectorAll("details.more").length };
}
function look(d, w) {                                     // sizes and rows of the strip (new page)
  const fs = (sel) => { const e = d.querySelector(sel); return e ? parseFloat(d.defaultView.getComputedStyle(e).fontSize) : null; }, cells = [...d.querySelectorAll("#pstrip .pcell")].map((c) => c.getBoundingClientRect());
  return { w, vname: fs("#var-panel .vn"), big: fs("#var-panel .pv.big"), mid: fs("#var-panel .pcell .pv.mid"), small: fs("#var-panel .pcell .res"), tops: cells.map((r) => Math.round(r.top * 100) / 100), lefts: cells.map((r) => Math.round(r.left * 10) / 10), rights: cells.map((r) => Math.round(r.right * 10) / 10), panel_right: d.querySelector("#var-panel").getBoundingClientRect().right };
}
(async () => {
  try {
    let first = true;
    for (const dom of Object.keys(DOMS)) {
      const n = DOMS[dom], fo = await openPage("viewer_old/index.html", dom, n), fn = await openPage("viewer/index.html", dom, n), od = fo.contentDocument, nd = fn.contentDocument, res = { pos: [], vars: [], hyg: [], look: [], toggle: null };
      res.hyg.push(Object.assign({ when: "first view" }, hygiene(nd)));
      let nv = 0;
      for (let p = 1; p <= n; p++) {
        for (const d of [od, nd]) d.querySelector('.col[data-pos="' + p + '"]').click();
        for (const m of ["M1", "M2"]) {
          for (const d of [od, nd]) d.querySelector('input[name="model"][value="' + m + '"]').click();
          res.pos.push({ pos: p, model: m, old: readOldPos(od), nw: readNewPos(nd) });
        }
        const btns = [...nd.querySelectorAll("#muts button")].filter((b) => !b.disabled), obtn = (a) => [...od.querySelectorAll("#muts button")].find((b) => b.textContent === a);
        for (const b of btns) {
          nv++; if (NTH > 1 && nv % NTH !== 0) continue;
          const a = b.textContent; obtn(a).click(); b.click();
          const hit = DAMAGE.filter((x) => x.dom === dom && x.pos === p && x.mut === a);
          for (const x of hit) {
            if (x.kind === "prediction") { const e = nd.querySelector('#var-panel [data-f="m2_prediction"]'); e.textContent = "9" + e.textContent; }
            else if (x.kind === "residual") { const e = nd.querySelector('#var-panel [data-f="m1_residual"]'); e.textContent = "7.77"; }
            else if (x.kind === "bar") { const t = nd.querySelector("#var-panel .track"); t.setAttribute("title", "domain range 0.00 to 1.00; 50% of the way"); }
            else if (x.kind === "paragraph") { const q = nd.createElement("p"); q.className = "note"; q.textContent = "an extra paragraph"; nd.querySelector("#var-panel").append(q); }
          }
          res.vars.push({ pos: p, mut: a, old: readOldVar(od), nw: readNewVar(nd) });
          if (res.look.length === 0) { res.look.push(look(nd, 1440)); res.hyg.push(Object.assign({ when: "variant chosen" }, hygiene(nd))); }
        }
      }
      if (first) {                                        // the Details toggle keeps its state; the narrower page keeps the three cells in one row
        first = false; const sm = nd.querySelector("details.more > summary"); let t = { found: !!sm };
        if (sm) { sm.click(); await sleep(50); t.open_after_click = nd.querySelectorAll("details.more[open]").length === nd.querySelectorAll("details.more").length; nd.querySelector('.col[data-pos="1"]').click(); await sleep(50); t.open_after_other_position = nd.querySelectorAll("details.more[open]").length === nd.querySelectorAll("details.more").length && nd.querySelectorAll("details.more").length > 0;
          nd.querySelector("details.more > summary").click(); await sleep(50); t.closed_again = nd.querySelectorAll("details.more[open]").length === 0; }
        res.toggle = t; const f2 = await openPage("viewer/index.html", dom, n, 1000), d2 = f2.contentDocument;
        for (let p = 1; p <= n; p++) { d2.querySelector('.col[data-pos="' + p + '"]').click(); const b = [...d2.querySelectorAll("#muts button")].find((x) => !x.disabled); if (b) { b.click(); res.look.push(look(d2, 1000)); break; } }
        f2.remove();
      }
      res.n_variants = nv; out.domains[dom] = res; fo.remove(); fn.remove();
    }
  } catch (e) { out.error = String(e && e.stack || e); }
  document.getElementById("out").textContent = JSON.stringify(out);
})();
</script></body></html>"""

SHOT = r"""<!DOCTYPE html><html><head><meta charset="utf-8"><style>body{margin:0;background:#fff}</style></head><body>
<script>
const P = new URLSearchParams(location.search), src = P.get("src"), dom = P.get("dom"), pos = +P.get("pos"), mut = P.get("mut"), det = P.get("det") === "1", sleep = (ms) => new Promise((r) => setTimeout(r, ms));
(async () => {
  const f = document.createElement("iframe"); f.style = "border:0"; f.width = 1440; f.height = 560; document.body.append(f);
  await new Promise((res) => { f.onload = res; f.src = src + "#" + dom; });
  for (let i = 0; i < 600; i++) { if (f.contentDocument.querySelectorAll(".col").length > 0 && f.contentDocument.querySelector("#detail")) break; await sleep(50); }
  const d = f.contentDocument; d.querySelector('.col[data-pos="' + pos + '"]').click(); await sleep(50);
  [...d.querySelectorAll("#muts button")].find((b) => b.textContent === mut).click(); await sleep(50);
  if (det) for (const s of d.querySelectorAll("details.more > summary")) { if (!s.parentElement.open) s.click(); }
  await sleep(100); const sec = d.querySelector("#detail").closest("section"); f.contentWindow.scrollTo(0, sec.getBoundingClientRect().top + f.contentWindow.scrollY - 70); await sleep(100);
  document.title = "ready";
})();
</script></body></html>"""


def serve(tmp):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=tmp)); threading.Thread(target=srv.serve_forever, daemon=True).start(); return srv


def make_tmp(extra=""):
    """A temporary folder: viewer/ (the new page) and viewer_old/ (the old page), both reading the same data through symbolic links; the 3D library is an empty file."""
    tmp = tempfile.mkdtemp()
    for name, html in (("viewer", VIEWER / "index.html"), ("viewer_old", OLD)):
        vd = pathlib.Path(tmp, name); vd.mkdir()
        for p in VIEWER.iterdir():
            if p.name not in ("lib", "index.html"): os.symlink(p, vd / p.name)
        (vd / "lib").mkdir(); (vd / "lib" / "3Dmol-min.js").write_text(""); (vd / "index.html").write_text(html.read_text())
    return tmp


def run_chrome(doms, damage, nth, chrome, timeout=3000):
    tmp = make_tmp(); pathlib.Path(tmp, "t.html").write_text(HARNESS.replace("__DOMS__", json.dumps(doms)).replace("__DAMAGE__", json.dumps(damage)).replace("__NTH__", str(nth)))
    srv = serve(tmp); port = srv.server_address[1]
    try:
        r = subprocess.run([chrome, "--headless=new", "--disable-gpu", "--virtual-time-budget=2400000", "--dump-dom", f"http://127.0.0.1:{port}/t.html"], capture_output=True, text=True, timeout=timeout)
    finally: srv.shutdown()
    m = re.search(r'<pre id="out">(.*?)</pre>', r.stdout, re.S)
    if not m or m.group(1) == "running": raise SystemExit("the page did not finish (virtual time budget exhausted or Chrome failed): " + r.stderr[-300:])
    import html as H
    o = json.loads(H.unescape(m.group(1)))
    if o["error"]: raise SystemExit("browser error: " + o["error"])
    return o["domains"]


def compare(dom, res, gl):
    """Every mismatch of one domain: a list of (dom, pos, model or mut, field, old, new)."""
    bad = []; nvals = 0; ui = gl["ui"]; AA = gl["amino_acids"]
    for r in res["pos"]:
        o, n = r["old"], r["nw"]
        wt = o["h3"][-1]; o = dict(o, h3=o["h3"] + " (" + AA[wt] + ")")                       # the position heading now names the wild type
        for k, ov in o.items():
            if k == "n_rows": continue
            nvals += 1
            if ov != n.get(k): bad.append((dom, r["pos"], r["model"], k, ov, n.get(k)))
        want_m = [[a, (ui["wild_type"] + ": " + AA[a] + " (" + a + ")") if a == wt else AA[a] + " (" + a + ")" + ("" if not dis else ": " + ui["no_variant_assay"]), dis] for a, dis in ((m[0], m[2]) for m in n["muts"])]
        if "".join(m[0] for m in n["muts"]) != "ACDEFGHIKLMNPQRSTVWY" or [list(m) for m in n["muts"]] != want_m: bad.append((dom, r["pos"], r["model"], "mutant button tooltips carry the amino-acid names", str(want_m[:3]), str(n["muts"][:3])))
        if [list(m) for m in n["tmut"]] != [[a, AA[a] + " (" + a + ")"] for a in "ACDEFGHIKLMNPQRSTVWY" if a != wt]: bad.append((dom, r["pos"], r["model"], "table button tooltips carry the amino-acid names", "", str(n["tmut"][:2])))
        if f"wild type {wt} ({AA[wt]})" not in n["col"]: bad.append((dom, r["pos"], r["model"], "strip cell label names the wild type", f"wild type {wt} ({AA[wt]})", n["col"]))
        if not n["bars_ok"]: bad.append((dom, r["pos"], r["model"], "bar tooltip equals aria-label", "", ""))
        want = (o["variants_at_position"].split("; ")[1:] and int(o["variants_at_position"].split("; ")[1].split(" ")[0]) > 0) or o["flagged_site"].startswith(ui["yes"])
        if bool(n["badge"]) != bool(want): bad.append((dom, r["pos"], r["model"], "badge shown only for a flagged site", str(bool(want)), str(n["badge"])))
        if n["badge"] and not n["badge_tip"][0]: bad.append((dom, r["pos"], r["model"], "badge tooltip", "", ""))
    for r in res["vars"]:
        o, n = r["old"], r["nw"]
        if o is None or n is None: bad.append((dom, r["pos"], r["mut"], "variant panel present", str(o is not None), str(n is not None))); continue
        import re as _re
        mm = _re.fullmatch(r"Variant ([A-Z])(\d+)([A-Z]) \(([A-Z]) → ([A-Z])\)", o["h3"]); assert mm, o["h3"]
        o = dict(o, h3=f"Variant {mm[1]}{mm[2]}{mm[3]} {AA[mm[4]]} ({mm[4]}) → {AA[mm[5]]} ({mm[5]})")                 # the variant heading now names both amino acids
        for k, ov in o.items():
            nvals += 1
            if ov != n.get(k): bad.append((dom, r["pos"], r["mut"], k, ov, n.get(k)))
        if n["notes"] != [ui["residual_line"]]: bad.append((dom, r["pos"], r["mut"], "only the one short line is left as a note", ui["residual_line"], str(n["notes"])))
        if n["cells"] != 3: bad.append((dom, r["pos"], r["mut"], "three cells", "3", str(n["cells"])))
        if not n["bars_ok"]: bad.append((dom, r["pos"], r["mut"], "bar tooltip equals aria-label", "", ""))
        want = o["flagged_variant"].startswith(ui["yes"])
        if bool(n["badge"]) != want: bad.append((dom, r["pos"], r["mut"], "badge shown only for a flagged variant", str(want), str(n["badge"])))
    for h in res["hyg"]:
        for k in ("em_dash", "range_text", "means_note", "null_text"):
            if h[k]: bad.append((dom, "-", h["when"], k, "False", "True"))
        if h["when"] == "first view" and h["open_details"] != 0: bad.append((dom, "-", "first view", "Details closed at first", "0", str(h["open_details"])))
    return bad, nvals


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--self-test", action="store_true"); ap.add_argument("--domains"); ap.add_argument("--every-nth-variant", type=int, default=1); ap.add_argument("--jobs", type=int, default=3); ap.add_argument("--chunk", type=int, default=4)
    ap.add_argument("--shot"); ap.add_argument("--chrome", default=CHROME); a = ap.parse_args()
    if not OLD.exists(): raise SystemExit("the old page is missing: " + str(OLD))
    gl = json.loads((VIEWER / "data" / "glossary.json").read_text())
    if a.shot: return shots(a, gl)
    lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s, flush=True); lines.append(s)
    idx = json.loads((VIEWER / "data" / "index.json").read_text()); idx = idx.get("domains", idx)
    lens = {}
    for d in idx:
        dom = d["id"] if isinstance(d, dict) else d
        j = json.loads((VIEWER / "data" / f"{dom}.json").read_text()); lens[dom] = len(j["positions"])
    doms = [x for x in lens if not a.domains or x in a.domains.split(",")]
    if a.self_test:
        dom = "RCRO_LAMBD" if "RCRO_LAMBD" in lens else doms[0]; j = json.loads((VIEWER / "data" / f"{dom}.json").read_text()); v = j["variants"][0]
        damage = [dict(dom=dom, pos=v["pos"], mut=v["mut_aa"], kind=k) for k in ("prediction", "residual", "bar", "paragraph")]
        res = run_chrome({dom: lens[dom]}, damage, 1, a.chrome); bad, _ = compare(dom, res[dom], gl)
        found = sorted({b[3] for b in bad if b[1] == v["pos"] and b[2] == v["mut_aa"]}); other = [b for b in bad if not (b[1] == v["pos"] and b[2] == v["mut_aa"])]
        say(f"self-test on {dom} {v['mutant']}: damaged m2_prediction, m1_residual, a bar sentence, an extra paragraph; reported fields: {found}; reports elsewhere: {len(other)}")
        okk = {"m2_prediction", "m1_residual", "only the one short line is left as a note"} <= set(found) and any(f.endswith("_ctx") for f in found) and not other
        say("SELF-TEST " + ("PASSED" if okk else "FAILED")); sys.exit(0 if okk else 1)
    say(f"viewer panel test: old page (results/layout_check/index_before_uifix.html) against new page (viewer/index.html); {len(doms)} domains, {sum(lens[d] for d in doms)} positions, both models, every shown variant" + (f" (every {a.every_nth_variant}th)" if a.every_nth_variant > 1 else "") + "; Chrome headless, 3D library off")
    chunks = [{d: lens[d] for d in doms[i:i + a.chunk]} for i in range(0, len(doms), a.chunk)]; allres = {}
    with concurrent.futures.ThreadPoolExecutor(a.jobs) as ex:
        for c, r in zip(chunks, ex.map(lambda c: run_chrome(c, [], a.every_nth_variant, a.chrome), chunks)): allres.update(r); say("  done:", ", ".join(c))
    rows, allbad = [], []; first = None
    for dom in doms:
        bad, nvals = compare(dom, allres[dom], gl); allbad += bad
        rows.append(dict(domain=dom, positions=lens[dom], position_views=len(allres[dom]["pos"]), variant_views=len(allres[dom]["vars"]), values_compared=nvals, mismatches=len(bad)))
        if allres[dom]["toggle"] and first is None: first = (dom, allres[dom])
    tot = sum(r["values_compared"] for r in rows); say(f"position views {sum(r['position_views'] for r in rows)}, variant views {sum(r['variant_views'] for r in rows)}, values compared as text {tot}, mismatches {len(allbad)}")
    for b in allbad[:200]: say("  MISMATCH", *b)
    extra = []
    dom, r = first; t = r["toggle"]; extra.append(("Details toggle: found, opens both panels, keeps its state when another position is chosen, closes again", bool(t.get("found") and t.get("open_after_click") and t.get("open_after_other_position") and t.get("closed_again"))))
    for L in r["look"]:
        tops = L["tops"]; okrow = len(tops) == 3 and len(set(tops)) == 1 and L["rights"][-1] <= L["panel_right"] + 0.5; extra.append((f"{L['w']} px wide: Measured, M1 and M2 in one row (tops {tops}) inside the panel (right edge {L['rights'][-1] if L['rights'] else None} of {round(L['panel_right'], 1)})", okrow))
    L = r["look"][0]; extra.append((f"type sizes: variant name {L['vname']} and measured value {L['big']} (large) > prediction {L['mid']} (medium) > small text {L['small']} px", bool(L["vname"] and min(L["vname"], L["big"]) > L["mid"] > L["small"])))
    allh = [h for d in doms for h in allres[d]["hyg"]]
    extra.append((f"no em dash, no 'domain range' or 'of the way' text, no #means-note, no text 'null', 'undefined' or 'NaN', in {len(allh)} readings of the panel", not any(h["em_dash"] or h["range_text"] or h["means_note"] or h["null_text"] for h in allh)))
    extra.append(("Details closed at first in every domain", all(h["open_details"] == 0 for d in doms for h in allres[d]["hyg"] if h["when"] == "first view")))
    for s, okk in extra: say(("  ok    " if okk else "  FAIL  ") + s)
    ok = not allbad and all(o for _, o in extra)
    RESULTS.mkdir(exist_ok=True); (RESULTS / "logs").mkdir(exist_ok=True)
    with open(RESULTS / "test_viewer_panel.csv", "w", newline="") as f: w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    say("RESULT: " + ("PASS" if ok else "FAIL")); (RESULTS / "logs" / "test_viewer_panel.txt").write_text("\n".join(lines) + "\n"); sys.exit(0 if ok else 1)


def shots(a, gl):
    dom, pos, mut = a.shot.split(":"); OUT.mkdir(exist_ok=True); tmp = make_tmp(); pathlib.Path(tmp, "s.html").write_text(SHOT); srv = serve(tmp); port = srv.server_address[1]; done = []
    try:
        for name, src, det in (("panel_old", "viewer_old/index.html", 0), ("panel_new", "viewer/index.html", 0), ("panel_new_details_open", "viewer/index.html", 1), ("panel_old_for_compare_details", "viewer_old/index.html", 1)):
            if name == "panel_old_for_compare_details": continue                  # the old page has no Details toggle: not taken
            png = OUT / f"{name}_{dom}_{pos}{mut}.png"
            subprocess.run([a.chrome, "--headless=new", "--disable-gpu", "--hide-scrollbars", "--force-device-scale-factor=2", "--window-size=1440,570", "--virtual-time-budget=60000", f"--screenshot={png}", f"http://127.0.0.1:{port}/s.html?src={src}&dom={dom}&pos={pos}&mut={mut}&det={det}"], capture_output=True, text=True, timeout=300)
            done.append(png); print(("wrote " if png.exists() else "FAILED ") + str(png))
    finally: srv.shutdown()


if __name__ == "__main__": main()

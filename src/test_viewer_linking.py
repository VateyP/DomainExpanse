"""Day 9 step 7: test the strip <-> 3D linking of viewer/index.html in headless Chrome. It reads saved files and drives the page; no model, split, flag or saved result is touched; the sealed identifier file is not opened (guard in no_sealed.py).
What:    for EVERY position of RCRO_LAMBD (insertion codes), SPTN1_CHICK (numbering jump), PITX2_HUMAN (chain P), VILI_CHICK (chain X), SPA_STAAU (2 chains in the source file) and SCIN_STAAR (modified residues MSE) it
         (A) clicks the strip cell and reads, from the 3Dmol model itself (atoms carrying the 'selected' stick style), the highlighted residue; asserts its chain, residue number, insertion code and three-letter name equal the expected ones, that exactly
             one residue is highlighted, that the strip cell is the one selected, and that the residues drawn as neighbours equal the JSON's neighbours_5A (mapped to residues);
         (B) clicks the residue IN THE 3D CANVAS: it projects the residue's C-alpha (3Dmol's own modelToScreen), sends mousedown and mouseup there, and asserts that the strip cell selected is the position of the residue the 3D pick returned.
             Outcome per click: 'picked the intended residue' (and the selection equals the map); 'picked another assayed residue in front' (occlusion in the view; the selection must then equal that residue's map entry); 'picked a PDB residue that is not an assayed position' (the selection must stay as it was and the note must name the residue); or 'no pick' (a failure).
         Expected values come from files, not from the page: data/processed/position_maps.csv (chain, PDB residue number, insertion code, amino acid), viewer/data/<domain>.json (must equal the map), and viewer/structures/<PDB>.pdb (the residue must exist there with a
         three-letter name whose one-letter code equals the map's amino acid). These file-to-file checks run first and any difference stops the test.
         Step 8 additions: (C) after a click that lands on an assayed residue (the intended one or one in front of it) the position panel heading must name the picked residue (chain, PDB number with insertion code, wild type) and the 3D note must name its three-letter name and number;
         (D) click targets: for SPTN1_CHICK and SCIN_STAAR the 3D canvas is rendered as the page draws it and again with the click spheres made transparent (same view; with no selection and with position 5 selected); the largest per-channel pixel difference must be <= 5 of 255
             (criterion fixed before the run: the spheres are drawn at 2% opacity), and a positive control with opaque spheres must differ by more than 50, so the comparison can see a visible sphere.
         --self-test runs RCRO_LAMBD with a damaged expectation (a residue number shifted by 1, a wrong residue name and a dropped insertion code) and asserts that the test reports exactly those failures.
Inputs:  viewer/index.html, viewer/lib/3Dmol-min.js, viewer/data/<domain>.json, viewer/structures/<PDB>.pdb, data/processed/position_maps.csv; Google Chrome (headless, software WebGL).
Outputs: results/test_viewer_linking.csv (one row per position; step 8 adds the column panel_names_picked_residue), results/logs/test_viewer_linking.txt (the printout). Exit code 0 only if there is no failure.
Usage:   python -I src/test_viewer_linking.py [--self-test] [--chrome PATH]"""
import sys, pathlib, json, re, html, subprocess, tempfile, threading, functools, argparse, os
from http.server import ThreadingHTTPServer, SimpleHTTPRequestHandler
import pandas as pd
from Bio.Data.PDBData import protein_letters_3to1_extended as T31
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import no_sealed; no_sealed.install()

DOMAINS = ["RCRO_LAMBD", "SPTN1_CHICK", "PITX2_HUMAN", "VILI_CHICK", "SPA_STAAU", "SCIN_STAAR"]
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
VIEWER = ROOT / "viewer"
SITE = "viewer"      # the address the page is served under (--site; for example domainexpanse/viewer for a GitHub Pages project site)

HARNESS = r"""<!DOCTYPE html><html><head><meta charset="utf-8"></head><body><pre id="out">running</pre>
<script>
const EXPECT = __EXPECT__, SPHERE = __SPHERE__, sleep = (ms) => new Promise((r) => setTimeout(r, ms)), out = { domains: {}, spheres: {}, error: null };
const key = (c, r, i) => c + "|" + r + "|" + (i || ""), sameSet = (a, b) => a.length === b.length && new Set(a).size === a.length && a.every((x) => b.includes(x));
async function openDomain(dom) {
  const f = document.createElement("iframe"); f.width = 1440; f.height = 1000; document.body.append(f);
  await new Promise((res) => { f.onload = res; f.src = "viewer/index.html#" + dom; });
  for (let i = 0; i < 400; i++) { const w = f.contentWindow; if (w.__dx && w.__dx.ready() && w.document.querySelectorAll(".col").length) return f; await sleep(100); }
  throw new Error("page for " + dom + " did not become ready");
}
const matches = (s, e) => s.sel.length === 1 && s.sel[0].chain === e.chain && s.sel[0].resi === e.resi && s.sel[0].icode === e.icode && s.sel[0].resn === e.resn;
(async () => {
  try {
    for (const dom of Object.keys(EXPECT)) {
      const E = EXPECT[dom], f = await openDomain(dom), w = f.contentWindow, d = f.contentDocument, dx = w.__dx, rows = [], byKey = {};
      for (const e of E) byKey[key(e.chain, e.resi, e.icode)] = e;
      for (const e of E) {
        const row = { pos: e.pos };
        d.querySelector('.col[data-pos="' + e.pos + '"]').click(); let s = dx.state();                      // (A) strip -> 3D
        row.a_ok = s.strip.length === 1 && s.strip[0] === e.pos && matches(s, e) && sameSet(s.nb.map((x) => x.key), e.nb);
        row.a_got = s.sel.map((x) => x.chain + " " + x.resn + " " + x.resi + (x.icode || "")).join(",") + " | strip " + s.strip.join(",") + " | nb " + s.nb.length + "/" + e.nb.length;
        const other = e.pos % E.length + 1; d.querySelector('.col[data-pos="' + other + '"]').click();       // (B) 3D -> strip: first move the selection away, reset the view
        const v = dx.viewer(); v.zoomTo(); v.render();
        const at = v.selectedAtoms({ chain: e.chain, resi: e.resi, icode: e.icode ? e.icode : " " }), a = at.find((x) => x.atom === "CA") || at[0];
        if (!a) { row.b = "no_atom"; row.b_ok = false; rows.push(row); continue; }
        dx.lastPick = null; const sc = v.modelToScreen({ x: a.x, y: a.y, z: a.z }), cv = d.querySelector("#v3d canvas"), cx = sc.x - w.pageXOffset, cy = sc.y - w.pageYOffset;
        for (const type of ["mousedown", "mouseup"]) cv.dispatchEvent(new w.MouseEvent(type, { clientX: cx, clientY: cy, bubbles: true, button: 0 }));
        s = dx.state(); const p = dx.lastPick;
        const named = (t) => { const h3 = d.querySelector("#pos-panel h3"), txt = h3 ? h3.textContent : ""; return txt.includes("PDB " + t.chain + " " + t.resi + t.icode) && txt.includes("Wild type " + t.wt) && d.getElementById("v3d-pick").textContent.includes(p.resn + " " + p.resi + p.icode); };   // step 8: the panel names the residue that was picked (chain, PDB number, wild type), and so does the 3D note
        if (!p) { row.b = "no_pick"; row.b_ok = false; }
        else {
          const pk = key(p.chain, p.resi, p.icode), t = byKey[pk]; row.picked = p.chain + " " + p.resn + " " + p.resi + p.icode;
          if (pk === key(e.chain, e.resi, e.icode)) { row.b = "intended"; row.named = named(e); row.b_ok = s.strip.length === 1 && s.strip[0] === e.pos && matches(s, e) && row.named; }
          else if (t) { row.b = "other_in_front"; row.named = named(t); row.b_ok = s.strip.length === 1 && s.strip[0] === t.pos && matches(s, t) && row.named; }
          else { row.b = "unmapped_in_front"; row.b_ok = s.strip.length === 1 && s.strip[0] === other && d.getElementById("v3d-pick").textContent.includes(p.resn + " " + p.resi + p.icode); }     // a PDB residue that is not an assayed position: the selection must stay and the note must name it
        }
        rows.push(row);
      }
      out.domains[dom] = rows; f.remove();
    }
    const px = async (v) => { const img = new Image(); img.src = v.pngURI(); await img.decode(); const c = document.createElement("canvas"); c.width = img.width; c.height = img.height; const g = c.getContext("2d"); g.drawImage(img, 0, 0); return g.getImageData(0, 0, c.width, c.height).data; };
    const diff = (A, B) => { let n = 0, mx = 0; for (let i = 0; i < A.length; i += 4) { const m = Math.max(Math.abs(A[i] - B[i]), Math.abs(A[i + 1] - B[i + 1]), Math.abs(A[i + 2] - B[i + 2])); if (m > 0) n++; if (m > mx) mx = m; } return { pixels: A.length / 4, differing: n, max: mx }; };
    for (const dom of Object.keys(SPHERE)) {                                  // step 8: are the click targets (almost invisible C-alpha spheres) visible? same view, with and without them
      const f = await openDomain(dom), d = f.contentDocument, v = f.contentWindow.__dx.viewer(); out.spheres[dom] = {};
      for (const state of ["no selection", "position 5 selected"]) {
        if (state !== "no selection") d.querySelector('.col[data-pos="5"]').click();
        v.zoomTo(); v.render(); const A = await px(v);                         // as the page draws it (click targets present)
        v.addStyle({ atom: "CA" }, { sphere: { radius: 0.6, opacity: 0.001 } }); v.render(); const B = await px(v);   // click targets made (almost) fully transparent
        v.addStyle({ atom: "CA" }, { sphere: { radius: 0.6, opacity: 1 } }); v.render(); const C = await px(v);       // positive control: opaque spheres must be detected
        out.spheres[dom][state] = { as_drawn_vs_transparent: diff(A, B), positive_control_opaque_vs_transparent: diff(C, B) };
      }
      f.remove();
    }
  } catch (e) { out.error = String(e && e.stack || e); }
  document.getElementById("out").textContent = JSON.stringify(out);
})();
</script></body></html>"""

class Quiet(SimpleHTTPRequestHandler):
    def log_message(self, *a): pass

def expectations(domains, damage=False):
    pm = pd.read_csv(PROCESSED / "position_maps.csv"); inv = pd.read_csv(PROCESSED / "inventory.csv").set_index("domain"); E = {}; lines = []; bad = []
    for dom in domains:
        doc = json.loads((VIEWER / "data" / f"{dom}.json").read_text()); P = doc["positions"]; pdb = inv.loc[dom, "pdb"]; fn = inv.loc[dom, "DMS_filename"]; m = pm[pm.DMS_filename == fn].sort_values("target_pos").reset_index(drop=True)
        names = {}                                                               # residue name in the trimmed structure file the page loads
        for l in (VIEWER / "structures" / f"{pdb}.pdb").read_text().splitlines():
            if l[:6] in ("ATOM  ", "HETATM"): names[(l[21], int(l[22:26]), l[26].strip())] = l[17:20].strip()
        assert len(P) == len(m) == int(inv.loc[dom, "seq_len"]), (dom, len(P), len(m))
        nbkeys = {p["pos"]: [(P[q - 1]["pdb_chain"], P[q - 1]["pdb_resnum"], P[q - 1]["pdb_icode"]) for q in p["neighbours_5A"] if P[q - 1]["pdb_resnum"] is not None] for p in P}
        E[dom] = []; n_ic = n_mod = 0
        for p, r in zip(P, m.itertuples()):
            ic = "" if pd.isna(r.pdb_icode) else str(r.pdb_icode).strip(); k = (r.chain, int(r.pdb_resseq), ic)
            if not ((p["pdb_chain"], p["pdb_resnum"], p["pdb_icode"]) == k and p["pos"] == r.target_pos and p["wt_aa"] == r.target_aa == r.pdb_aa and k in names and T31.get(names[k].upper(), "?") == r.target_aa):
                bad.append(f"{dom} position {p['pos']}: JSON {(p['pdb_chain'], p['pdb_resnum'], p['pdb_icode'])} / map {k} / structure file {names.get(k)}")
            n_ic += bool(ic); n_mod += names.get(k, "") not in ("", ) and names[k].upper() == "MSE"
            E[dom].append(dict(pos=p["pos"], wt=p["wt_aa"], chain=k[0], resi=k[1], icode=k[2], resn=names.get(k, "?"), nb=[f"{c}|{n}|{i}" for c, n, i in nbkeys[p["pos"]]]))
        lines.append(f"{dom}: {len(P)} positions; chains {sorted({e['chain'] for e in E[dom]})}; with insertion code {n_ic}; modified residues (MSE) {n_mod}; JSON = position map = structure file residue (chain, number, insertion code, amino acid) for all {len(P) - sum(dom in b for b in bad)}")
    if damage:                                                                   # self-test: three deliberate errors
        e = E["RCRO_LAMBD"]; e[55]["resi"] += 1; e[56]["resn"] = "XXX"; i = next(k for k, x in enumerate(e) if x["icode"] and k > 56); e[i]["icode"] = ""
        lines.append(f"damaged expectation: RCRO_LAMBD position {e[55]['pos']} residue number +1, position {e[56]['pos']} residue name XXX, position {e[i]['pos']} insertion code dropped")
    return E, lines, bad

SPHERES = {}

def run_chrome(E, chrome, timeout=1500, sphere_doms=()):
    tmp = tempfile.mkdtemp(); os.makedirs(os.path.dirname(os.path.join(tmp, SITE)) or tmp, exist_ok=True); os.symlink(VIEWER, os.path.join(tmp, SITE)); pathlib.Path(tmp, "t.html").write_text(HARNESS.replace("__EXPECT__", json.dumps(E)).replace("__SPHERE__", json.dumps({d: 1 for d in sphere_doms})).replace("viewer/index.html", SITE + "/index.html"))
    srv = ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=tmp)); port = srv.server_address[1]; threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        r = subprocess.run([chrome, "--headless=new", "--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--ignore-gpu-blocklist", "--disable-gpu-sandbox", "--disable-ipc-flooding-protection", "--virtual-time-budget=900000", "--dump-dom", f"http://127.0.0.1:{port}/t.html"],
                           capture_output=True, text=True, timeout=timeout)
    finally:
        srv.shutdown()
    m = re.search(r'<pre id="out">(.*?)</pre>', r.stdout, re.S)
    if not m or m.group(1) == "running": raise SystemExit("the page did not finish (virtual time budget exhausted or Chrome failed): " + r.stderr[-300:])
    out = json.loads(html.unescape(m.group(1)))
    if out["error"]: raise SystemExit("page error: " + out["error"])
    SPHERES.clear(); SPHERES.update(out["spheres"]); return out["domains"]

def summarise(E, res, say):
    rows = []; nfail = 0
    say(f"{'domain':<13}{'positions':>10}{'strip->3D ok':>14}{'3D->strip: intended':>21}{'other in front':>16}{'unmapped in front':>19}{'no pick':>9}{'failures':>10}")
    for dom, R in res.items():
        a = sum(r["a_ok"] for r in R); b = {k: sum(r.get("b") == k and r["b_ok"] for r in R) for k in ("intended", "other_in_front", "unmapped_in_front")}; npk = sum(r.get("b") in ("no_pick", "no_atom") for r in R)
        fails = [r for r in R if not r["a_ok"] or not r["b_ok"]]; nfail += len(fails)
        say(f"{dom:<13}{len(R):>10}{a:>14}{b['intended']:>21}{b['other_in_front']:>16}{b['unmapped_in_front']:>19}{npk:>9}{len(fails):>10}")
        for r, e in zip(R, E[dom]): rows.append(dict(domain=dom, pos=r["pos"], chain=e["chain"], resnum=e["resi"], icode=e["icode"], resname=e["resn"], strip_to_3d_ok=r["a_ok"], strip_to_3d_got=r["a_got"], click_3d_outcome=r.get("b"), click_3d_picked=r.get("picked", ""), panel_names_picked_residue=r.get("named", ""), click_3d_ok=r["b_ok"]))
        for r in fails[:8]: say(f"    FAIL position {r['pos']}: strip->3D {'ok' if r['a_ok'] else 'FAILED (' + r['a_got'] + ')'}; 3D click {r.get('b')} picked {r.get('picked', '-')} ok={r['b_ok']}")
    tot = sum(len(R) for R in res.values())
    say(f"total positions {tot}; strip->3D ok {sum(r['a_ok'] for R in res.values() for r in R)}; 3D->strip intended {sum(r.get('b') == 'intended' and r['b_ok'] for R in res.values() for r in R)}, "
        f"another assayed residue in front and the selection equals its map entry {sum(r.get('b') == 'other_in_front' and r['b_ok'] for R in res.values() for r in R)}, a non-assayed PDB residue in front (selection unchanged, note names it) {sum(r.get('b') == 'unmapped_in_front' and r['b_ok'] for R in res.values() for r in R)}, no pick {sum(r.get('b') in ('no_pick', 'no_atom') for R in res.values() for r in R)}; failures {nfail}")
    return pd.DataFrame(rows), nfail

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0]); ap.add_argument("--self-test", action="store_true"); ap.add_argument("--chrome", default=CHROME); ap.add_argument("--site", default="viewer"); a = ap.parse_args(); globals()["SITE"] = a.site.strip("/")
    lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s, flush=True); lines.append(s)
    if a.self_test:
        E, info, bad = expectations(["RCRO_LAMBD"], damage=True); [say(l) for l in info]; assert not bad, bad
        res = run_chrome(E, a.chrome); df, nfail = summarise(E, res, say)
        want = {E["RCRO_LAMBD"][55]["pos"], E["RCRO_LAMBD"][56]["pos"], next(x["pos"] for k, x in enumerate(E["RCRO_LAMBD"]) if k > 56 and x["icode"] == "")}
        got = set(df[~df.strip_to_3d_ok].pos)
        say(f"self-test: positions reported as strip->3D failures {sorted(got)}; deliberately damaged {sorted(want)} -> {'PASS' if want <= got and len(got - want) == 0 else 'FAIL'}")
        raise SystemExit(0 if want <= got and not (got - want) else 1)
    E, info, bad = expectations(DOMAINS); say("file-to-file checks (before the browser): JSON = saved position map = trimmed structure file"); [say("  " + l) for l in info]
    if bad: [say("  MISMATCH " + b) for b in bad]; raise SystemExit("file checks failed; the browser test was not run")
    res, allsph, retries = {}, {}, 0                  # one browser process per domain: a single process for all six domains sometimes ran out of its virtual-time budget (page marked "running"); the checks are unchanged
    for dom in E:
        for attempt in (1, 2):
            try: res.update(run_chrome({dom: E[dom]}, a.chrome, sphere_doms=[dom] if dom in ("SPTN1_CHICK", "SCIN_STAAR") else ())); allsph.update(SPHERES); break
            except SystemExit as e:
                if attempt == 2 or "did not finish" not in str(e): raise
                retries += 1; say(f"  {dom}: the browser did not finish; run once more (retry {retries})")
    SPHERES.clear(); SPHERES.update(allsph); say(f"browser runs: {len(E)} (one per domain), retries: {retries}"); say(""); df, nfail = summarise(E, res, say)
    nm = [r for R in res.values() for r in R if r.get("b") in ("intended", "other_in_front")]
    say(f"panel and 3D note name the picked residue (chain, PDB number, wild type; three-letter name and number in the 3D note): {sum(bool(r.get('named')) for r in nm)} of {len(nm)} clicks that landed on an assayed residue, of which {sum(bool(r.get('named')) for r in nm if r['b'] == 'other_in_front')} of {sum(r['b'] == 'other_in_front' for r in nm)} where another residue was in front of the intended one")
    say("click targets (C-alpha spheres drawn at opacity 0.02): pixel comparison of the 3D canvas, same view, as drawn vs the spheres made transparent; positive control = opaque spheres vs transparent")
    for dom, st in SPHERES.items():
        for state, m in st.items():
            x, c = m["as_drawn_vs_transparent"], m["positive_control_opaque_vs_transparent"]; say(f"  {dom}, {state}: {x['pixels']} pixels, {x['differing']} differ, largest channel difference {x['max']} of 255; positive control: {c['differing']} pixels differ, largest {c['max']}")
    worst = max(m["as_drawn_vs_transparent"]["max"] for st in SPHERES.values() for m in st.values()); ctrl = min(m["positive_control_opaque_vs_transparent"]["max"] for st in SPHERES.values() for m in st.values())
    ok_sph = worst <= 5 and ctrl > 50; say(f"  criterion fixed before the run: largest difference <= 5 of 255 (the spheres are drawn at 2% opacity) and the positive control above 50 -> {'PASS' if ok_sph else 'FAIL'} (largest {worst}, control {ctrl})"); nfail += 0 if ok_sph else 1
    df.to_csv(RESULTS / "test_viewer_linking.csv", index=False); (RESULTS / "logs" / "test_viewer_linking.txt").write_text("\n".join(lines) + "\n")
    say("RESULT: " + ("ALL CHECKS PASSED" if nfail == 0 else f"{nfail} FAILURE(S)")); raise SystemExit(0 if nfail == 0 else 1)

if __name__ == "__main__":
    main()

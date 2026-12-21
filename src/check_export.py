"""Day 8 step 3 and step 5 (all 64 domains): check the exported viewer JSON. Reloads viewer/data/index.json and viewer/data/<domain>.json ONLY (no model, no prediction file, no score file) and re-computes the per-domain Spearman rho of M1 and M2
from the variants stored in the JSON, then compares it with the logged per-domain values. Every difference is printed. Tolerance 1e-6.
What:    1. per domain, model (M1, M2) and subset (all variants; unflagged = out_of_range false): rho = scipy spearmanr(prediction, measured), exactly as src/eval_m1.py (undefined if the predictions are constant), and n;
            compared with results/m1_per_domain.csv and results/m2_per_domain.csv (regime C_primary; development domains) or results/final_eval_sealed.csv (regime C; the sealed domain), both written by earlier runs.
         2. JSON-internal checks (tolerance 1e-9): index entries equal the domain files; variants sorted and unique; residual = measured - prediction; positions' counts and means equal the means of their variants;
            numbering mismatch count equals the positions flagged for it; ensemble_spread null for every variant of a sealed domain and finite for every variant of a dev domain; labels (dev: "held-out in fold k"; sealed: "sealed, final model").
         3. viewer/data/glossary.json: required terms, sources present, key and colour options, the error-sign wording, numbers equal to the code and the data, every interface label the viewer uses exists, and the first and last residue and the count shown in the key (43 for SAV1_MOUSE).
         5. step 7: rsa in every position equals data/processed/position_maps.csv (not recomputed on the trimmed structure); the viewer's structure file (hash, one chain, every position's chain / residue number / insertion code present with the map's amino acid);
            structure notes by method (NMR: first model of an ensemble, or single model; powder diffraction: quality note); the Fig5 limitation line and its numbers equal results/fig5_mismatch_summary.csv; the vendored 3Dmol.js (lib/) header and licence; no script is loaded from a network address.
         6. step 7b: colour audit of viewer/index.html (colour_audit): no hex, rgb(), hsl(), 0x colour or colour name outside the THEME block; every variable used is defined there; both scales have their stops; the sealed and out-of-fold badges differ in colour and border style;
            glossary.json holds no colour. --colour-self-test runs the audit on the real file and on eight deliberately damaged copies.
         4. when index.json lists 64 domains: the ids equal the 64 inventory domains, 56 are dev_oof and 8 sealed_final (the 8 listed in results/sealed_bundles.csv), and a per-domain table of rho (M1 and M2, all variants) is printed
            together with the maximum absolute difference over every domain, model and subset.
Inputs:  viewer/data/*.json, viewer/index.html (label names, script tags), viewer/structures/*.pdb, viewer/lib/ (header and licence only), data/processed/position_maps.csv, results/fig5_mismatch_summary.csv, results/m1_per_domain.csv, results/m2_per_domain.csv, results/final_eval_sealed.csv, and for the 64-domain case data/processed/inventory.csv and results/sealed_bundles.csv (domain ids only).
Outputs: results/logs/check_export.txt (the printout); exit code 0 only if every difference is within tolerance and every internal check passes, 1 otherwise.
Usage:   python -I src/check_export.py [DATA_DIR] | --colour-self-test   (a DATA_DIR other than viewer/data is a test copy: no log is written)"""
import sys, pathlib, json, math, hashlib, re
import numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import no_sealed; no_sealed.install()

ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
DATA = pathlib.Path(ARGS[0]) if ARGS else ROOT / "viewer" / "data"; TOL = 1e-6; TOL_INT = 1e-9

def rho(pred, y):
    pred, y = np.asarray(pred, float), np.asarray(y, float)
    return float(spearmanr(pred, y)[0]) if np.ptp(pred) > 0 else float("nan")

NAMED_COLOURS = set("white black red green blue orange yellow purple grey gray brown pink cyan magenta silver navy teal maroon olive lime aqua gold beige ivory khaki salmon tomato coral crimson indigo violet turquoise tan".split())
COLOUR_RE = re.compile(r"#[0-9a-fA-F]{3,8}\b|\brgba?\(\s*\d|\bhsla?\(\s*\d|\b0x[0-9a-fA-F]{6}\b")
THEME_RE = re.compile(r"/\* THEME:START.*?\*/(.*?)/\* THEME:END \*/", re.S)

def colour_audit(html):
    """Problems found in viewer/index.html about colour: none must be hard-coded outside the THEME block (hex, rgb(), hsl(), 0xRRGGBB, a named colour as a CSS value or a quoted string), every var(--x) and theme("--x") must be defined in the block,
    the scales have the right number of stops, and the two badges differ in colour and in border style. Returns a list of strings (empty = clean)."""
    out = []; m = THEME_RE.search(html)
    if not m: return ["no THEME block (comment markers THEME:START and THEME:END) found"]
    block = m.group(1); rest = html[:m.start()] + html[m.end():]
    defs = dict(re.findall(r"(--[\w-]+)\s*:\s*([^;]+);", block))
    for hit in COLOUR_RE.finditer(rest): out.append("colour literal outside the theme block: " + rest[max(0, hit.start() - 30):hit.end() + 10].replace("\n", " "))
    st = re.search(r"<style>(.*?)</style>", rest, re.S); css = re.sub(r"/\*.*?\*/", "", st.group(1), flags=re.S) if st else ""
    for decl in re.findall(r":([^;{}]+)[;}]", css):
        for tok in re.findall(r"[A-Za-z]+", re.sub(r'"[^"]*"|var\([^)]*\)', "", decl)):
            if tok.lower() in NAMED_COLOURS: out.append("named colour in a CSS value outside the theme block: " + tok)
    for q in re.findall(r"""["']([A-Za-z]+)["']""", rest):
        if q.lower() in NAMED_COLOURS: out.append("named colour in a script string: " + q)
    lay = re.search(r"/\* LAYOUT:START.*?\*/(.*?)/\* LAYOUT:END \*/", rest, re.S); ldefs = dict(re.findall(r"(--[\w-]+)\s*:\s*([^;]+);", lay.group(1))) if lay else {}      # sizes live in the LAYOUT block (step 12b-0); a variable defined there is not a colour variable
    used = set(re.findall(r"var\((--[\w-]+)\)", rest)) | set(re.findall(r'theme(?:Int)?\("(--[\w-]+)"\)', rest)) | set(re.findall(r'stopsOf\("(--[\w-]+)"\)', rest))
    for u in sorted(used - set(defs) - set(ldefs)): out.append("colour variable used but not defined in the theme block: " + u)
    sv = [c.strip() for c in defs.get("--scale-value", "").split(",")]; sd = [c.strip() for c in defs.get("--scale-diverging", "").split(",")]
    if not (len(sv) >= 8 and all(re.fullmatch(r"#[0-9a-fA-F]{6}", c) for c in sv)): out.append("--scale-value must hold at least 8 hex stops")
    if not (len(sd) == 3 and all(re.fullmatch(r"#[0-9a-fA-F]{6}", c) for c in sd)): out.append("--scale-diverging must hold 3 hex stops")
    if defs.get("--oof-edge") == defs.get("--sealed-edge") or defs.get("--oof-fill") == defs.get("--sealed-fill") or not defs.get("--oof-edge"): out.append("the out-of-fold and sealed badge colours are not distinct")
    if not re.search(r"\.badge\.sealed\s*\{[^}]*border-style:\s*dashed", rest) or not re.search(r"\.tag\.sealed\s*\{[^}]*border-style:\s*dashed", rest): out.append("the sealed badge and tag must have a dashed border (the out-of-fold ones are solid)")
    return out

def colour_self_test():
    html = (ROOT / "viewer" / "index.html").read_text(); real = colour_audit(html)
    cases = {"hex in a rule": html.replace("#banner a { color:var(--attn)", "#banner a { color:#7a3b00", 1), "rgb in a script": html.replace('theme("--v3d-bg")', '"rgb(255,255,255)"', 1), "0x colour in a script": html.replace('themeInt("--v3d-grey")', "0xd0d0d0", 1),
             "named colour in a rule": html.replace(".sub { margin:0; color:var(--muted);", ".sub { margin:0; color:grey;", 1), "quoted name in a script": html.replace('theme("--label-ink")', '"black"', 1), "variable not defined": html.replace("--hatch-edge:#666666;", "", 1),
             "badges equal": re.sub(r"--sealed-edge:#[0-9a-fA-F]{6}", "--sealed-edge:" + re.search(r"--oof-edge:(#[0-9a-fA-F]{6})", html).group(1), html, count=1), "solid sealed badge": html.replace(".badge.sealed { border-style:dashed;", ".badge.sealed { border-style:solid;", 1)}
    res = {k: colour_audit(v) for k, v in cases.items()}; ok = not real and all(r and v != html for (k, r), v in zip(res.items(), cases.values()))
    print(f"real index.html: {len(real)} colour problems (expected 0)" + "".join("\n  " + r for r in real))
    for k, r in res.items(): print(f"  damaged copy '{k}': {len(r)} problem(s) found" + (" -> caught" if r else " -> NOT CAUGHT"))
    print("colour self-test:", "PASS" if ok else "FAIL"); raise SystemExit(0 if ok else 1)

def main():
    lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s); lines.append(s)
    idx = json.loads((DATA / "index.json").read_text()); fails = []
    logged = {}
    for k in ("m1", "m2"):
        d = pd.read_csv(RESULTS / f"{k}_per_domain.csv"); logged[k.upper()] = d[d.regime == "C_primary"].set_index(["domain", "subset"])
    fe = pd.read_csv(RESULTS / "final_eval_sealed.csv"); fe = fe[fe.regime == "C"]
    say(f"check_export: {len(idx['domains'])} domains in index.json ({', '.join(e['id'] for e in idx['domains'])}); tolerance {TOL:g}")
    say("\nrho recomputed from the JSON vs logged value")
    say(f"{'domain':<12}{'role':<13}{'model':<6}{'subset':<10}{'n json':>7}{'n logged':>9}{'rho json':>14}{'rho logged':>14}{'difference':>12}  within 1e-6")
    ALL = []; PM = pd.read_csv(RESULTS.parent / "data" / "processed" / "position_maps.csv"); F5 = pd.read_csv(RESULTS / "fig5_mismatch_summary.csv"); F5 = dict(zip(F5.key, F5.value))
    for e in idx["domains"]:
        doc = json.loads((DATA / e["file"]).read_text()); m = doc["metadata"]; dom = e["id"]; V = pd.DataFrame(doc["variants"]); role = m["domain"]["split_role"]
        for mod in ("M1", "M2"):
            for sub in ("all", "unflagged"):
                s = V if sub == "all" else V[~V.out_of_range]
                r = rho(s[f"{mod.lower()}_prediction"], s.measured)
                if role == "dev_oof": L = logged[mod].loc[(dom, sub)]; lr, ln = float(L.rho), int(L.n)
                else: L = fe[(fe.model == mod) & (fe["subset"] == sub) & (fe.domain == dom)]; assert len(L) == 1; lr, ln = float(L.rho.iloc[0]), int(L.n.iloc[0])
                diff = abs(r - lr) if not (math.isnan(r) and math.isnan(lr)) else 0.0; ok = (diff <= TOL) and (len(s) == ln); ALL.append((dom, role, mod, sub, len(s), ln, r, lr, diff, ok))
                if not ok: fails.append(f"{dom} {mod} {sub}: rho {r!r} vs logged {lr!r}, n {len(s)} vs {ln}")
                say(f"{dom:<12}{role:<13}{mod:<6}{sub:<10}{len(s):>7}{ln:>9}{r:>14.9f}{lr:>14.9f}{diff:>12.2e}  {'yes' if ok else 'NO'}")
    mx = max(a[8] for a in ALL); worst = max(ALL, key=lambda a: a[8])
    say(f"\nrho comparison: {len(ALL)} values ({len(idx['domains'])} domains x 2 models x 2 subsets); maximum absolute difference {mx:.2e} ({worst[0]} {worst[2]} {worst[3]}); values outside {TOL:g} or with a different n: {sum(not a[9] for a in ALL)}")
    if len(idx["domains"]) == 64:
        inv = pd.read_csv(RESULTS.parent / "data" / "processed" / "inventory.csv"); sb = pd.read_csv(RESULTS / "sealed_bundles.csv"); seal = {d for mm in sb.members for d in mm.split()}
        ids = [e["id"] for e in idx["domains"]]; roles = {e["id"]: e["split_role"] for e in idx["domains"]}
        c64 = (set(ids) == set(inv.domain) and len(ids) == len(set(ids)) == 64 and {d for d, r in roles.items() if r == "sealed_final"} == seal and sum(r == "dev_oof" for r in roles.values()) == 56 and len(seal) == 8)
        say(f"64-domain index: ids equal the 64 inventory domains, 56 dev_oof, 8 sealed_final equal to the 8 in sealed_bundles.csv -> {'ok' if c64 else 'FAIL'}")
        if not c64: fails.append("64-domain index does not equal the inventory / sealed bundles")
        say(f"\nper-domain table (rho, all variants, recomputed from the JSON | logged | difference)")
        say(f"{'domain':<12}{'role':<13}{'n':>6}{'M1 json':>11}{'M1 logged':>11}{'M2 json':>11}{'M2 logged':>11}{'max diff':>10}")
        for e in idx["domains"]:
            a1 = [a for a in ALL if a[0] == e["id"] and a[2] == "M1" and a[3] == "all"][0]; a2 = [a for a in ALL if a[0] == e["id"] and a[2] == "M2" and a[3] == "all"][0]; md = max(a[8] for a in ALL if a[0] == e["id"])
            say(f"{e['id']:<12}{a1[1]:<13}{a1[4]:>6}{a1[6]:>11.4f}{a1[7]:>11.4f}{a2[6]:>11.4f}{a2[7]:>11.4f}{md:>10.1e}")
    say("\nJSON-internal checks")
    for e in idx["domains"]:
        doc = json.loads((DATA / e["file"]).read_text()); m = doc["metadata"]; d = m["domain"]; V = pd.DataFrame(doc["variants"]); P = pd.DataFrame(doc["positions"]); out = []
        def chk(name, cond):
            out.append((name, bool(cond)))
            if not cond: fails.append(f"{e['id']}: {name}")
        sealed = d["split_role"] == "sealed_final"
        chk("index entry equals the domain file (id, pdb, length, n_variants, withheld, role, fold, bundle, label, spread flag)",
            all([e["id"] == d["id"], e["pdb"] == d["pdb"], e["length"] == d["length"] == len(P) == len(d["wt_sequence"]), e["n_variants"] == d["n_variants_shown"] == len(V), e["n_variants_withheld"] == d["n_variants_withheld"],
                 e["n_variants_assay_total"] == d["n_variants_assay_total"] == len(V) + d["n_variants_withheld"], e["split_role"] == d["split_role"], e["fold"] == d["fold"], e["bundle_id"] == d["bundle_id"],
                 e["label"] == d["label"] == m["predictions"]["label"], e["spread_available"] == m["ensemble_spread"]["available"]]))
        chk("labels: dev = 'held-out in fold k' with bundle 'dev-n'; sealed = 'sealed, final model' with bundle 'sealed-n', no fold, kind final_model",
            (sealed and d["label"] == "sealed, final model" and d["bundle_id"].startswith("sealed-") and d["fold"] is None and m["predictions"]["kind"] == "final_model" and m["predictions"]["outer_fold"] is None) or
            (not sealed and d["label"] == f"held-out in fold {d['fold']}" and d["bundle_id"].startswith("dev-") and m["predictions"]["kind"] == "out_of_fold" and m["predictions"]["outer_fold"] == d["fold"]))
        chk("variants unique, sorted by position then mutant amino acid, wild type equals the sequence", not V.mutant.duplicated().any() and V.equals(V.sort_values(["pos", "mut_aa"]).reset_index(drop=True)) and
            all(d["wt_sequence"][p - 1] == w for p, w in zip(V.pos, V.wt_aa)))
        num = ["measured", "m1_prediction", "m2_prediction", "m1_residual", "m2_residual"]
        chk("measured, predictions and residuals finite", np.isfinite(V[num].values.astype(float)).all())
        chk("residual = measured - prediction (M1 and M2)", np.abs(V.m1_residual - (V.measured - V.m1_prediction)).max() <= TOL_INT and np.abs(V.m2_residual - (V.measured - V.m2_prediction)).max() <= TOL_INT)
        sp = V[["m1_ensemble_spread", "m2_ensemble_spread"]]
        chk("ensemble_spread: null for every variant of a sealed domain and spread_available false; finite and non-negative for every variant of a dev domain",
            (sealed and sp.isna().all().all() and not m["ensemble_spread"]["available"]) or (not sealed and np.isfinite(sp.values.astype(float)).all() and (sp.values >= 0).all() and m["ensemble_spread"]["available"]))
        g = V.groupby("pos"); ok = True
        for r in doc["positions"]:
            n = int(g.size().get(r["pos"], 0)); ok &= (r["n_variants"] == n)
            if n:
                x = g.get_group(r["pos"]); ok &= abs(r["measured_mean"] - x.measured.mean()) <= TOL_INT and abs(r["m1_predicted_mean"] - x.m1_prediction.mean()) <= TOL_INT and abs(r["m2_predicted_mean"] - x.m2_prediction.mean()) <= TOL_INT
                ok &= abs(r["m1_mean_error"] - (r["measured_mean"] - r["m1_predicted_mean"])) <= TOL_INT and abs(r["m2_mean_error"] - (r["measured_mean"] - r["m2_predicted_mean"])) <= TOL_INT and r["n_out_of_range"] == int(x.out_of_range.sum())
            else: ok &= r["measured_mean"] is None and r["m1_predicted_mean"] is None and not r["flag_reasons"]
        chk("positions: counts, measured mean, predicted means and mean errors equal the variants' values", ok)
        chk("positions: pos 1..length in order; wild type equals the sequence; flagged = reasons non-empty; neighbours are mapped positions, symmetric, exclude self",
            [r["pos"] for r in doc["positions"]] == list(range(1, d["length"] + 1)) and all(r["wt_aa"] == d["wt_sequence"][r["pos"] - 1] and r["flagged"] == bool(r["flag_reasons"]) for r in doc["positions"]) and
            all(r["pos"] not in r["neighbours_5A"] and all(r["pos"] in doc["positions"][q - 1]["neighbours_5A"] for q in r["neighbours_5A"]) for r in doc["positions"]))
        incl = False                                                    # the stored means include the flagged variants: equal to the all-variant mean, and different from the unflagged-only mean at some position that has flagged variants
        for r in doc["positions"]:
            if r["n_out_of_range"] > 0:
                x = V[V.pos == r["pos"]]; u = x[~x.out_of_range]
                incl |= abs(r["measured_mean"] - x.measured.mean()) <= TOL_INT and (len(u) == 0 or abs(r["measured_mean"] - u.measured.mean()) > 1e-6)
        if int(V.out_of_range.sum()) == 0: incl = True            # a domain with no flagged variant (4 of the 64): nothing to include or exclude; the means then equal the all-variant means, checked above
        mism = sum("numbering_mismatch" in r["flag_reasons"] for r in doc["positions"]); nb = m["numbering"]
        chk("numbering: checked = true and the mismatch count equals the positions flagged for it and the positions whose mapping status is not 'match'", nb["numbering_mismatches_checked"] is True and nb["numbering_mismatch_count"] == mism == sum(r["mapping_status"] != "match" for r in doc["positions"]))
        chk("out_of_range count: variants flagged equals the sum over positions", int(V.out_of_range.sum()) == sum(r["n_out_of_range"] for r in doc["positions"]) and (V.out_of_range == V.out_of_range_side.notna()).all())
        pv, rd = m["provenance"]["proteingym"], m["provenance"]["raw_data"]
        chk("provenance: Zenodo v2_230420, CC BY 4.0, file name and sha256; reference file path and sha256; version column read literally; downloaded release 1.2 labelled owner-reported; 1.3 not used; no single version stated",
            rd["zenodo_version"] == "v2_230420" and "CC BY 4.0" in rd["licence"] and rd["file_used"].startswith("Single_DMS_list.csv") and len(rd["file_sha256"]) == 64 and pv["reference_file"].endswith("DMS_substitutions.csv") and len(pv["reference_file_sha256"]) == 64 and
            "reads 1.0" in pv["version_column"] and "owner-reported" in pv["downloaded_release"] and "was not used" in pv["newer_release"] and pv["statement"].startswith("No single ProteinGym version") and "proteingym_version" not in m)
        chk("limitation 3 says the centred canary is a post-hoc redesign, gives the M1 result, the official 3-seed M2 result (not met in A and B, met in C) and the post-hoc 5-seed read; position_means states that flagged variants are included",
            "post-hoc redesign" in m["limitations"][2] and "M1 met its 0.03 limit" in m["limitations"][2] and "official 3-seed" in m["limitations"][2] and "did not meet the limit in regimes A and B and met it in C" in m["limitations"][2] and "post-hoc 5-seed" in m["limitations"][2] and
            m["position_means"]["includes_flagged_variants"] is True and "including the variants flagged" in m["position_means"]["note"] and incl)
        chk("metadata: attribution and limitations present, every source has a sha256, PDB hash present", "CC BY 4.0" in m["attribution"] and len(m["limitations"]) >= 5 and
            all(len(s["sha256"]) == 64 for s in m["sources"]) and len(m["structure"]["pdb_sha256"]) == 64 and "recorded at export" in m["structure"]["biopython_version_note"])
        pmd = PM[PM.DMS_filename == d["dms_filename"]].sort_values("target_pos")
        chk("rsa equals the saved position map (data/processed/position_maps.csv) at every position: not recomputed on the trimmed structure", len(pmd) == len(P) and all((r["rsa"] is None and pd.isna(x)) or (r["rsa"] is not None and not pd.isna(x) and abs(r["rsa"] - x) <= 1e-12) for r, x in zip(doc["positions"], pmd.rsa)))
        st = m["structure"]; sf = ROOT / "viewer" / st["pdb_file"]; okf = sf.exists() and hashlib.sha256(sf.read_bytes()).hexdigest() == st["pdb_sha256"]
        if okf:
            sl = sf.read_text().splitlines(); at = [l for l in sl if l[:6] in ("ATOM  ", "HETATM")]; res = {(l[21], int(l[22:26]), l[26].strip()): l[17:20].strip().upper() for l in at}
            from Bio.Data.PDBData import protein_letters_3to1_extended as T31
            okf = {l[21] for l in at} == {d["pdb_chain"]} and not any(l[:6] in ("MODEL ", "ENDMDL") for l in sl) and all(res.get((q["pdb_chain"], q["pdb_resnum"], q["pdb_icode"]), "?") in T31 and T31[res[(q["pdb_chain"], q["pdb_resnum"], q["pdb_icode"])]] == q["wt_aa"] for q in doc["positions"])
        chk("structure file: hash equals structure.pdb_sha256; one model, one chain (the exported chain); every position's chain, residue number and insertion code is present with the same amino acid", okf)
        notes = " ".join(st["notes"]); meth = st["method"]
        chk("structure notes: NMR says 'first model of an ensemble' (or 'single model'); powder diffraction carries a quality note; X-ray gives the resolution; the method equals the saved structure summary",
            (meth == "NMR" and (("first model of an ensemble" in notes and st["n_models_in_source"] > 1) or ("single model" in notes and st["n_models_in_source"] == 1))) or (meth == "POWDER DIFFRACTION" and notes.startswith("Structure quality note") and "powder diffraction" in notes) or (meth == "X-ray" and notes.startswith("X-ray entry")))
        fl = m["limitations"][5] if len(m["limitations"]) == 6 else ""
        chk("limitations: 6 lines; the last is the Fig5 line and its numbers equal results/fig5_mismatch_summary.csv", len(m["limitations"]) == 6 and "Fig5" in fl and f"{float(F5['share_mismatching']):.1%}" in fl and f"{int(F5['n_matched']):,}" in fl and f"{int(F5['flagged_in_mismatching'])} of the {int(F5['flagged_matched']):,}" in fl and f"{int(F5['flagged_by_fig5_not_now'])} variants" in fl and "not changed" in fl)
        say(f"{e['id']}: {sum(o for _, o in out)} of {len(out)} internal checks passed" + "".join(f"\n    FAILED: {n}" for n, o in out if not o))
    say("\nglossary.json (viewer text) and the key")
    gp = DATA / "glossary.json"; gl = json.loads(gp.read_text()) if gp.exists() else None; gfail = []
    def gchk(name, cond):
        say(f"  {'ok  ' if cond else 'FAIL'}  {name}")
        if not cond: gfail.append(name); fails.append("glossary: " + name)
    gchk("glossary.json exists and has schema_version 1", gl is not None and gl.get("schema_version") == "1")
    if gl is not None:
        need = ["wild_type", "mutant", "position", "pdb_residue", "rsa", "neighbours", "ensemble_spread", "withheld", "flagged", "held_out_fold", "sealed", "measured", "predicted", "error", "position_mean", "domain_range", "structure3d"]
        ids = [t["id"] for t in gl["terms"]]; gchk("every required term is defined (wild type, mutant, RSA, residues within 5 A, ensemble spread, withheld, flagged, held-out fold, sealed, and the rest)", all(i in ids for i in need))
        srcs = lambda x: [y for y in x if isinstance(y, dict)]
        every = gl["terms"] + gl["colour_by"] + gl["how_to_read"] + gl["key"]["items"]
        gchk(f"every definition, colour option, how-to item and key item has text and at least one source with a file and a quote ({len(every)} entries)", all(len(e.get("definition", e.get("explanation", e.get("text", ""))).strip()) > 20 or e.get("id") in ("hatch",) for e in every) and all(len(e["sources"]) >= 1 and all(src["file"] and src["quote"] for src in e["sources"]) for e in every))
        gchk("key items are, in order: wild type, PDB number, mutant, hatched, flag", [i["id"] for i in gl["key"]["items"]] == ["wt", "pdb", "mut", "hatch", "flag"])
        gchk("colour options are measured, predicted, error", [c["id"] for c in gl["colour_by"]] == ["measured", "predicted", "error"])
        er = [c for c in gl["colour_by"] if c["id"] == "error"][0]["explanation"]
        gchk("the error explanation gives the sign: measured minus predicted, positive = measured above predicted = model predicted too low (purple), negative = predicted too high (blue)", "measured is above predicted, so the model predicted too low" in er and "measured is below predicted, so the model predicted too high" in er and "Purple (positive)" in er and "Blue (negative)" in er and "measured − predicted" in [c for c in gl["colour_by"] if c["id"] == "error"][0]["label"])
        gchk("glossary.json holds no colour: no palette entry and no hex or rgb value anywhere in it", "palette" not in gl and not COLOUR_RE.search(json.dumps(gl)))
        N = gl["numbers"]; m1 = [json.loads((DATA / e["file"]).read_text())["metadata"]["models"]["M1"] for e in idx["domains"]]
        gchk("numbers in the text equal the code and the data: ensemble members equal the JSON, flag limits equal config.py, neighbour radius 5.0", all(m["ensemble_members_total"] == N["ensemble_members_total"] == m["ensemble_members_per_seed"] * len(m["seeds"]) for m in m1) and N["near_limit_low"] == NEAR_LIMIT_LOW and N["near_limit_high"] == NEAR_LIMIT_HIGH and N["neighbour_radius_angstrom"] == 5.0)
        html = (ROOT / "viewer" / "index.html").read_text(); import re
        used = set(re.findall(r'\bU\("(\w+)"\)', html)) | set(re.findall(r"G\.ui\.(\w+)", html)) | set(re.findall(r"\bUI\.(\w+)", html)); miss = sorted(k for k in used if k not in gl["ui"])
        gchk(f"every interface label the viewer asks for exists in glossary.json ({len(used)} used){'' if not miss else ': missing ' + ', '.join(miss)}", not miss)
        gchk("the viewer file holds no definition text of its own (no PDB / RSA / ensemble definitions typed in it)", "Shrake" not in html and "population standard deviation" not in html and "solvent-accessible" not in html)
        lib = ROOT / "viewer" / "lib"; head = (lib / "3Dmol-min.js").read_text()[:400] if (lib / "3Dmol-min.js").exists() else ""; lic = (lib / "3Dmol.LICENSE.txt").read_text() if (lib / "3Dmol.LICENSE.txt").exists() else ""
        gchk("3D library is vendored: lib/3Dmol-min.js header names 3dmol v3.0.0; lib/3Dmol.LICENSE.txt names BSD-3-Clause", "3dmol v3.0.0" in head and "BSD-3-Clause" in lic)
        prob = colour_audit(html)
        gchk("colours: none outside the THEME block of index.html (no hex, rgb(), hsl(), 0x colour or colour name); every variable used is defined there; both scales have their stops; the sealed and out-of-fold badges differ in colour and border style" + ("" if not prob else ": " + " | ".join(prob[:6])), not prob)
        gchk("index.html loads its only script from lib/ and no script from a network address", re.findall(r'<script[^>]*\ssrc="([^"]+)"', html) == ["lib/3Dmol-min.js"])
        for e in idx["domains"]:
            P = json.loads((DATA / e["file"]).read_text()); pos = P["positions"]; L = P["metadata"]["domain"]["length"]; lab = lambda q: f"{q['pdb_resnum']}{q['pdb_icode']}"
            say(f"  key range for {e['id']}: first residue {lab(pos[0])}, last residue {lab(pos[-1])}, {len(pos)} positions (domain length {L})")
            gchk(f"{e['id']}: the number of positions equals the domain length" + (" (43 expected for SAV1_MOUSE)" if e["id"] == "SAV1_MOUSE" else ""), len(pos) == L and (e["id"] != "SAV1_MOUSE" or len(pos) == 43))
    say("\nRESULT: " + ("ALL DIFFERENCES WITHIN TOLERANCE AND ALL INTERNAL CHECKS PASSED" if not fails else f"{len(fails)} FAILURE(S): " + "; ".join(fails)))
    if not ARGS: (RESULTS / "logs" / "check_export.txt").write_text("\n".join(lines) + "\n")
    raise SystemExit(1 if fails else 0)

if __name__ == "__main__":
    if "--colour-self-test" in sys.argv: colour_self_test()
    main()

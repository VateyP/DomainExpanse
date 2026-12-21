"""Day 8 step 2 and step 5: export the viewer JSON for 3 domains, or with --all for all 64 (schema: docs/viewer_schema.md). Reads saved files only: no model is fitted, no prediction is re-run, and the sealed identifier file is never opened (the guard in no_sealed.py blocks it).
What:    for each of AMFR_HUMAN (dev, C-primary fold 3), BBC1_YEAST (dev, fold 4, first domain of that fold in alphabetical order; it sits in the 13-domain bundle) and SAV1_MOUSE (sealed, final model) it writes
         viewer/data/<domain>.json (metadata, positions, variants) and, for all three together, viewer/data/index.json; it copies the domain's PDB file to viewer/structures/ and hashes it.
         Dev predictions come only from the out-of-fold files (regime C_primary). Sealed predictions come only from the sealed prediction files, with ensemble_spread = null (not saved by the sealed run: a plan gap, owner decision 2026-12-14).
         Derived here: position means, mean error, flagged sites, 5 A neighbours (heavy atoms, first model, same chain), PDB sha256, Biopython version at export.
Checks (each raises AssertionError "EXPORT CHECK FAILED [group] ..." and stops): A1 dev predictions only from the out-of-fold files and share no id with the sealed prediction files; A2 sealed domains labelled sealed_final, never out-of-fold,
         never read from the out-of-fold files; A3 variant counts equal the logged counts (shown + withheld = total), no missing, duplicated or non-finite value; A4 position map equals the saved alignment map and every mapped residue is found in the PDB file with the same amino acid.
Inputs:  data/raw/DMS_substitutions.csv, data/raw/structures/<PDB>.pdb, data/processed/{inventory,domain_labels,mapping_summary,position_maps,variant_flags,dev_splits,single_substitutions.csv.gz}, results/{dev_components,sealed_bundles,sealed_per_domain,
         m1_per_domain,m2_per_domain,final_eval_sealed,esm2_model_record,m1_oof_predictions,m2_oof_predictions,sealed_predictions_m1,sealed_predictions_m2}.csv and results/final_eval_runs.log.
Outputs: viewer/data/index.json, viewer/data/<domain>.json, viewer/structures/<PDB>.pdb, results/logs/export_json.txt (the printout).
Usage:   python -I src/export_json.py            (export the 3 domains)
         python -I src/export_json.py --all      (step 5: all 64 domains; the role of each is read from where the domain is listed: dev_splits.csv = dev_oof, sealed_bundles.csv = sealed_final;
                                                                                         no per-domain setting; the same checks A1 to A4 run for every domain and any failure stops the export)
         python -I src/export_json.py --self-test   (every check must fire on a damaged copy; writes to a temporary folder only)"""
import sys, pathlib, json, hashlib, shutil, datetime, argparse, tempfile, re, functools
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import no_sealed; no_sealed.install()
import Bio
from Bio.PDB import PDBParser, NeighborSearch
from Bio.Data.PDBData import protein_letters_3to1_extended as T31
from trim_structures import trim_file, RULE as TRIM_RULE

SPEC = {"AMFR_HUMAN": "dev_oof", "BBC1_YEAST": "dev_oof", "SAV1_MOUSE": "sealed_final"}
VIEWER = ROOT / "viewer"; OUT = VIEWER / "data"; STRUCT = VIEWER / "structures"
SCHEMA = "1"
PGYM_STATEMENT = ("No single ProteinGym version is stated. The version column of the reference file is reported literally; the downloaded release is the owner's report and is not verified from the files; "
                  "a newer release (1.3) exists and was not used. Nothing was upgraded or re-downloaded.")
ATTRIBUTION = "Data: Tsuboyama et al. 2023, Nature 620, 434-444 (doi 10.1038/s41586-023-06328-6), CC BY 4.0, from the Zenodo record https://zenodo.org/records/7992926 (version v2_230420) via ProteinGym. Filtered to single substitutions and reformatted for this viewer. Licence: https://creativecommons.org/licenses/by/4.0/"
LIMITS = ["The sealed set is 17.2% of the variants (11,341 of 65,887). Sealed C is a single seeded draw of 8 domains from 4 bundles, with one Mainly Beta domain (SAV1_MOUSE); it is not a sample of all domain types. Sealed values must not be compared with development values.",
          "M2 uses ESM-2 (facebook/esm2_t12_35M_UR50D), which was pretrained on sequences that may include these domains or close relatives; M2 results carry this overlap limit.",
          "Canary status: the original M1 canary failed. The centred canary is a post-hoc redesign made after that failure; M1 met its 0.03 limit under it in all three regimes. For M2 the official 3-seed centred canary did not meet the limit in regimes A and B and met it in C; a post-hoc 5-seed read is within the limit in all three regimes but does not replace the official result (see the Log).",
          "Predictions describe the folding stability of the assayed construct only, not binding, function or expression. The viewer shows the experimental structure only.",
          "ensemble_spread is the disagreement of 30 ensemble members, not a prediction interval."]
SPREAD_DEF = "Population standard deviation (divisor n) of the predictions of all 30 ensemble members: 10 bootstrap members for each of the 3 model seeds. Not an interval, not a confidence."
SPREAD_NOTE_SEALED = ("Not available: the sealed run saved predictions only (predict_sealed.py was specified to save predictions only; a plan gap, not a bug). "
                      "ensemble_spread is null for every variant of this domain. Nothing was re-run or refitted to fill it.")
POSITION_MEANS_NOTE = ("Position means (measured, predicted and error) are taken over all shown variants at the position, including the variants flagged as near the assay limit; none is excluded. "
                       "For a flagged position the count of flagged variants out of the shown variants is given (n_out_of_range out of n_variants).")
CHECKS = []                                                      # (group, message) of every check that passed

def ensure(group, cond, msg):
    if not bool(cond): raise AssertionError(f"EXPORT CHECK FAILED [{group}] {msg}")
    CHECKS.append(group)

def sha256(p):
    p = pathlib.Path(p); s = p.stat(); return _sha(str(p), s.st_mtime_ns, s.st_size)

@functools.lru_cache(maxsize=None)
def _sha(p, mtime_ns, size):                                      # cached on (path, mtime, size): the same prediction files are hashed for every domain
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

def rel(p):
    p = pathlib.Path(p).resolve()
    return str(p.relative_to(ROOT)) if ROOT in p.parents else str(p)          # paths outside the repo (self-test temporary folder) are shown in full

def load_inputs():
    P = {}
    def rc(role, path, **kw): P[role] = pathlib.Path(path); return pd.read_csv(path, **kw)
    I = {}
    ref = rc("reference (ProteinGym reference file)", RAW / "DMS_substitutions.csv"); I["ref"] = ref[ref.DMS_filename.str.contains(ASSAY_TAG)].copy()
    I["inv"] = rc("inventory", PROCESSED / "inventory.csv"); I["lab"] = rc("domain labels", PROCESSED / "domain_labels.csv")
    I["msum"] = rc("mapping summary", PROCESSED / "mapping_summary.csv"); I["pm"] = rc("position map (alignment)", PROCESSED / "position_maps.csv")
    I["flags"] = rc("variant flags", PROCESSED / "variant_flags.csv"); I["splits"] = rc("dev splits", PROCESSED / "dev_splits.csv", usecols=["domain", "mutant", "fold_C_primary", "group_C_primary"])
    I["singles"] = rc("measured scores", PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant", "DMS_score", "kind"])
    I["comps"] = rc("dev bundles", RESULTS / "dev_components.csv"); I["sbund"] = rc("sealed bundles", RESULTS / "sealed_bundles.csv")
    I["sper"] = rc("sealed counts per domain", RESULTS / "sealed_per_domain.csv")
    for k in ("m1", "m2"):
        d = rc(f"logged per-domain rho {k.upper()}", RESULTS / f"{k}_per_domain.csv"); I[f"{k}pd"] = d[d.regime == "C_primary"].copy()
        o = rc(f"{k.upper()} out-of-fold predictions", RESULTS / f"{k}_oof_predictions.csv", usecols=["regime", "DMS_filename", "domain", "mutant", "position", "outer_fold", "pred", "std"])
        I[f"{k}oof"] = o[o.regime == "C_primary"].copy()
        I[f"{k}sp"] = rc(f"{k.upper()} sealed final-model predictions", RESULTS / f"sealed_predictions_{k}.csv")
    I["fe"] = rc("logged sealed per-domain rho", RESULTS / "final_eval_sealed.csv")
    f5 = rc("Fig5 mismatch summary", RESULTS / "fig5_mismatch_summary.csv"); I["fig5"] = dict(zip(f5.key, f5.value))
    e = rc("ESM-2 model record", RESULTS / "esm2_model_record.csv"); I["esm"] = dict(zip(e.field, e.value))
    P["sealed run log"] = RESULTS / "final_eval_runs.log"; I["runlog"] = P["sealed run log"].read_text()
    I["paths"] = P
    return I

def fig5_limit(I):
    f = I["fig5"]; mm = int(f["flagged_in_mismatching"]); fm = int(f["flagged_matched"])
    return (f"A comparison with the paper's per-variant delta G table (Zenodo Data_tables_for_figs, Fig5 file) found that for {float(f['share_mismatching']):.1%} of the {int(f['n_matched']):,} variants matched to it, the table's value differs from the wild-type delta G plus DMS_score "
            f"(the value used for the near-assay-limit flag) by 1e-9 or more; the median difference is {float(f['median_abs_diff_mismatching']):.2f}, and the cause is not explained. {mm} of the {fm:,} flagged variants that have a table value are among them, and "
            f"{int(f['flagged_by_fig5_not_now'])} variants that are not flagged here would be flagged by the table's value. The flags were not changed; this is reported, not corrected.")

def structure_notes(src, method, resolution, n_models):
    """facts about the structure file, for the 3D panel; only what the saved summary and the PDB header say"""
    notes = []
    if method == "NMR": notes.append(f"NMR entry: first model of an ensemble ({n_models} models in the file; only the first is shown)." if n_models > 1 else "NMR entry: the file holds a single model.")
    elif method == "X-ray": notes.append("X-ray entry" + (f", resolution {resolution:.2f} A." if resolution == resolution and resolution is not None else "."))
    else:
        txt = pathlib.Path(src).read_text().splitlines(); res = [l[10:].strip() for l in txt if l.startswith("REMARK   2 RESOLUTION")]; r3 = sum(l.startswith("REMARK   3") for l in txt)
        notes.append(f"Structure quality note: the experimental method of this entry is {method.lower()} (EXPDTA in the PDB file). The file states \"{res[0] if res else 'no resolution line'}\" and holds {r3} refinement-statistics lines (REMARK 3), so the file gives no resolution or R value to judge the model; "
                     "the project has not checked its quality beyond the residue match. Treat atom positions, burial values and the 5 A neighbours of this domain with caution.")
    return notes

def copy_I(I): return {k: (v.copy() if isinstance(v, pd.DataFrame) else (dict(v) if isinstance(v, dict) else v)) for k, v in I.items()}

def nan_none(x): return None if (x is None or (isinstance(x, float) and np.isnan(x))) else x

def is_residue(r):
    """standard residue (ATOM), or a modified amino acid stored as HETATM whose three-letter code Biopython knows (for example MSE = selenomethionine); water and ligands are not residues. One rule for every domain."""
    return r.id[0] == " " or (r.id[0] != "W" and r.get_resname().strip().upper() in T31)

def neighbours(chain, pos_of):
    res = [r for r in chain if is_residue(r)]
    atoms = [a for r in res for a in r if a.element != "H"]; ns = NeighborSearch(atoms)
    out = {}
    for r in res:
        key = (r.id[1], r.id[2].strip()); near = set()
        for a in r:
            if a.element == "H": continue
            for q in ns.search(a.coord, 5.0, level="R"):
                if q is not r: near.add((q.id[1], q.id[2].strip()))
        out[key] = near
    return out

def provenance(I, ref):
    refp = I["paths"]["reference (ProteinGym reference file)"]; wt = RAW / "zenodo_7992926" / "Single_DMS_list.csv"; allv = sorted(float(v) for v in I["ref"].ProteinGym_version.unique())          # I["ref"] holds the 64 Tsuboyama assays only
    return dict(
        raw_data=dict(source="Tsuboyama et al. 2023, Nature 620, 434-444, doi 10.1038/s41586-023-06328-6", zenodo_record="doi 10.5281/zenodo.7992926", zenodo_version="v2_230420",
                      zenodo_published="21 April 2023 (owner-supplied; the saved record check holds the version and the licence only)", licence="CC BY 4.0 (the record's licence field reads cc-by-4.0; read 2026-12-11)",
                      file_used="Single_DMS_list.csv (wild-type delta G per domain, used only for the near-assay-limit flag; extracted from Processed_K50_dG_datasets.zip of the record)", file_path=rel(wt), file_sha256=sha256(wt),
                      note="The measured values are ProteinGym's DMS_score column (the reference file names its raw column ddG_ML_float). The raw Zenodo table behind it is not in the ProteinGym download, so which Zenodo version ProteinGym used is not verified."),
        structures=dict(source="PDB archive files kept unchanged in data/raw/structures (hashes in each domain file's sources); the viewer copies in viewer/structures are trimmed (rule in structure.trimming)",
                        licence="CC0 1.0 Universal. Source: the wwPDB usage-policy page https://www.wwpdb.org/about/usage-policies, read on 2026-12-14 (the page shows no date), which says: \"Data files contained in the PDB archive are available under the CC0 1.0 Universal (CC0 1.0) Public Domain Dedication\". The PDB files themselves carry no licence text.",
                        attribution_request="The same page: \"Users of PDB data are encouraged to attribute the original authors of the PDB structure data where possible.\" This is an encouragement, not a licence condition; the PDB code of each domain is shown in the viewer."),
        proteingym=dict(reference_file=rel(refp), reference_file_sha256=sha256(refp), version_column=f"ProteinGym_version reads {float(ref.ProteinGym_version)} for this assay (read literally; the 64 Tsuboyama assays all read {sorted(set(float(v) for v in I['ref'].ProteinGym_version))[0]})",
                        version_column_values_among_the_64_assays=allv, downloaded_release="1.2 (owner-reported; not verified from the files: the original download archive was deleted, its recorded member dates are 2024-01-17)",
                        newer_release="1.3 exists (owner-reported) and was not used", statement=PGYM_STATEMENT))

def build_domain(dom, expected, I, outdir, structdir, say, today):
    ref = I["ref"][I["ref"].UniProt_ID == dom]; ensure("A3", len(ref) == 1, f"{dom}: reference rows {len(ref)}"); ref = ref.iloc[0]; fname = ref.DMS_filename
    inv = I["inv"][I["inv"].domain == dom]; lab = I["lab"][I["lab"].domain == dom]; sp = I["sper"][I["sper"].domain == dom]
    ensure("A3", len(inv) == 1 and len(lab) == 1 and len(sp) == 1, f"{dom}: one row expected in inventory, labels and sealed counts"); inv, lab, sp = inv.iloc[0], lab.iloc[0], sp.iloc[0]
    L = int(inv.seq_len); seq = ref.target_seq; ensure("A3", len(seq) == L == int(ref.seq_len), f"{dom}: sequence length {len(seq)} / {L}")
    # ---- role from the saved counts, never from a name
    if sp.sealed_C == sp.variants and sp.dev_variants == 0: role = "sealed_final"
    elif sp.dev_variants > 0 and sp.sealed_C == 0: role = "dev_oof"
    else: role = "unknown"
    ensure("A2", role == expected, f"{dom}: saved counts say role {role}, requested {expected}")
    # ---- measured values
    S = I["singles"][I["singles"].DMS_filename == fname]
    ensure("A3", (S.kind == "single").all() and len(S) == int(inv.n_single) == int(sp.variants), f"{dom}: singles {len(S)} vs inventory {inv.n_single} vs sealed_per_domain {sp.variants}")
    ensure("A3", not S.mutant.duplicated().any() and np.isfinite(S.DMS_score).all(), f"{dom}: duplicated or non-finite measured values")
    sids = set(S.mutant); sealed_ids = set(I["m1sp"][I["m1sp"].domain == dom].mutant); ensure("A1", sealed_ids == set(I["m2sp"][I["m2sp"].domain == dom].mutant), f"{dom}: M1 and M2 sealed id sets differ")
    # ---- predictions
    if role == "dev_oof":
        sp_dev = I["splits"][I["splits"].domain == dom]; fold = int(sp_dev.fold_C_primary.iloc[0]); grp = int(sp_dev.group_C_primary.iloc[0])
        ensure("A1", sp_dev.fold_C_primary.nunique() == 1 and sp_dev.group_C_primary.nunique() == 1, f"{dom}: fold or group not constant in dev_splits")
        P = {}
        for k in ("m1", "m2"):
            o = I[f"{k}oof"][I[f"{k}oof"].domain == dom]
            ensure("A1", (o.regime == "C_primary").all() and o.outer_fold.nunique() == 1 and int(o.outer_fold.iloc[0]) == fold, f"{dom} {k}: out-of-fold rows are not one C_primary fold equal to {fold}")
            ensure("A3", not o.mutant.duplicated().any(), f"{dom} {k}: duplicated variant in the out-of-fold file")
            ensure("A3", np.isfinite(o[["pred", "std"]].values.astype(float)).all(), f"{dom} {k}: missing or non-finite pred or std")
            lg = I[f"{k}pd"]; lg = lg[(lg.domain == dom) & (lg["subset"] == "all")]; ensure("A3", len(lg) == 1 and len(o) == int(lg.n.iloc[0]), f"{dom} {k}: {len(o)} variants vs logged n {lg.n.tolist()}")
            P[k] = o
        ensure("A1", set(P["m1"].mutant) == set(P["m2"].mutant) == set(sp_dev.mutant), f"{dom}: variant sets of M1 out-of-fold, M2 out-of-fold and dev_splits differ")
        shown = set(P["m1"].mutant); ensure("A1", not (shown & sealed_ids), f"{dom}: {len(shown & sealed_ids)} shown variants are also in the sealed prediction files")
        withheld = len(sealed_ids); ensure("A3", withheld == int(sp.sealed_total) and len(shown) + withheld == int(sp.variants) == int(inv.n_single) and len(shown) == int(sp.dev_variants) and shown | sealed_ids == sids,
                                           f"{dom}: shown {len(shown)} + withheld {withheld} != total {inv.n_single} (logged dev {sp.dev_variants}, sealed {sp.sealed_total})")
        comp = I["comps"][I["comps"].members.str.split().apply(lambda m: dom in m)]; ensure("A1", len(comp) == 1 and int(comp.component.iloc[0]) == grp and int(comp.fold.iloc[0]) == fold, f"{dom}: dev bundle/fold in dev_components.csv disagree with dev_splits.csv")
        bundle, label, spread_ok = f"dev-{grp}", f"held-out in fold {fold}", True
        V = P["m1"][["mutant", "position", "pred", "std"]].rename(columns={"pred": "m1_prediction", "std": "m1_ensemble_spread"}).merge(
            P["m2"][["mutant", "pred", "std"]].rename(columns={"pred": "m2_prediction", "std": "m2_ensemble_spread"}), on="mutant", validate="1:1")
        kind, fold_out = "out_of_fold", fold
        run_ids = {"m1_result_tag": "m1", "m2_result_tag": "m2", "m1_file": "results/m1_oof_predictions.csv", "m2_file": "results/m2_oof_predictions.csv", "regime": "C_primary", "outer_fold": fold}
        pred_files = {"m1": I["paths"]["M1 out-of-fold predictions"], "m2": I["paths"]["M2 out-of-fold predictions"]}
    else:
        ensure("A2", not len(I["m1oof"][I["m1oof"].domain == dom]) and not len(I["m2oof"][I["m2oof"].domain == dom]), f"{dom}: a sealed domain has rows in the out-of-fold files")
        ensure("A2", sealed_ids == sids and len(sealed_ids) == int(sp.sealed_C), f"{dom}: sealed prediction ids ({len(sealed_ids)}) differ from the assay's variants ({len(sids)}) or from sealed_C ({sp.sealed_C})")
        for k in ("m1", "m2"):
            o = I[f"{k}sp"][I[f"{k}sp"].domain == dom]; ensure("A3", not o.mutant.duplicated().any() and np.isfinite(o[["prediction_C_primary"]].values.astype(float)).all(), f"{dom} {k}: duplicated or non-finite sealed prediction")
            lg = I["fe"]; lg = lg[(lg.model == k.upper()) & (lg["subset"] == "all") & (lg.regime == "C") & (lg.domain == dom)]; ensure("A3", len(lg) == 1 and len(o) == int(lg.n.iloc[0]), f"{dom} {k}: {len(o)} variants vs logged n {lg.n.tolist()}")
        sb = I["sbund"][I["sbund"].members.str.split().apply(lambda m: dom in m)]; ensure("A2", len(sb) == 1, f"{dom}: sealed bundle rows {len(sb)}")
        bundle, label, spread_ok, fold_out, withheld = f"sealed-{int(sb.bundle.iloc[0])}", "sealed, final model", False, None, 0
        a = I["m1sp"][I["m1sp"].domain == dom][["mutant", "prediction_C_primary"]].rename(columns={"prediction_C_primary": "m1_prediction"})
        b = I["m2sp"][I["m2sp"].domain == dom][["mutant", "prediction_C_primary"]].rename(columns={"prediction_C_primary": "m2_prediction"})
        V = a.merge(b, on="mutant", validate="1:1"); V["position"] = V.mutant.str[1:-1].astype(int); V["m1_ensemble_spread"] = np.nan; V["m2_ensemble_spread"] = np.nan
        kind = "final_model"; ensure("A2", label != f"held-out in fold {fold_out}" and kind != "out_of_fold", "sealed domain labelled out-of-fold")
        st = [l for l in I["runlog"].splitlines() if " START " in l or " DONE " in l]; ensure("A2", len(st) == 2, f"sealed run log has {len(st)} START/DONE lines")
        run_ids = {"sealed_run_log": "results/final_eval_runs.log", "start": st[0].split()[0], "done": st[1].split()[0], "m1_file": "results/sealed_predictions_m1.csv", "m2_file": "results/sealed_predictions_m2.csv",
                   "m1_sha256": sha256(I["paths"]["M1 sealed final-model predictions"]), "m2_sha256": sha256(I["paths"]["M2 sealed final-model predictions"])}
        ensure("A2", run_ids["m1_sha256"] in st[0] and run_ids["m2_sha256"] in st[0], "sealed prediction file hashes differ from the START line of the run log")
        pred_files = {"m1": I["paths"]["M1 sealed final-model predictions"], "m2": I["paths"]["M2 sealed final-model predictions"]}
    ensure("A3", len(V) == len(S) - withheld and not V.mutant.duplicated().any(), f"{dom}: {len(V)} variants after joining the two models")
    # ---- measured + flags
    V = V.merge(S[["mutant", "DMS_score"]].rename(columns={"DMS_score": "measured"}), on="mutant", how="left", validate="1:1")
    F = I["flags"][I["flags"].DMS_filename == fname][["mutant", "near_limit_low", "near_limit_high", "near_limit"]]; V = V.merge(F, on="mutant", how="left", validate="1:1")
    ensure("A3", V.measured.notna().all() and V.near_limit.notna().all(), f"{dom}: variants without a measured value or a flag")
    V["wt_aa"] = V.mutant.str[0]; V["mut_aa"] = V.mutant.str[-1]; V["pos"] = V.mutant.str[1:-1].astype(int)
    ensure("A3", (V.pos == V.position).all() and (V.wt_aa.values == np.array([seq[p - 1] for p in V.pos])).all(), f"{dom}: variant position or wild type disagrees with the assayed sequence")
    num = ["measured", "m1_prediction", "m2_prediction"] + (["m1_ensemble_spread", "m2_ensemble_spread"] if spread_ok else [])
    ensure("A3", np.isfinite(V[num].values.astype(float)).all(), f"{dom}: missing or non-finite value in {num}")
    V["m1_residual"] = V.measured - V.m1_prediction; V["m2_residual"] = V.measured - V.m2_prediction
    V = V.sort_values(["pos", "mut_aa"]).reset_index(drop=True)
    # ---- position map (saved alignment) and the PDB file
    pm = I["pm"][I["pm"].DMS_filename == fname].sort_values("target_pos").reset_index(drop=True)
    ensure("A4", (pm.target_pos.values == np.arange(1, L + 1)).all() and "".join(pm.target_aa) == seq, f"{dom}: position map is not positions 1..{L} of the assayed sequence")
    ensure("A4", pm.chain.nunique() == 1, f"{dom}: more than one chain in the map"); chain_id = pm.chain.iloc[0]; pdb = str(inv.pdb)
    nmis = int((pm.status != "match").sum()); ok = pm.status == "match"
    ensure("A4", pm.pdb_resseq[ok].notna().all() and (pm.pdb_aa[ok] == pm.target_aa[ok]).all(), f"{dom}: matched rows with a missing PDB number or a different amino acid")
    resnum = [None if pd.isna(x) else int(x) for x in pm.pdb_resseq]; icode = pm.pdb_icode.fillna("").astype(str).str.strip().tolist()
    src = RAW / "structures" / f"{pdb}.pdb"; dst = structdir / f"{pdb}.pdb"; structdir.mkdir(parents=True, exist_ok=True); tc = trim_file(src, dst, chain_id)       # trimmed viewer copy (src/trim_structures.py); the original is only read
    ensure("A4", f"sha256 {sha256(src)}" in dst.read_text().splitlines()[1] and tc["kept_atoms"] > 0, f"{dom}: trimmed PDB copy does not name the source file's hash, or holds no atom")
    parsed = PDBParser(QUIET=True).get_structure(pdb, str(dst)); ensure("A4", len(parsed) == 1 and [c.id for c in parsed[0]] == [chain_id], f"{dom}: trimmed PDB copy is not one model with only chain {chain_id}")
    model = parsed[0]; chain = model[chain_id]
    byid = {(r.id[1], r.id[2].strip()): r for r in chain if is_residue(r)}; modified = []
    for i in range(L):
        if resnum[i] is None: continue
        key = (resnum[i], icode[i])
        ensure("A4", key in byid, f"{dom}: position {i + 1} maps to PDB residue {resnum[i]}{icode[i]} which is not in chain {chain_id} of {pdb}")
        aa = T31.get(byid[key].get_resname().strip().upper(), "?"); ensure("A4", aa == pm.target_aa[i], f"{dom}: position {i + 1} is {pm.target_aa[i]} in the assay but {aa} at PDB residue {resnum[i]}{icode[i]}")
        if byid[key].id[0] != " ": modified.append(dict(pos=i + 1, pdb_resnum=resnum[i], pdb_resname=byid[key].get_resname().strip(), note="stored as HETATM (modified amino acid); accepted by the one rule is_residue() in src/export_json.py"))
    pos_of = {(resnum[i], icode[i]): i + 1 for i in range(L) if resnum[i] is not None}; nb = neighbours(chain, pos_of)
    offsets = sorted({resnum[i] - (i + 1) for i in range(L) if resnum[i] is not None})
    # ---- positions
    g = V.groupby("pos"); rows = []
    for i in range(L):
        p = i + 1; d = V[V.pos == p] if p in g.groups else V.iloc[0:0]; n = len(d); nor = int(d.near_limit.sum()) if n else 0
        reasons = (["numbering_mismatch"] if pm.status[i] != "match" else []) + (["out_of_dynamic_range"] if nor else [])
        key = (resnum[i], icode[i]); near = nb.get(key, set()) if resnum[i] is not None else set()
        mm = float(d.measured.mean()) if n else None
        rows.append(dict(pos=p, pdb_chain=chain_id, pdb_resnum=resnum[i], pdb_icode=icode[i], wt_aa=pm.target_aa[i], mapping_status=pm.status[i], rsa=nan_none(float(pm.rsa[i])),
                         n_variants=n, n_out_of_range=nor, measured_mean=mm, m1_predicted_mean=float(d.m1_prediction.mean()) if n else None, m2_predicted_mean=float(d.m2_prediction.mean()) if n else None,
                         m1_mean_error=float(d.m1_residual.mean()) if n else None, m2_mean_error=float(d.m2_residual.mean()) if n else None,
                         neighbours_5A=sorted(pos_of[k] for k in near if k in pos_of), n_neighbours_5A_unmapped=int(sum(k not in pos_of for k in near)), flagged=bool(reasons), flag_reasons=reasons))
    ensure("A3", sum(r["n_variants"] for r in rows) == len(V), f"{dom}: position counts do not add to the variant count")
    variants = []
    for r in V.itertuples():
        side = "low" if r.near_limit_low else ("high" if r.near_limit_high else None)
        variants.append(dict(mutant=r.mutant, pos=int(r.pos), wt_aa=r.wt_aa, mut_aa=r.mut_aa, measured=float(r.measured), m1_prediction=float(r.m1_prediction),
                             m1_ensemble_spread=float(r.m1_ensemble_spread) if spread_ok else None, m2_prediction=float(r.m2_prediction), m2_ensemble_spread=float(r.m2_ensemble_spread) if spread_ok else None,
                             m1_residual=float(r.m1_residual), m2_residual=float(r.m2_residual), out_of_range=bool(r.near_limit), out_of_range_side=side))
    # ---- metadata
    base = ["Fig5 mismatch summary", "reference (ProteinGym reference file)", "inventory", "domain labels", "mapping summary", "position map (alignment)", "variant flags", "measured scores", "sealed counts per domain",
            "logged per-domain rho M1", "logged per-domain rho M2", "ESM-2 model record"]
    extra = (["dev splits", "dev bundles", "M1 out-of-fold predictions", "M2 out-of-fold predictions", "M1 sealed final-model predictions", "M2 sealed final-model predictions"] if role == "dev_oof" else
             ["sealed bundles", "logged sealed per-domain rho", "sealed run log", "M1 sealed final-model predictions", "M2 sealed final-model predictions"])
    srcs = [dict(role=r + (" (identifiers only, to prove no overlap; no value used)" if role == "dev_oof" and "sealed final-model" in r else ""), path=rel(I["paths"][r]), sha256=sha256(I["paths"][r])) for r in base + extra]
    srcs.append(dict(role="PDB file (original, untouched)", path=rel(src), sha256=sha256(src)))
    models = {m: dict(name=f"{m}: HistGradientBoostingRegressor bootstrap ensemble" + (" with 9 ESM-2 features" if m == "M2" else ""), n_features=17 if m == "M1" else 26,
                      description=("17 hand-built features; 8-combination grid tuned on 4 grouped inner folds" if m == "M1" else "the 17 M1 features plus one ESM-2 wild-type marginal and 8 principal components of ESM-2 embeddings"),
                      ensemble_members_per_seed=M1_N_MEMBERS, seeds=M1_SEEDS, ensemble_members_total=M1_N_MEMBERS * len(M1_SEEDS)) for m in ("M1", "M2")}
    models["M2"].update(esm_model=I["esm"]["model"], esm_revision=I["esm"]["revision"], limit="ESM-2 pretraining overlap: the language model may have seen these sequences or close relatives")
    meta = dict(schema_version=SCHEMA, export_date=today, exporter="src/export_json.py",
                domain=dict(id=dom, assay_id=ref.DMS_id, dms_filename=fname, uniprot_accession=nan_none(lab.uniprot_acc), source_organism=ref.source_organism, pdb=pdb, pdb_chain=chain_id, protein_name=ref.molecule_name, length=L,
                            wt_sequence=seq, pfam_in_construct=nan_none(lab.pfam_in_construct), pfam_clan=nan_none(lab.pfam_clan), cath_codes=nan_none(lab.cath_codes), split_role=role, fold=fold_out, bundle_id=bundle, label=label,
                            n_variants_shown=len(V), n_variants_withheld=withheld, n_variants_assay_total=int(inv.n_single), n_positions=L, n_positions_without_shown_variants=int(sum(r["n_variants"] == 0 for r in rows))),
                models=models,
                predictions=dict(kind=kind, regime="C_primary", outer_fold=fold_out, label=label, run_identifiers=run_ids, prediction_files=[dict(path=rel(p), sha256=sha256(p)) for p in pred_files.values()]),
                ensemble_spread=dict(available=spread_ok, definition=SPREAD_DEF, note=None if spread_ok else SPREAD_NOTE_SEALED),
                position_means=dict(includes_flagged_variants=True, note=POSITION_MEANS_NOTE),
                numbering=dict(numbering_mismatches_checked=True, numbering_mismatch_count=nmis, n_distinct_offsets=len(offsets), modified_residues_used=modified,
                               method="Saved alignment map (data/processed/position_maps.csv, built by sequence alignment in src/mapping.py); each mapped residue was looked up in the PDB file and its amino acid compared; no constant offset is applied."),
                structure=dict(pdb_file=f"structures/{pdb}.pdb", pdb_sha256=sha256(dst), pdb_source_sha256=sha256(src), trimming=TRIM_RULE, n_models_in_source=tc["n_models"], chain=chain_id, model_used=1,
                               burial="rsa = Biopython Shrake-Rupley SASA on the chosen chain divided by the Sander maximum-accessibility table (data/processed/position_maps.csv); the DSSP program is not used",
                               method=str(I["msum"].set_index("uniprot").loc[dom, "method"]), resolution_angstrom=nan_none(float(I["msum"].set_index("uniprot").loc[dom, "resolution"])),
                               notes=structure_notes(src, str(I["msum"].set_index("uniprot").loc[dom, "method"]), float(I["msum"].set_index("uniprot").loc[dom, "resolution"]), tc["n_models"]),
                               biopython_version=Bio.__version__, biopython_version_note="recorded at export, not the original burial run"),
                provenance=provenance(I, ref), attribution=ATTRIBUTION, limitations=LIMITS + [fig5_limit(I)], sources=srcs)
    doc = dict(metadata=meta, positions=rows, variants=variants)
    outdir.mkdir(parents=True, exist_ok=True); path = outdir / f"{dom}.json"
    path.write_text(json.dumps(doc, allow_nan=False, separators=(",", ":")))
    entry = dict(id=dom, pdb=pdb, protein_name=ref.molecule_name, length=L, n_variants=len(V), n_variants_withheld=withheld, n_variants_assay_total=int(inv.n_single), split_role=role, fold=fold_out,
                 bundle_id=bundle, label=label, spread_available=spread_ok, file=f"{dom}.json")
    say(f"{dom}: role {role}, label '{label}', bundle {bundle}, {len(V)} variants shown + {withheld} withheld = {int(inv.n_single)}, {L} positions ({sum(r['n_variants'] == 0 for r in rows)} without shown variants), "
        f"{sum(r['flagged'] for r in rows)} flagged sites, numbering mismatches {nmis}, distinct offsets {len(offsets)}, PDB {pdb} sha256 {sha256(dst)[:16]}..., file {rel(path)} ({path.stat().st_size:,} bytes)")
    return entry

def export(I, domains, outdir, structdir, say):
    today = datetime.datetime.now(datetime.timezone.utc).date().isoformat(); entries = []
    for dom, role in domains.items(): entries.append(build_domain(dom, role, I, outdir, structdir, say, today))
    idx = dict(schema_version=SCHEMA, export_date=today, exported_domains=len(entries), domains=entries)
    (outdir / "index.json").write_text(json.dumps(idx, allow_nan=False, indent=1)); return entries

def self_test(I, say):
    tmp = pathlib.Path(tempfile.mkdtemp()); n_ok = 0; bad = 0
    def run(name, mut, dom="AMFR_HUMAN", role="dev_oof", expect_fail=True):
        nonlocal n_ok, bad
        J = copy_I(I); mut(J); CHECKS.clear()
        try: build_domain(dom, role, J, tmp / "d", tmp / "s", lambda *a, **k: None, "2026-01-01"); failed = None
        except AssertionError as e: failed = str(e)
        good = (failed is None) if not expect_fail else (failed is not None and failed.startswith("EXPORT CHECK FAILED"))
        say(f"  {'PASS' if good else 'FAIL'}: {name}" + (f" -> {failed[:150]}" if failed else " -> runs to the end")); n_ok += good; bad += (not good)
    say("self-test (a damaged copy of the saved inputs must stop the export; nothing is written to viewer/)")
    run("undamaged copy exports", lambda J: None, expect_fail=False)
    run("undamaged sealed domain exports", lambda J: None, "SAV1_MOUSE", "sealed_final", expect_fail=False)
    def dup(J): J["m1oof"] = pd.concat([J["m1oof"], J["m1oof"][J["m1oof"].domain == "AMFR_HUMAN"].head(1)])
    run("A3 duplicated out-of-fold row", dup)
    def nan_(J): i = J["m1oof"][J["m1oof"].domain == "AMFR_HUMAN"].index[3]; J["m1oof"].loc[i, "pred"] = np.nan
    run("A3 missing prediction", nan_)
    def inf_(J): i = J["m2oof"][J["m2oof"].domain == "AMFR_HUMAN"].index[3]; J["m2oof"].loc[i, "std"] = np.inf
    run("A3 non-finite spread", inf_)
    def drop(J): i = J["m1oof"][J["m1oof"].domain == "AMFR_HUMAN"].index[0]; J["m1oof"] = J["m1oof"].drop(index=i)
    run("A3 one variant fewer than the logged count", drop)
    def logn(J): J["m1pd"].loc[J["m1pd"].domain == "AMFR_HUMAN", "n"] += 1
    run("A3 logged count changed", logn)
    def inject(J):
        r = J["m1sp"][J["m1sp"].domain == "AMFR_HUMAN"].iloc[0]; i = J["m1oof"][J["m1oof"].domain == "AMFR_HUMAN"].index[0]; J["m1oof"].loc[i, "mutant"] = r.mutant        # same row count, one id swapped for a sealed id
    run("A1 a sealed-set variant id appears in the out-of-fold file", inject)
    def wrongfold(J): J["m1oof"].loc[J["m1oof"].domain == "AMFR_HUMAN", "outer_fold"] = 0
    run("A1 out-of-fold rows from the wrong fold", wrongfold)
    run("A2 a dev domain requested as sealed_final", lambda J: None, "AMFR_HUMAN", "sealed_final")
    run("A2 a sealed domain requested as dev_oof", lambda J: None, "SAV1_MOUSE", "dev_oof")
    def sealed_in_oof(J): o = J["m1oof"].iloc[[0]].copy(); o["domain"] = "SAV1_MOUSE"; J["m1oof"] = pd.concat([J["m1oof"], o])
    run("A2 a sealed domain found in the out-of-fold file", sealed_in_oof, "SAV1_MOUSE", "sealed_final")
    def shift(J): m = J["pm"].DMS_filename.str.startswith("AMFR_HUMAN"); J["pm"].loc[m, "pdb_resseq"] += 1
    run("A4 constant offset (+1) added to the position map", shift)
    def swap(J): m = J["pm"].DMS_filename.str.startswith("SAV1_MOUSE"); J["pm"].loc[m & (J["pm"].target_pos == 5), "pdb_resseq"] = 30
    run("A4 one position mapped to the wrong PDB residue", swap, "SAV1_MOUSE", "sealed_final")
    def aa(J): m = J["pm"].DMS_filename.str.startswith("AMFR_HUMAN") & (J["pm"].target_pos == 3); J["pm"].loc[m, "target_aa"] = "W"
    run("A4 assay amino acid changed in the map", aa)
    say(f"self-test: {n_ok} passed, {bad} failed"); shutil.rmtree(tmp, ignore_errors=True); return bad == 0

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0]); ap.add_argument("--self-test", action="store_true"); ap.add_argument("--all", action="store_true", help="export all 64 domains"); a = ap.parse_args()
    lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s, flush=True); lines.append(s)
    I = load_inputs(); say(f"Day 8 export_json ({'self-test' if a.self_test else 'export'}); loaded {len(I['paths'])} saved files; Biopython {Bio.__version__}")
    if a.self_test:
        ok = self_test(I, say); (RESULTS / "logs" / "export_json_selftest.txt").write_text("\n".join(lines) + "\n"); raise SystemExit(0 if ok else 1)
    sp = I["splits"].drop_duplicates("domain").set_index("domain").fold_C_primary
    if a.all:
        dev = set(I["splits"].domain); seal = {d for m in I["sbund"].members for d in m.split()}; every = set(I["inv"].domain)
        ensure("A1", not (dev & seal) and dev | seal == every and len(every) == 64 and len(dev) == 56 and len(seal) == 8, f"roles from dev_splits ({len(dev)}) and sealed_bundles ({len(seal)}) do not partition the 64 inventory domains")
        todo = {d: ("dev_oof" if d in dev else "sealed_final") for d in sorted(every)}
        say(f"--all: {len(todo)} domains; roles from the lists the splits were written to ({len(dev)} in dev_splits.csv = dev_oof, {len(seal)} in sealed_bundles.csv = sealed_final); no per-domain setting")
        OUT.mkdir(parents=True, exist_ok=True); STRUCT.mkdir(parents=True, exist_ok=True); CHECKS.clear(); entries = export(I, todo, OUT, STRUCT, say)
        say("checks passed (count by group): " + ", ".join(f"{g} {CHECKS.count(g)}" for g in ("A1", "A2", "A3", "A4")))
        say(f"wrote {rel(OUT / 'index.json')} and {len(entries)} domain files; {len({e['pdb'] for e in entries})} PDB files in {rel(STRUCT)}")
        (RESULTS / "logs" / "export_json_all.txt").write_text("\n".join(lines) + "\n"); return
    first4 = sorted(sp[sp == 4].index)[0]
    ensure("A1", first4 == "BBC1_YEAST" and sp["AMFR_HUMAN"] == 3, f"selection rule: first fold-4 domain is {first4}, AMFR_HUMAN fold {sp['AMFR_HUMAN']}")
    say(f"selection rule: AMFR_HUMAN = the owner's named dev domain (fold {sp['AMFR_HUMAN']}); {first4} = first domain of fold 4 in alphabetical order (dev-0, the 13-domain bundle); SAV1_MOUSE = the sealed domain named by the owner")
    OUT.mkdir(parents=True, exist_ok=True); STRUCT.mkdir(parents=True, exist_ok=True)
    CHECKS.clear(); entries = export(I, SPEC, OUT, STRUCT, say)
    say("checks passed (count by group): " + ", ".join(f"{g} {CHECKS.count(g)}" for g in ("A1", "A2", "A3", "A4")))
    say("wrote " + ", ".join(rel(OUT / f) for f in ["index.json"] + [e["file"] for e in entries]))
    (RESULTS / "logs" / "export_json.txt").write_text("\n".join(lines) + "\n")

if __name__ == "__main__":
    main()

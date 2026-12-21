"""Day 5 follow-up, extended on Day 6: provenance of the 17 M1 features and the 9 ESM-2 features of M2 (26 in all); does any read DMS_score (or anything derived from it), and could any identify a domain?

What:    for each feature in config.M1_FEATURES: the source file and column, how it is computed, and whether it reads DMS_score or a value derived from a score,
         directly or through a join. Evidence is checked, not asserted:
           (1) the header of every input file of features.py is read and searched for score-like columns;
           (2) the source of features.py and of mapping.py (which makes position_maps.csv and mapping_summary.csv) is searched for score tokens;
           (3) features.py is checked to read single_substitutions.csv.gz with usecols limited to DMS_filename and mutant;
           (4) features.csv is rebuilt-compared only by header and row order (no score is read).
         Domain identification: per feature, the share of rows whose value occurs in one domain only; and for the position-level combination
         (rsa, contacts10, rel_pos) the share of rows whose tuple occurs in one domain only. A feature or combination that is unique to a domain can in principle
         let a tree model recognise the domain (and, with the wild-type residue, the position); this is reported, not judged.
         EXITS 1 (and writes nothing) if any feature is found to read a score.
Inputs:  src/features.py, src/mapping.py, data/processed/{features.csv, position_maps.csv, mapping_summary.csv}, header of single_substitutions.csv.gz
         Day 6 additions: features_m2.py and embed_wt.py are searched for score tokens; the cache keys are checked; features_m2.csv is checked by header and row order.
Outputs: results/feature_provenance.csv (26 rows, column feature_set = M1 | M2 addition), results/feature_domain_identification.csv, results/logs/feature_provenance.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/feature_provenance.py
"""
import re, sys, gzip, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *

SRC = pathlib.Path(__file__).parent
SCORE_TOKENS = re.compile(r"DMS_score|DMS_score_bin|score|ddG|dG|stability|fitness", re.I)

# feature -> (source file, source column(s), computation, derived_from)
RES = "single_substitutions.csv.gz column `mutant` (letters only)"
PROV = {
    "wt_hyd": (RES, "mutant[0]", "Kyte-Doolittle table (config.KD) of the wild-type residue"),
    "mt_hyd": (RES, "mutant[-1]", "Kyte-Doolittle table (config.KD) of the mutant residue"),
    "d_hyd": (RES, "mutant[0], mutant[-1]", "mt_hyd - wt_hyd"),
    "wt_vol": (RES, "mutant[0]", "Zamyatnin side-chain volume table (features.py VOL), wild type"),
    "mt_vol": (RES, "mutant[-1]", "Zamyatnin side-chain volume table, mutant"),
    "d_vol": (RES, "mutant[0], mutant[-1]", "mt_vol - wt_vol"),
    "wt_chg": (RES, "mutant[0]", "charge table (D,E = -1; K,R = +1), wild type"),
    "mt_chg": (RES, "mutant[-1]", "charge table, mutant"),
    "d_chg": (RES, "mutant[0], mutant[-1]", "mt_chg - wt_chg"),
    "wt_pro": (RES, "mutant[0]", "1 if wild type is P"),
    "mt_pro": (RES, "mutant[-1]", "1 if mutant is P"),
    "wt_gly": (RES, "mutant[0]", "1 if wild type is G"),
    "mt_gly": (RES, "mutant[-1]", "1 if mutant is G"),
    "blosum62": (RES, "mutant[0], mutant[-1]", "BLOSUM62 entry (Biopython substitution_matrices)"),
    "rsa": ("data/processed/position_maps.csv column `rsa` (joined on DMS_filename, position)", "rsa",
            "Shrake-Rupley SASA of the mapped PDB residue / Sander maximum accessibility, made in mapping.py from data/raw/structures/*.pdb; clipped to 0..1"),
    "contacts10": ("data/raw/structures/*.pdb via position_maps.csv (chain, pdb_resseq, pdb_icode) and mapping_summary.csv (pdb, chain)", "atom coordinates",
                   "count of other residues of the mapped chain with C-beta (C-alpha for Gly) within 10 A; first model"),
    "esm_wt_marginal": ("data/processed/esm2_cache/<DMS_filename>.npz key `logp` (from src/embed_wt.py: ESM-2 weights and the wild-type sequence `target_seq`); mutant letters from " + RES, "logp[position, mutant] - logp[position, wild type]",
                        "ESM-2 (facebook/esm2_t12_35M_UR50D) log-probability difference at the mutated position, unmasked wild-type pass; the model never saw a stability score"),
    "esm_pc1": None, "esm_pc2": None, "esm_pc3": None, "esm_pc4": None, "esm_pc5": None, "esm_pc6": None, "esm_pc7": None, "esm_pc8": None,
    "rel_pos": (RES + " (position) and data/processed/mapping_summary.csv column `seq_len`", "mutant[1:-1]; seq_len", "position / construct length"),
}


for _i in range(1, ESM_N_PCS + 1):
    PROV[f"esm_pc{_i}"] = ("data/processed/esm2_cache/<DMS_filename>.npz key `emb` (src/embed_wt.py) via data/processed/features_m2.csv; position from " + RES, f"emb[position] projected on principal component {_i}",
                           "final-layer ESM-2 wild-type embedding at the position, centred and projected on component %d of an SVD fitted on the residues of the 56 development domains (src/features_m2.py); no score used" % _i)


def header(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f: return f.readline().strip().split(",")


def main():
    assert [f for f in PROV if f not in ESM_FEATURES] + ESM_FEATURES == M2_FEATURES and set(PROV) == set(M2_FEATURES), "the provenance table and config.M2_FEATURES differ"
    log = []
    def say(s=""): print(s); log.append(s)
    inputs = {"single_substitutions.csv.gz": PROCESSED / "single_substitutions.csv.gz", "position_maps.csv": PROCESSED / "position_maps.csv", "mapping_summary.csv": PROCESSED / "mapping_summary.csv"}
    say("(1) input headers (score-like column names marked):")
    bad = []
    for k, p in inputs.items():
        h = header(p); sc = [c for c in h if SCORE_TOKENS.search(c)]
        say(f"  {k}: {len(h)} columns; score-like: {sc if sc else 'none'}"); say(f"     columns: {h}")
        if k != "single_substitutions.csv.gz" and sc: bad.append((k, sc))
    ft, mp = (SRC / "features.py").read_text(), (SRC / "mapping.py").read_text(); f2, em = (SRC / "features_m2.py").read_text(), (SRC / "embed_wt.py").read_text()
    say("\n(2) score tokens in source (features.py, mapping.py), code lines only (comments and docstrings that deny a score read are listed, not counted):")
    for name, txt in (("features.py", ft), ("mapping.py", mp), ("features_m2.py", f2), ("embed_wt.py", em)):
        hits = [(i + 1, l.strip()[:150]) for i, l in enumerate(txt.splitlines()) if re.search(r"DMS_score|\bscore\b", l, re.I)]
        for i, l in hits: say(f"  {name}:{i}: {l}")
        if not hits: say(f"  {name}: no hit")
    code_hit = [l for l in ft.splitlines() if re.search(r"DMS_score", l) and not l.strip().startswith(("#", '"""'))]
    say("\n(3) features.py reads single_substitutions.csv.gz with usecols:")
    m = re.search(r'single_substitutions\.csv\.gz",\s*usecols=\[([^\]]*)\]', ft); cols = [c.strip().strip('"') for c in m.group(1).split(",")] if m else None
    say(f"  usecols = {cols}")
    if cols != ["DMS_filename", "mutant"]: bad.append(("features.py usecols", cols))
    if code_hit: bad.append(("features.py code line mentions DMS_score", code_hit))
    for name, txt in (("features_m2.py", f2), ("embed_wt.py", em)):
        if [l for l in txt.splitlines() if "DMS_score" in l and not l.strip().startswith(("#", '"""'))]: bad.append((f"{name} code line mentions DMS_score", None))
    ucm = re.findall(r"usecols=\[([^\]]*)\]", f2 + em); say(f"  usecols in features_m2.py and embed_wt.py: {ucm}")
    if any("score" in u.lower() for u in ucm): bad.append(("usecols names a score column", ucm))
    zz = np.load(PROCESSED / "esm2_cache" / sorted(p.name for p in (PROCESSED / "esm2_cache").glob("*.npz"))[0], allow_pickle=False); say(f"  esm2 cache keys: {sorted(zz.files)}")
    if sorted(zz.files) != ["aa_order", "emb", "logp", "seq"]: bad.append(("esm2 cache keys", sorted(zz.files)))
    say("\n(4) features.csv and features_m2.csv header and row order:")
    F = pd.read_csv(PROCESSED / "features.csv"); say(f"  columns: {list(F.columns)}; rows {len(F):,}")
    sub = pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant"])        # identifiers only; no score read
    same = (F.DMS_filename.values == sub.DMS_filename.values).all() and (F.mutant.values == sub.mutant.values).all(); say(f"  row order identical to single_substitutions.csv.gz (identifiers only): {same}")
    F2 = pd.read_csv(PROCESSED / "features_m2.csv"); say(f"  features_m2.csv columns: {list(F2.columns)}; rows {len(F2):,}")
    same2 = (F2.DMS_filename.values == sub.DMS_filename.values).all() and (F2.mutant.values == sub.mutant.values).all() and np.allclose(F2[M1_FEATURES].values, F[M1_FEATURES].values, equal_nan=True); say(f"  features_m2.csv: row order identical and the 17 M1 columns identical to features.csv: {same2}")
    if not same or not same2 or list(F.columns[3:]) != M1_FEATURES or list(F2.columns[3:]) != M2_FEATURES: bad.append(("features layout", None))
    F = F2
    if bad:
        say("\nSTOP: a feature may read a score:"); [say(f"  {b}") for b in bad]; (RESULTS / "logs" / "feature_provenance.txt").write_text("\n".join(log)); sys.exit(1)
    say("\nRESULT: no feature reads DMS_score or a value derived from it, directly or through a join.")
    say("  (Which variants exist, i.e. the row set, comes from the assay table but carries no score information.)")

    # domain identification
    F["domain"] = F.DMS_filename.str.replace(f"_{ASSAY_TAG}_.*", "", regex=True)
    rows = []
    for f in M2_FEATURES:
        v = F[["domain", f]].copy(); v[f] = v[f].round(6)
        nd = v.groupby(f, dropna=False).domain.nunique(); uniq = v[f].map(nd) if False else v.merge(nd.rename("nd"), left_on=f, right_index=True, how="left").nd
        rows.append(dict(feature=f, n_distinct_values=int(v[f].nunique(dropna=True)), share_of_rows_with_value_in_one_domain_only=float((uniq == 1).mean()),
                         position_level=f in ("rsa", "contacts10", "rel_pos", "esm_wt_marginal") or f.startswith("esm_pc")))
    for name, combo in (("rsa+contacts10", ["rsa", "contacts10"]), ("rsa+contacts10+rel_pos", ["rsa", "contacts10", "rel_pos"]), ("rsa+contacts10+rel_pos+wt_hyd+wt_vol", ["rsa", "contacts10", "rel_pos", "wt_hyd", "wt_vol"]), ("esm_pc1+esm_pc2", ["esm_pc1", "esm_pc2"]), ("esm_pc1..esm_pc8", [f"esm_pc{i}" for i in range(1, ESM_N_PCS + 1)])):
        v = F[["domain"] + combo].dropna().copy(); v[combo] = v[combo].round(6); nd = v.groupby(combo).domain.nunique().rename("nd"); uniq = v.merge(nd, left_on=combo, right_index=True, how="left").nd
        rows.append(dict(feature=name, n_distinct_values=int(len(nd)), share_of_rows_with_value_in_one_domain_only=float((uniq == 1).mean()), position_level=True))
    D = pd.DataFrame(rows); D.to_csv(RESULTS / "feature_domain_identification.csv", index=False)
    say("\nDomain identification (share of rows whose value, or tuple for combinations, occurs in exactly one of the 64 domains):"); say(D.round(4).to_string(index=False))

    ident = D.set_index("feature").share_of_rows_with_value_in_one_domain_only
    out = []
    for f in M2_FEATURES:
        src, col, how = PROV[f]
        pos = f in ("rsa", "contacts10", "rel_pos", "esm_wt_marginal") or f.startswith("esm_pc"); esm = f in ESM_FEATURES
        out.append(dict(feature=f, source_file=src, source_column=col, computation=how, reads_DMS_score=False, derived_from_score=False,
                        feature_set=("M2 addition" if esm else "M1"), can_identify_domain=(f"alone: {'yes' if ident[f] >= 0.5 else 'no'}; with the other position-level features: share {ident['rsa+contacts10+rel_pos']:.3f} of rows unique to one domain" if pos else ("alone: " + ("yes" if ident[f] >= 0.5 else "no") + "; residue-level only")),
                        share_rows_value_unique_to_one_domain=round(float(ident[f]), 4)))
    P = pd.DataFrame(out); P.to_csv(RESULTS / "feature_provenance.csv", index=False)
    (RESULTS / "logs" / "feature_provenance.txt").write_text("\n".join(log) + "\n")
    print(f"\nwrote results/feature_provenance.csv ({len(P)} features)")


if __name__ == "__main__":
    main()

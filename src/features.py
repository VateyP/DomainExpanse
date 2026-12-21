"""Day 5: M1 features for every single substitution, from sequence and structure only. Reads no score and not the sealed file.

What:    one row per single substitution (all 65,887, identical row order to single_substitutions.csv.gz). Features (plan section 6g):
         wt_hyd, mt_hyd, d_hyd (Kyte-Doolittle), wt_vol, mt_vol, d_vol (Zamyatnin side-chain volume, A^3), wt_chg, mt_chg, d_chg (Asp, Glu -1; Lys, Arg +1),
         wt_pro, mt_pro, wt_gly, mt_gly (flags), blosum62, rsa (position maps, clipped to 0..1), contacts10 (other residues of the mapped chain whose C-beta,
         C-alpha for glycine or a missing C-beta, lies within 10 A of the target residue's C-beta; first model; standard residues only), rel_pos (position / construct length).
         Missing values are written as empty cells (the model handles them natively) and reported by feature and domain.
Inputs:  data/processed/single_substitutions.csv.gz (columns DMS_filename and mutant ONLY), position_maps.csv, mapping_summary.csv, data/raw/structures/*.pdb
Outputs: data/processed/features.csv, results/features_missing.csv, results/logs/features.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/features.py
"""
import sys, hashlib, pathlib
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from Bio.PDB import PDBParser
from Bio.Align import substitution_matrices
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
import no_sealed; no_sealed.install()

VOL = dict(A=88.6, R=173.4, N=114.1, D=111.1, C=108.5, Q=143.8, E=138.4, G=60.1, H=153.2, I=166.7, L=166.7, K=168.6, M=162.9, F=189.9, P=112.7, S=89.0, T=116.1, W=227.8, Y=193.6, V=140.0)   # Zamyatnin 1972, A^3
CHG = {a: 0 for a in VOL}; CHG.update(D=-1, E=-1, K=1, R=1)
FEATURES = M1_FEATURES


def contact_numbers(pdb, chain, radius):
    """{(resseq, icode): contact number} for the standard residues of one chain (first model)."""
    st = PDBParser(QUIET=True).get_structure(pdb, RAW / "structures" / f"{pdb}.pdb"); ch = st[0][chain]; keys, xyz = [], []
    for r in ch:
        if r.id[0] != " ": continue
        a = r["CB"] if ("CB" in r and r.get_resname() != "GLY") else (r["CA"] if "CA" in r else None)
        if a is None: continue
        keys.append((r.id[1], r.id[2].strip())); xyz.append(a.coord)
    xyz = np.array(xyz); tree = cKDTree(xyz); cnt = [len(x) - 1 for x in tree.query_ball_point(xyz, radius)]       # minus the residue itself
    return dict(zip(keys, cnt))


def main():
    V = pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant"]); n0 = len(V)          # no score column is read
    V["position"] = V.mutant.str[1:-1].astype(int); V["wt"] = V.mutant.str[0]; V["mt"] = V.mutant.str[-1]
    M = pd.read_csv(PROCESSED / "position_maps.csv", keep_default_na=True).rename(columns={"target_pos": "position"}); S = pd.read_csv(PROCESSED / "mapping_summary.csv").set_index("DMS_filename")
    M["pdb_icode"] = M.pdb_icode.fillna("").astype(str).str.strip()
    cn = {}
    for fn, r in S.iterrows():
        for k, v in contact_numbers(r.pdb, r.chain, M1_CONTACT_RADIUS).items(): cn[(fn, k[0], k[1])] = v
    M["contacts10"] = [cn.get((f, int(rs), ic), np.nan) if pd.notna(rs) else np.nan for f, rs, ic in zip(M.DMS_filename, M.pdb_resseq, M.pdb_icode)]
    M["rsa"] = M.rsa.clip(0, 1)
    X = V.merge(M[["DMS_filename", "position", "target_aa", "rsa", "contacts10"]], on=["DMS_filename", "position"], how="left", validate="m:1"); assert len(X) == n0
    assert (X.target_aa == X.wt).all(), "a wild-type residue in the mutant name differs from the construct sequence"
    B = substitution_matrices.load("BLOSUM62")
    for tag, col in (("wt", "wt"), ("mt", "mt")):
        X[f"{tag}_hyd"] = X[col].map(KD); X[f"{tag}_vol"] = X[col].map(VOL); X[f"{tag}_chg"] = X[col].map(CHG)
    X["d_hyd"] = X.mt_hyd - X.wt_hyd; X["d_vol"] = X.mt_vol - X.wt_vol; X["d_chg"] = X.mt_chg - X.wt_chg
    for tag in ("wt", "mt"): X[f"{tag}_pro"] = (X[tag] == "P").astype(int); X[f"{tag}_gly"] = (X[tag] == "G").astype(int)
    X["blosum62"] = [B[w][m] for w, m in zip(X.wt, X.mt)]; X["rel_pos"] = X.position / X.DMS_filename.map(S.seq_len)
    out = X[["DMS_filename", "mutant", "position"] + FEATURES]; assert list(out.columns[3:]) == FEATURES and len(out) == n0
    out.to_csv(PROCESSED / "features.csv", index=False); h = hashlib.sha256((PROCESSED / "features.csv").read_bytes()).hexdigest()
    print(f"features.csv: {len(out):,} rows x {len(FEATURES)} features; sha256 {h}")
    miss = out[FEATURES].isna().sum(); print("\nmissing values per feature (of {:,} rows):".format(len(out))); print(miss[miss > 0].to_string() if (miss > 0).any() else "none")
    out = out.assign(domain=out.DMS_filename.str.replace(f"_{ASSAY_TAG}_.*", "", regex=True)); bd = out.groupby("domain")[FEATURES].apply(lambda g: g.isna().sum()); bd = bd.loc[(bd > 0).any(axis=1)]
    bd.assign(variants=out.groupby("domain").size().reindex(bd.index)).reset_index().to_csv(RESULTS / "features_missing.csv", index=False)
    print(f"\ndomains with any missing feature: {len(bd)} of {out.domain.nunique()}"); print(bd.to_string() if len(bd) else "")
    print("\nsummary (non-missing):"); pd.set_option("display.width", 220); print(out[FEATURES].describe().T[["count", "mean", "std", "min", "max"]].round(3).to_string())
    print("\nrows with rsa exactly 0 or 1:", int((out.rsa == 0).sum()), int((out.rsa == 1).sum()), "| contacts10 range", int(out.contacts10.min()), int(out.contacts10.max()))


if __name__ == "__main__":
    main()

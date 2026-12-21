"""Day 6: M2 features = the 17 M1 features plus ESM-2 wild-type marginal and 8 principal components of the wild-type embedding. Plan section 6i. Reads no score and not the sealed file.

What:    esm_wt_marginal = log p(mutant) - log p(wild type) at the mutated position (cached by src/embed_wt.py, unmasked wild-type pass).
         esm_pc1..esm_pc8 = the wild-type per-residue embedding at the position projected on the first ESM_N_PCS principal components of a centred SVD fitted on every residue of the
         56 DEVELOPMENT domains (unsupervised; identifiers only are read from dev_splits.csv; the wholly sealed domains are not in the fit). The sign of each component is fixed so that
         its largest absolute loading is positive. Row order is identical to features.csv (= single_substitutions.csv.gz). Fails loudly on a missing cache entry, a wild-type mismatch or a missing value.
Inputs:  data/processed/features.csv (M1 features), data/processed/esm2_cache/*.npz, data/processed/dev_splits.csv (domain and DMS_filename columns only)
Outputs: data/processed/features_m2.csv, results/features_m2_report.csv (variance explained per component, missing counts), results/logs/features_m2.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/features_m2.py
"""
import sys, hashlib, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
import no_sealed; no_sealed.install()

AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"; CACHE = PROCESSED / "esm2_cache"


def main():
    F = pd.read_csv(PROCESSED / "features.csv"); n0 = len(F); assert list(F.columns[3:]) == M1_FEATURES
    dev_files = sorted(pd.read_csv(DEV_SPLITS_FILE, usecols=["DMS_filename"]).DMS_filename.unique()); assert len(dev_files) == 56, len(dev_files)
    files = sorted(F.DMS_filename.unique()); assert len(files) == 64
    Z = {}
    for fn in files:
        p = CACHE / f"{fn}.npz"; assert p.exists(), f"MISSING embedding cache for {fn}: run src/embed_wt.py"
        z = np.load(p, allow_pickle=False); Z[fn] = (str(z["seq"]), z["logp"].astype(np.float64), z["emb"].astype(np.float64)); assert str(z["aa_order"]) == AA_ORDER
    X = np.vstack([Z[fn][2] for fn in dev_files]); mu = X.mean(0); U, sv, Vt = np.linalg.svd(X - mu, full_matrices=False); comps = Vt[:ESM_N_PCS].copy()
    for i in range(ESM_N_PCS): comps[i] *= 1 if comps[i][np.abs(comps[i]).argmax()] > 0 else -1             # fixed sign: largest absolute loading positive
    evr = (sv ** 2) / (sv ** 2).sum(); print(f"PCA fitted on {X.shape[0]:,} residues of {len(dev_files)} development domains; first {ESM_N_PCS} components explain {evr[:ESM_N_PCS].sum():.3f} of the variance: {np.round(evr[:ESM_N_PCS], 3).tolist()}")
    marg = np.full(n0, np.nan); pcs = np.full((n0, ESM_N_PCS), np.nan)
    for fn, idx in F.groupby("DMS_filename").indices.items():
        seq, logp, emb = Z[fn]; sub = F.iloc[idx]; pos = sub.position.values - 1; wt = np.array([AA_ORDER.index(m[0]) for m in sub.mutant]); mt = np.array([AA_ORDER.index(m[-1]) for m in sub.mutant])
        assert (pos >= 0).all() and (pos < len(seq)).all() and all(seq[p] == m[0] for p, m in zip(pos, sub.mutant)), f"{fn}: wild-type residue differs from the cached sequence"
        marg[idx] = logp[pos, mt] - logp[pos, wt]; pcs[idx] = (emb[pos] - mu) @ comps.T
    out = F.copy(); out["esm_wt_marginal"] = marg
    for i in range(ESM_N_PCS): out[f"esm_pc{i + 1}"] = pcs[:, i]
    assert list(out.columns[3:]) == M2_FEATURES and len(out) == n0 and out[ESM_FEATURES].notna().all().all(), "a value is missing or the column order differs from M2_FEATURES"
    out.to_csv(PROCESSED / "features_m2.csv", index=False); h = hashlib.sha256((PROCESSED / "features_m2.csv").read_bytes()).hexdigest()
    print(f"features_m2.csv: {n0:,} rows x {len(M2_FEATURES)} features; sha256 {h}"); print("\nsummary of the new features:"); pd.set_option("display.width", 200); print(out[ESM_FEATURES].describe().T[["count", "mean", "std", "min", "max"]].round(3).to_string())
    rep = pd.DataFrame(dict(component=[f"esm_pc{i + 1}" for i in range(ESM_N_PCS)], variance_explained=evr[:ESM_N_PCS], fitted_on_residues=X.shape[0], fitted_on_domains=len(dev_files)))
    rep.to_csv(RESULTS / "features_m2_report.csv", index=False)


if __name__ == "__main__":
    out = []
    class Tee:
        def write(s, x): sys.__stdout__.write(x); out.append(x)
        def flush(s): sys.__stdout__.flush()
    sys.stdout = Tee()
    try: main()
    finally: sys.stdout = sys.__stdout__; (RESULTS / "logs" / "features_m2.txt").write_text("".join(out))

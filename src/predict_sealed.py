"""Day 7 step 1 (plan section 6k; written 2026-12-13): fit M1 or M2 on the FULL development set with the frozen settings and predict every variant that is not in the development set.

What:    no score of any non-development variant is read or used, and the sealed identifier file is NOT opened (the guard in no_sealed.py blocks it): the variants to predict are all rows of the
         feature table that are not in dev_splits.csv; their number must equal the sealed total in results/sealed_summary.csv (a descriptive file), else the script stops. final_eval.py later joins the
         predictions to the sealed identifiers. For each regime A, B, C primary the model of plan 6g (M1) or 6i (M2) is tuned on the 8-combination grid by mean squared error on 4 grouped inner folds
         of the training set (same grouping unit as the regime: random variants; (domain, position) groups; whole bundles) with the first model seed, then M1_N_MEMBERS bootstrap members per model
         seed are fitted (stream default_rng([seed, regime index, N_FOLDS, member]); the fold index N_FOLDS = 5 marks the full-training fit and collides with no cross-validation stream), and the prediction
         is the mean over all members. So there are three predictions per variant, one per regime-matched fit; final_eval.py takes the column that matches each sealed variant's regime. Only the development
         scores are read from single_substitutions.csv.gz (read in chunks and kept only for development rows). Nothing is tuned on any sealed score.
         --dev-check (development data only; no sealed variant is predicted or counted): the SAME fit-and-predict code is run in a temporary directory with a development subset as training set
         (rows whose fold_A is not 4) and the held-back development rows (fold_A = 4) as the variants to predict, with pseudo regime labels (position mod 3: 0 -> A, 1 -> B, 2 -> C) so that all three prediction
         columns are exercised. It writes devcheck_predictions_<m>.csv (the layout of sealed_predictions_<m>.csv), devcheck_ids.csv (domain, position, mutant, regime; the layout of the sealed identifiers,
         no score) and devcheck_tuning_<m>.csv to the temporary directory (printed; --out DIR to choose it), and prints the held-back development per-domain rho of the regime-A column beside the logged
         cross-validation fold-4 value of regime A (results/<m>_folds.csv) as a sanity check. The layout is then compared with what final_eval.py reads by
         `final_eval.py --self-test --format-file <predictions> --format-ids <ids>`.
Inputs:  data/processed/dev_splits.csv (hash-checked), features.csv (M1) or features_m2.csv (M2), single_substitutions.csv.gz (development scores only), results/sealed_summary.csv (count check, real mode)
Outputs: results/sealed_predictions_<m1|m2>.csv (columns domain, mutant, prediction_A, prediction_B, prediction_C_primary), results/sealed_fit_<m1|m2>_tuning.csv, results/logs/predict_sealed_<m1|m2>.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/predict_sealed.py --model M1 [--dev-check [--out DIR]]     (the real mode only after plan section 6k is frozen and the owner has said go)
"""
import argparse, sys, time, pathlib, tempfile
import numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
from baselines import verify_splits
from train_m1 import tune, hgb
import no_sealed; no_sealed.install()

PRED_COLS = [f"prediction_{r}" for r in M1_REGIMES]            # prediction_A, prediction_B, prediction_C_primary


def fit_predict(S, X, y, XR, seeds, t0, label):
    """Fit on the training rows (S: the training frame with the split columns; X, y arrays) once per regime and predict XR. Returns (prediction frame, tuning frame)."""
    out, tun = {}, []
    for ri, reg in enumerate(M1_REGIMES):
        T, _ = tune(reg, X, y, S.reset_index(drop=True), seeds[0], None); best = {k: T.loc[T.chosen].iloc[0][k] for k in M1_GRID}; best = {k: (int(v) if k != "learning_rate" else float(v)) for k, v in best.items()}
        T.insert(0, "regime", reg); tun.append(T); P = []
        for seed in seeds:
            for m in range(M1_N_MEMBERS):
                rng = np.random.default_rng([seed, ri, N_FOLDS, m]); idx = rng.integers(0, len(S), len(S)); P.append(hgb(best, rng.integers(2 ** 31 - 1)).fit(X[idx], y[idx]).predict(XR))
        out[f"prediction_{reg}"] = np.mean(P, axis=0); print(f"{label} {reg:10s} chosen {best}; inner MSE {T.inner_mse.min():.4f}; members {len(P)}; elapsed {time.time() - t0:,.0f}s", flush=True)
    return pd.DataFrame(out), pd.concat(tun)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--model", choices=["M1", "M2"], required=True); ap.add_argument("--seeds", type=int, default=3); ap.add_argument("--dev-check", action="store_true"); ap.add_argument("--out"); a = ap.parse_args()
    feats, ffile = (M1_FEATURES, "features.csv") if a.model == "M1" else (M2_FEATURES, "features_m2.csv"); seeds = M1_SEEDS[:a.seeds]; assert a.seeds == 3, "the frozen design uses 3 model seeds"
    t0 = time.time(); verify_splits(); D = pd.read_csv(DEV_SPLITS_FILE); F = pd.read_csv(PROCESSED / ffile); assert list(F.columns[3:]) == feats
    F["domain"] = F.DMS_filename.str.replace(f"_{ASSAY_TAG}_.*", "", regex=True); key = lambda d: d.DMS_filename + "|" + d.mutant; dev_keys = set(key(D))
    sc = pd.concat([c[key(c).isin(dev_keys)] for c in pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant", "DMS_score"], chunksize=20000)])          # development rows only are kept
    S = D.merge(F.drop(columns=["domain"]), on=["DMS_filename", "mutant", "position"], how="left", validate="1:1").merge(sc, on=["DMS_filename", "mutant"], how="left", validate="1:1")
    assert len(S) == len(D) == 54546 and S.DMS_score.notna().all() and S[feats].notna().sum().min() > 0
    tag = a.model.lower()
    if a.dev_check:
        out_dir = pathlib.Path(a.out) if a.out else pathlib.Path(tempfile.mkdtemp(prefix="predict_sealed_devcheck_")); out_dir.mkdir(parents=True, exist_ok=True)
        hold = (S.fold_A == 4).values; Str, H = S[~hold].reset_index(drop=True), S[hold].reset_index(drop=True); assert len(Str) + len(H) == len(S) and len(H) > 10000
        print(f"{a.model} DEV-CHECK in {out_dir}: training on {len(Str):,} development rows (fold_A != 4), predicting {len(H):,} held-back development rows (fold_A = 4); no sealed variant is involved", flush=True)
        pred, tun = fit_predict(Str, Str[feats].values.astype(float), Str.DMS_score.values, H[feats].values.astype(float), seeds, t0, a.model)
        pred.insert(0, "mutant", H.mutant.values); pred.insert(0, "domain", H.domain.values); assert pred.notna().all().all() and not pred.duplicated(["domain", "mutant"]).any()
        ids = pd.DataFrame(dict(domain=H.domain, position=H.position, mutant=H.mutant, regime=np.array(["A", "B", "C"])[H.position.values % 3]))
        pred.to_csv(out_dir / f"devcheck_predictions_{tag}.csv", index=False); ids.to_csv(out_dir / "devcheck_ids.csv", index=False); tun.to_csv(out_dir / f"devcheck_tuning_{tag}.csv", index=False)
        rho = pd.Series({d: spearmanr(g.p, g.y)[0] for d, g in pd.DataFrame(dict(domain=H.domain.values, p=pred.prediction_A.values, y=H.DMS_score.values)).groupby("domain")})
        logged = pd.read_csv(RESULTS / f"{tag}_folds.csv").query("regime == 'A' and outer_fold == 4").rho_mean.iloc[0]
        print(f"\nsanity check (development data): mean per-domain rho of the regime-A column on the held-back rows {rho.mean():+.4f} over {len(rho)} domains; logged cross-validation fold 4 of regime A for {a.model}: {logged:+.4f}")
        print(f"files written to {out_dir}: devcheck_predictions_{tag}.csv ({len(pred):,} rows), devcheck_ids.csv, devcheck_tuning_{tag}.csv"); return
    R = F[~key(F).isin(dev_keys)].reset_index(drop=True); exp = int(pd.read_csv(RESULTS / "sealed_summary.csv").set_index("regime").loc["total sealed", "variants"])
    assert len(R) == exp == 11341, f"{len(R)} non-development variants, expected {exp}"
    print(f"{a.model}: development rows {len(S):,}; variants to predict {len(R):,}; features {len(feats)}; seeds {seeds}; members per seed {M1_N_MEMBERS}", flush=True)
    pred, tun = fit_predict(S, S[feats].values.astype(float), S.DMS_score.values, R[feats].values.astype(float), seeds, t0, a.model)
    pred.insert(0, "mutant", R.mutant.values); pred.insert(0, "domain", R.domain.values); assert pred.notna().all().all() and not pred.duplicated(["domain", "mutant"]).any()
    pred.to_csv(RESULTS / f"sealed_predictions_{tag}.csv", index=False); tun.to_csv(RESULTS / f"sealed_fit_{tag}_tuning.csv", index=False); print(f"wrote results/sealed_predictions_{tag}.csv ({len(pred):,} rows)")


if __name__ == "__main__":
    out = []
    class Tee:
        def write(s, x): sys.__stdout__.write(x); out.append(x)
        def flush(s): sys.__stdout__.flush()
    sys.stdout = Tee()
    try: main()
    finally:
        sys.stdout = sys.__stdout__
        if "--dev-check" not in sys.argv: (RESULTS / "logs" / f"predict_sealed_{sys.argv[sys.argv.index('--model') + 1].lower() if '--model' in sys.argv else 'x'}.txt").write_text("".join(out))
        else: (RESULTS / "logs" / f"predict_sealed_devcheck_{sys.argv[sys.argv.index('--model') + 1].lower() if '--model' in sys.argv else 'x'}.txt").write_text("".join(out))

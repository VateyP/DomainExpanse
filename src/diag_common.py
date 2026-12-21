"""Library (no command line) for the post-hoc diagnostics of plan section 6h: the M1 pipeline of src/train_m1.py with a replaceable training target.

What:    run_pipeline(tag, target_for_fold) repeats train_m1.py exactly (same data merge and hash gate, same inner folds, tuning on the first seed, same bootstrap
         streams default_rng([seed, regime index, outer fold, member]), 1 seed, same model and grid) except that the training target comes from
         target_for_fold(reg, fold, train_mask, S, y_true) -> array of length len(S) (only its training entries are used). The true scores are never used to
         score here; features_file and feats default to M1 (features.csv, M1_FEATURES); M2 passes features_m2.csv and M2_FEATURES (src/diag_centred_canary_m2.py); scoring against the true scores is done by src/eval_m1.py. M1, the grid, the features and the limits are imported, not redefined.
Inputs:  as train_m1.py. Outputs: results/<tag>_oof_predictions.csv, results/<tag>_tuning.csv, results/logs/train_<tag>.txt (written by the calling script's stdout redirect)
"""
import sys, time, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
from baselines import verify_splits, REGIMES
from train_m1 import tune, hgb
import no_sealed; no_sealed.install()


def run_pipeline(tag, target_for_fold, features_file="features.csv", feats=None):
    t0 = time.time(); verify_splits(); seeds = M1_SEEDS[:1]; feats = list(M1_FEATURES if feats is None else feats)
    S = pd.read_csv(DEV_SPLITS_FILE); n0 = len(S); F = pd.read_csv(PROCESSED / features_file); V = pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant", "DMS_score"])
    S = S.merge(F, on=["DMS_filename", "mutant", "position"], how="left", validate="1:1").merge(V, on=["DMS_filename", "mutant"], how="left", validate="1:1")
    assert len(S) == n0 and S.DMS_score.notna().all(); y_true = S.DMS_score.values.copy(); X = S[feats].values.astype(float)
    print(f"{tag}: dev rows {n0:,}; features {len(feats)} ({features_file}); seed {seeds[0]}; members {M1_N_MEMBERS}", flush=True); out_rows, tun_rows = [], []; n_outer = n_tune = n_member = 0
    for ri, reg in enumerate(M1_REGIMES):
        col = REGIMES[reg]; pred = np.full(len(S), np.nan); sd = np.full(len(S), np.nan)
        for f in range(N_FOLDS):
            tr = (S[col] != f).values; te = ~tr; y = np.asarray(target_for_fold(reg, f, tr, S, y_true), float); assert y.shape == (len(S),) and not np.isnan(y[tr]).any()
            T, nf = tune(reg, X[tr], y[tr], S[tr].reset_index(drop=True), seeds[0], None); n_tune += nf; best = {k: T.loc[T.chosen].iloc[0][k] for k in M1_GRID}; best = {k: (int(v) if k != "learning_rate" else float(v)) for k, v in best.items()}
            T.insert(0, "outer_fold", f); T.insert(0, "regime", reg); tun_rows.append(T); P = []
            for m in range(M1_N_MEMBERS):
                rng = np.random.default_rng([seeds[0], ri, f, m]); idx = rng.integers(0, tr.sum(), tr.sum()); mod = hgb(best, rng.integers(2 ** 31 - 1)).fit(X[tr][idx], y[tr][idx]); P.append(mod.predict(X[te])); n_member += 1
            P = np.array(P); pred[te] = P.mean(0); sd[te] = P.std(0, ddof=0); n_outer += 1
            print(f"{reg:10s} outer fold {f}: train {tr.sum():,} test {te.sum():,}; chosen {best}; inner MSE {T.inner_mse.min():.4f}; elapsed {time.time() - t0:,.0f}s", flush=True)
        assert not np.isnan(pred).any()
        d = pd.DataFrame(dict(regime=reg, DMS_filename=S.DMS_filename, domain=S.domain, mutant=S.mutant, position=S.position, outer_fold=S[col])); d["pred"] = pred; d["std"] = sd; d["pred_s0"] = pred; d["std_s0"] = sd; out_rows.append(d)
    pd.concat(out_rows).to_csv(RESULTS / f"{tag}_oof_predictions.csv", index=False); pd.concat(tun_rows).to_csv(RESULTS / f"{tag}_tuning.csv", index=False)
    print(f"\nouter-fold runs: {n_outer}; tuning fits: {n_tune:,}; member fits: {n_member:,}; total {time.time() - t0:,.0f}s")

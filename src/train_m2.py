"""Day 6: train M2 (M1's 17 features plus the 9 ESM-2 features; plan section 6i, frozen before any M2 score) on the development set only; out-of-fold predictions and uncertainty.

What:    identical in method to src/train_m1.py (imports its tune, hgb and COMBOS; same grid, inner folds, bootstrap streams default_rng([seed, regime index, outer fold, member]), 10 members
         per seed, population sd) except that the feature matrix is data/processed/features_m2.csv with M2_FEATURES (26). Tuning uses the first model seed only. Reads development targets only;
         the sealed file is unreadable here (no_sealed guard) and the split files are hash-checked first.
Inputs:  data/processed/dev_splits.csv, features_m2.csv, single_substitutions.csv.gz (DMS_score of development variants), config.py
Outputs: results/<tag>_oof_predictions.csv, results/<tag>_tuning.csv, results/logs/train_<tag>.txt   (tag = m2)
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/train_m2.py --seeds 3 --tag m2
"""
import argparse, sys, time, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
from baselines import verify_splits, REGIMES
from train_m1 import tune, hgb, COMBOS
import no_sealed; no_sealed.install()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--seeds", type=int, default=3); ap.add_argument("--tag", required=True); a = ap.parse_args()
    assert 1 <= a.seeds <= len(M1_SEEDS); seeds = M1_SEEDS[:a.seeds]; t0 = time.time(); verify_splits()
    S = pd.read_csv(DEV_SPLITS_FILE); n0 = len(S); F = pd.read_csv(PROCESSED / "features_m2.csv"); V = pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant", "DMS_score"])
    S = S.merge(F, on=["DMS_filename", "mutant", "position"], how="left", validate="1:1").merge(V, on=["DMS_filename", "mutant"], how="left", validate="1:1")
    assert len(S) == n0 and S.DMS_score.notna().all() and len(S) == len(set(zip(S.DMS_filename, S.mutant))) and S[ESM_FEATURES].notna().all().all()
    y = S.DMS_score.values.copy(); X = S[M2_FEATURES].values.astype(float)
    print(f"dev rows {n0:,}; features {len(M2_FEATURES)}; seeds {seeds}; members per seed {M1_N_MEMBERS}; grid {len(COMBOS)} combinations; tag {a.tag}", flush=True)
    out_rows, tun_rows = [], []; n_outer = n_tune_fits = n_member_fits = 0
    for ri, reg in enumerate(M1_REGIMES):
        col = REGIMES[reg]; pred = np.full((len(S), len(seeds)), np.nan); sd = np.full((len(S), len(seeds)), np.nan)
        for f in range(N_FOLDS):
            tr = (S[col] != f).values; te = ~tr; Str = S[tr].reset_index(drop=True)
            T, nf = tune(reg, X[tr], y[tr], Str, seeds[0], None); n_tune_fits += nf; best = {k: T.loc[T.chosen].iloc[0][k] for k in M1_GRID}; best = {k: (int(v) if k != "learning_rate" else float(v)) for k, v in best.items()}
            T.insert(0, "outer_fold", f); T.insert(0, "regime", reg); tun_rows.append(T)
            for si, seed in enumerate(seeds):
                P = []
                for m in range(M1_N_MEMBERS):
                    rng = np.random.default_rng([seed, ri, f, m]); idx = rng.integers(0, tr.sum(), tr.sum()); mod = hgb(best, rng.integers(2 ** 31 - 1)).fit(X[tr][idx], y[tr][idx]); P.append(mod.predict(X[te])); n_member_fits += 1
                P = np.array(P); pred[te, si] = P.mean(0); sd[te, si] = P.std(0, ddof=0)
            n_outer += 1; print(f"{reg:10s} outer fold {f}: train {tr.sum():,} test {te.sum():,}; chosen {best}; inner MSE {T.inner_mse.min():.4f}; elapsed {time.time() - t0:,.0f}s", flush=True)
        assert not np.isnan(pred).any()
        d = pd.DataFrame(dict(regime=reg, DMS_filename=S.DMS_filename, domain=S.domain, mutant=S.mutant, position=S.position, outer_fold=S[col]))
        d["pred"] = pred.mean(1); d["std"] = np.sqrt((sd ** 2).mean(1) + pred.var(1, ddof=0))           # pooled over all members of all seeds (equal member counts)
        for si in range(len(seeds)): d[f"pred_s{si}"] = pred[:, si]; d[f"std_s{si}"] = sd[:, si]
        out_rows.append(d)
    pd.concat(out_rows).to_csv(RESULTS / f"{a.tag}_oof_predictions.csv", index=False); Tt = pd.concat(tun_rows); Tt.to_csv(RESULTS / f"{a.tag}_tuning.csv", index=False)
    print(f"\nouter-fold runs: {n_outer} (3 regimes x {N_FOLDS} folds); tuning fits: {n_tune_fits:,}; ensemble member fits: {n_member_fits:,}; total {time.time() - t0:,.0f}s")
    ch = Tt[Tt.chosen].groupby(["regime"] + list(M1_GRID)).size().rename("outer_folds"); print("\nchosen hyperparameters (outer folds per combination):"); print(ch.to_string())


if __name__ == "__main__":
    main()

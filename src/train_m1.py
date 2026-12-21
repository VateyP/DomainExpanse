"""Day 5: train M1 (HistGradientBoostingRegressor + bootstrap ensemble) on the development set only; out-of-fold predictions and uncertainty. Plan section 6g (frozen before any score).

What:    for regimes A, B and C primary and 5 outer folds each: tune the 8-combination grid by mean squared error on 4 grouped inner folds inside the outer training set
         (same grouping unit as the regime; first model seed only), then train M1_N_MEMBERS bootstrap members per seed with the chosen hyperparameters and predict the outer test fold.
         prediction = mean over all members of all seeds; std = population std over those members. Reads scores (targets) of DEVELOPMENT variants only; the sealed file is
         unreadable here (no_sealed guard) and dev_splits.csv / dev_set.csv are hash-checked against the plan before anything runs.
         --canary shuffles the target within each domain (seed M1_CANARY_SEED) before everything else; predictions are still evaluated against the true scores by eval_m1.py.
Inputs:  data/processed/dev_splits.csv, features.csv, single_substitutions.csv.gz (DMS_score of dev variants), config.py (grid, seeds)
Outputs: results/<tag>_oof_predictions.csv, results/<tag>_tuning.csv, results/logs/train_<tag>.txt   (tag = m1_1seed | m1 | m1_canary)
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/train_m1.py --seeds 1 --tag m1_1seed
         /opt/anaconda3/envs/domainexpanse/bin/python -I src/train_m1.py --seeds 3 --tag m1
         /opt/anaconda3/envs/domainexpanse/bin/python -I src/train_m1.py --seeds 1 --canary --tag m1_canary
"""
import argparse, itertools, sys, time, pathlib
import numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import KFold, GroupKFold
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
from baselines import verify_splits, REGIMES
from split_tools import assign
import no_sealed; no_sealed.install()

COMBOS = [dict(zip(M1_GRID, v)) for v in itertools.product(*M1_GRID.values())]       # 8, learning_rate slowest-varying


def hgb(params, seed): return HistGradientBoostingRegressor(**M1_FIXED, **params, random_state=int(seed))


def inner_folds(reg, S):
    """Inner fold id per row of the outer training set S (same grouping unit as the regime), INNER_FOLDS folds, seed INNER_SEED."""
    n = len(S)
    if reg == "A":
        fold = np.zeros(n, int)
        for k, (_, te) in enumerate(KFold(INNER_FOLDS, shuffle=True, random_state=INNER_SEED).split(np.arange(n))): fold[te] = k
        return fold
    if reg == "B":
        g = pd.factorize(S.domain + "|" + S.position.astype(str))[0]; fold = np.zeros(n, int)
        for k, (_, te) in enumerate(GroupKFold(INNER_FOLDS, shuffle=True, random_state=INNER_SEED).split(np.zeros(n), groups=g)): fold[te] = k
        return fold
    g = pd.factorize(S.group_C_primary)[0]; return assign(g, np.ones(n), INNER_FOLDS, INNER_SEED)       # whole bundles, balanced largest-first assignment


def tune(reg, X, y, S, tune_seed, log):
    inner = inner_folds(reg, S); assert set(inner) == set(range(INNER_FOLDS)); rows = []
    for ci, p in enumerate(COMBOS):
        mse = []
        for k in range(INNER_FOLDS):
            tr, va = inner != k, inner == k; m = hgb(p, tune_seed).fit(X[tr], y[tr]); mse.append(float(np.mean((m.predict(X[va]) - y[va]) ** 2)))
        rows.append(dict(combo=ci, **p, inner_mse=float(np.mean(mse))))
    T = pd.DataFrame(rows); T["chosen"] = False; T.loc[T.inner_mse.idxmin(), "chosen"] = True       # idxmin: first minimum, i.e. the earlier combination on ties
    return T, len(COMBOS) * INNER_FOLDS


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--seeds", type=int, default=1); ap.add_argument("--canary", action="store_true"); ap.add_argument("--tag", required=True); a = ap.parse_args()
    assert 1 <= a.seeds <= len(M1_SEEDS); seeds = M1_SEEDS[:a.seeds]; t0 = time.time(); verify_splits()
    S = pd.read_csv(DEV_SPLITS_FILE); n0 = len(S)
    F = pd.read_csv(PROCESSED / "features.csv"); V = pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant", "DMS_score"])
    S = S.merge(F, on=["DMS_filename", "mutant", "position"], how="left", validate="1:1").merge(V, on=["DMS_filename", "mutant"], how="left", validate="1:1")
    assert len(S) == n0 and S.DMS_score.notna().all() and len(S) == len(set(zip(S.DMS_filename, S.mutant)))
    y_true = S.DMS_score.values.copy(); y = y_true.copy()
    if a.canary:
        rng = np.random.default_rng(M1_CANARY_SEED)
        for dom in sorted(S.domain.unique()): idx = np.where(S.domain.values == dom)[0]; y[idx] = rng.permutation(y_true[idx])
        print(f"CANARY: target shuffled within each of {S.domain.nunique()} domains (seed {M1_CANARY_SEED}); share of rows whose target changed {np.mean(y != y_true):.3f}")
    X = S[M1_FEATURES].values.astype(float); print(f"dev rows {n0:,}; features {len(M1_FEATURES)}; seeds {seeds}; members per seed {M1_N_MEMBERS}; grid {len(COMBOS)} combinations; tag {a.tag}")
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
    prev = RESULTS / "m1_1seed_tuning.csv"
    if a.tag != "m1_1seed" and not a.canary and prev.exists():
        P0 = pd.read_csv(prev); same = P0[P0.chosen][["regime", "outer_fold", "combo"]].reset_index(drop=True).equals(Tt[Tt.chosen][["regime", "outer_fold", "combo"]].reset_index(drop=True)); print("\nchosen hyperparameters identical to the 1-seed run:", same)


if __name__ == "__main__":
    main()

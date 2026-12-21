"""POST-HOC DIAGNOSTIC (plan section 6h, second round): centred canary. In each outer training set subtract each domain's training-row mean from its training targets, then shuffle the centred targets
within the domain among its training rows only; run M1 as before.

What:    removes between-domain target structure (domain means) and then destroys within-domain structure; test rows never enter the training labels. Same outer folds, regimes A, B, C primary,
         1 model seed; the shuffle seed S is a parameter (config M1_CENTRED_SEEDS). Predictions are scored against the TRUE scores by src/eval_m1.py. The original canary stays on record as failed;
         M1, the grid, the features and the 0.03 limit are unchanged. Limit for this canary: |mean over the 3 seeds of the mean per-domain rho| <= 0.03 in each regime (plan section 6h).
Inputs:  as src/train_m1.py (development set only). Outputs: results/m1_diag_centred_s<S>_oof_predictions.csv, results/m1_diag_centred_s<S>_tuning.csv
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/diag_centred_canary.py --seed S > results/logs/train_m1_diag_centred_s<S>.txt
"""
import argparse, sys, pathlib
import numpy as np
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import M1_CENTRED_SEEDS
from diag_common import run_pipeline


def make_target(seed):
    def target(reg, fold, tr, S, y_true):
        y = y_true.copy(); dom = S.domain.values; rng = np.random.default_rng([seed, M1_REGIME_INDEX[reg], fold])        # a separate stream per regime and outer fold
        for d in np.unique(dom[tr]):
            idx = np.where(tr & (dom == d))[0]; c = y_true[idx] - y_true[idx].mean(); y[idx] = rng.permutation(c)
        return y
    return target


M1_REGIME_INDEX = {"A": 0, "B": 1, "C_primary": 2}

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--seed", type=int, required=True); a = ap.parse_args(); assert a.seed in M1_CENTRED_SEEDS
    run_pipeline(f"m1_diag_centred_s{a.seed}", make_target(a.seed))

"""POST-HOC DIAGNOSTIC 1 (plan section 6h): domain-mean target. Replace each training target by the mean target of its domain, computed from the training rows only, then run M1 as before.

What:    keeps all between-domain structure of the target and removes all within-domain structure. Same outer folds, regimes A, B, C primary, 1 model seed. Predictions are scored against
         the TRUE scores by src/eval_m1.py --tag m1_diag_domainmean. Does not change M1, the grid, the features or the 0.03 canary limit; the failed canary stays on record.
Inputs:  as src/train_m1.py (development set only). Outputs: results/m1_diag_domainmean_oof_predictions.csv, results/m1_diag_domainmean_tuning.csv
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/diag_domain_mean.py > results/logs/train_m1_diag_domainmean.txt
"""
import sys, pathlib
import numpy as np
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from diag_common import run_pipeline


def target(reg, fold, tr, S, y_true):
    y = y_true.copy(); dom = S.domain.values
    for d in np.unique(dom[tr]): m = tr & (dom == d); y[m] = y_true[m].mean()          # mean of the training rows of that domain only
    return y


if __name__ == "__main__":
    run_pipeline("m1_diag_domainmean", target)

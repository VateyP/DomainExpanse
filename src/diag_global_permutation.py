"""POST-HOC DIAGNOSTIC 2 (plan section 6h): global permutation of the target. Shuffle the target across ALL development variants once (seed S), then run M1 as before.

What:    destroys within-domain and between-domain structure of the target. Same outer folds, regimes A, B, C primary, 1 model seed. Predictions are scored against the TRUE scores
         by src/eval_m1.py. Without --seed it is the first-round run (seed M1_DIAG_SEED, tag m1_diag_globalperm); with --seed S it is a second-round run (tag m1_diag_globalperm_sS).
         Does not change M1, the grid, the features or the 0.03 canary limit; the failed canary stays on record.
Inputs:  as src/train_m1.py (development set only). Outputs: results/<tag>_oof_predictions.csv, results/<tag>_tuning.csv
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/diag_global_permutation.py [--seed S] > results/logs/train_<tag>.txt
"""
import argparse, sys, pathlib
import numpy as np
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import M1_DIAG_SEED
from diag_common import run_pipeline
_PERM = {}


def make_target(seed):
    def target(reg, fold, tr, S, y_true):
        if "y" not in _PERM:
            _PERM["y"] = np.random.default_rng(seed).permutation(y_true)           # one permutation, the same for every regime and fold
            print(f"global permutation: seed {seed}; share of rows whose target changed {np.mean(_PERM['y'] != y_true):.4f}", flush=True)
        return _PERM["y"]
    return target


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--seed", type=int, default=M1_DIAG_SEED); a = ap.parse_args()
    run_pipeline("m1_diag_globalperm" if a.seed == M1_DIAG_SEED else f"m1_diag_globalperm_s{a.seed}", make_target(a.seed))

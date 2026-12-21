"""Day 6, plan section 6i: centred canary on M2 (the canary of plan section 6h(b) applied to M2).

What:    in each outer training set each domain's training targets are centred by that domain's training-row mean and then shuffled within the domain among its training rows only (test rows never
         enter training labels); M2 (26 features, features_m2.csv) is run as in train_m2.py with 1 model seed, same outer folds, regimes A, B, C primary. The shuffle seed S is in
         config.M2_CENTRED_SEEDS (official) or M2_CENTRED_SEEDS_EXTRA (post-hoc, plan 6j). Predictions are scored against the TRUE scores by src/eval_m2.py. Limit (frozen in plan 6i): |mean over the 3 seeds of the mean per-domain rho| <= 0.03 in each regime.
         The original M1 canary stays FAILED; this is the mean-across-seeds limit introduced after that failure; it cannot detect a leak smaller than about the across-seed standard error.
Inputs:  as train_m2.py (development set only). Outputs: results/m2_diag_centred_s<S>_oof_predictions.csv, results/m2_diag_centred_s<S>_tuning.csv
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/diag_centred_canary_m2.py --seed S > results/logs/train_m2_diag_centred_s<S>.txt
"""
import argparse, sys, pathlib
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import M2_CENTRED_SEEDS, M2_CENTRED_SEEDS_EXTRA, M2_FEATURES
from diag_common import run_pipeline
from diag_centred_canary import make_target

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--seed", type=int, required=True); a = ap.parse_args(); assert a.seed in M2_CENTRED_SEEDS + M2_CENTRED_SEEDS_EXTRA     # the extra two seeds are the post-hoc check of plan section 6j
    run_pipeline(f"m2_diag_centred_s{a.seed}", make_target(a.seed), features_file="features_m2.csv", feats=M2_FEATURES)

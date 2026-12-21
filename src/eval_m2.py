"""Day 6: evaluate M2 out-of-fold predictions with exactly the code of src/eval_m1.py (same metric definitions, flags, fold-level table, leakage gap, tables beside the baselines), labelled M2.

What:    calls eval_m1.main() with --method M2, so the tables are the same as for M1 by construction (including the self-check that the metric code reproduces the logged B0 regime-A rho).
         With --canary the frozen single-seed pass rule of eval_m1 is applied (not used for M2; the M2 canary is the centred canary with the mean-over-3-seeds limit, plan section 6i).
Inputs:  results/<tag>_oof_predictions.csv (train_m2.py or diag_centred_canary_m2.py), baselines files as in eval_m1.py
Outputs: results/<tag>_metrics.csv, _per_domain.csv, _folds.csv, _seed_spread.csv, _leakage_gap.csv, _vs_baselines.csv, results/logs/eval_<tag>.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/eval_m2.py --tag m2
"""
import sys, pathlib
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
import eval_m1

if __name__ == "__main__":
    if "--method" not in sys.argv: sys.argv += ["--method", "M2"]
    eval_m1.main()

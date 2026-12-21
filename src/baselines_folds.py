"""Day 6: fold-level results for the baselines (RANDOM, B0, B1, B2, POS_MEAN), for the comparison table of plan section 6i. No new metric.

What:    the same per-domain Spearman rho (code of src/eval_m1.py, itself a copy of src/baseline_metrics.py) computed on the test rows of each outer fold, exactly as the fold-level table
         of src/eval_m1.py does for M1 (mean over the domains present in the fold). Predictions are those of src/baselines.py (the same code as the Day 4 baselines). Regimes A, B, C primary;
         POS_MEAN (training mean at the test positions, a diagnostic) in regime A only. Self-check: the whole-run per-domain rho of B0 in regime A equals the logged baselines_metrics.csv value.
Inputs:  data/processed/dev_splits.csv (hash-checked), results/baselines_metrics.csv; development scores via baselines.load() (development set only; the sealed file is unreadable)
Outputs: results/baselines_folds.csv, results/logs/baselines_folds.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/baselines_folds.py
"""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
from baselines import load, b0_predict, b1_predict, b2_predict, random_predict, posmean_predict, REGIMES
from eval_m1 import make_per_domain
import no_sealed; no_sealed.install()


def main():
    S = load(); per_domain = make_per_domain(S); rows = []
    logged = pd.read_csv(RESULTS / "baselines_metrics.csv").query("regime == 'A' and method == 'B0 pair mean' and subset == 'all'").rho_mean.iloc[0]
    b0A, _ = b0_predict(S, "fold_A"); chk = per_domain(b0A, pd.Series(np.ones(len(S), bool), index=S.index)).rho.mean(); assert abs(chk - logged) < 1e-12, (chk, logged); print(f"self-check: B0 regime A rho_mean {chk:+.12f} equals the logged value")
    for reg in M1_REGIMES:
        col = REGIMES[reg]; b0, _ = b0_predict(S, col)
        methods = {"RANDOM": random_predict(S), "B0 pair mean": b0, "B1 BLOSUM62": b1_predict(S), "B2 burial x dHyd": b2_predict(S)}
        if reg == "A": methods["POS_MEAN (A only; leak diagnostic)"] = posmean_predict(S, b0)
        for name, pred in methods.items():
            for f in range(N_FOLDS):
                m = pd.Series((S[col].values == f), index=S.index); d = per_domain(pred, m)
                rows.append(dict(regime=reg, method=name, outer_fold=f, domains=len(d), variants=int(m.sum()), rho_mean=d.rho.mean(), rho_sd=d.rho.std(ddof=1), rho_undefined=int(d.rho.isna().sum()), recall_mean=d.recall.mean()))
    T = pd.DataFrame(rows); T.to_csv(RESULTS / "baselines_folds.csv", index=False); pd.set_option("display.width", 200)
    print(T.groupby(["method", "regime"]).rho_mean.agg(["min", "max"]).round(4).to_string())


if __name__ == "__main__":
    out = []
    class Tee:
        def write(s, x): sys.__stdout__.write(x); out.append(x)
        def flush(s): sys.__stdout__.flush()
    sys.stdout = Tee()
    try: main()
    finally: sys.stdout = sys.__stdout__; (RESULTS / "logs" / "baselines_folds.txt").write_text("".join(out))

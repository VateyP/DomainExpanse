"""Report of the post-hoc diagnostics (plan section 6h): mean and standard deviation across domains of per-domain Spearman rho, all variants, for each diagnostic beside the failed canary and the real 1-seed M1.

What:    reads the per-domain evaluation tables written by src/eval_m1.py (scores against the TRUE dev scores). Adds the standard error of the mean over the 56 domains and the number of
         domains with rho > 0, for context only. No pass or fail rule, no new threshold; the 0.03 canary limit is shown as a reference value only.
Inputs:  results/m1_1seed_per_domain.csv, m1_canary_per_domain.csv, m1_diag_domainmean_per_domain.csv, m1_diag_globalperm_per_domain.csv
Outputs: results/m1_diagnostics_summary.csv, results/logs/diag_report.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/diag_report.py
"""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *

RUNS = [("real M1 (1 seed)", "m1_1seed"), ("failed canary: target shuffled within domain", "m1_canary"), ("diagnostic 1: domain-mean target", "m1_diag_domainmean"), ("diagnostic 2: global permutation", "m1_diag_globalperm")]


def main():
    rows = []
    for name, tag in RUNS:
        D = pd.read_csv(RESULTS / f"{tag}_per_domain.csv"); D = D[D.subset == "all"]
        for reg in M1_REGIMES:
            r = D[D.regime == reg].rho; n = int(r.notna().sum())
            rows.append(dict(run=name, tag=tag, regime=reg, domains=n, rho_mean=r.mean(), rho_sd=r.std(ddof=1), rho_median=r.median(), rho_se_of_mean=r.std(ddof=1) / np.sqrt(n), domains_rho_positive=int((r > 0).sum()), undefined=int(r.isna().sum())))
    T = pd.DataFrame(rows); T.to_csv(RESULTS / "m1_diagnostics_summary.csv", index=False)
    pd.set_option("display.width", 220); print("mean (sd across domains) of per-domain Spearman rho against the TRUE scores, all variants; [se of the mean]; domains with rho > 0 of 56")
    for name, tag in RUNS:
        t = T[T.run == name]; print(f"{name:48s} " + " | ".join(f"{r.regime}: {r.rho_mean:+.3f} ({r.rho_sd:.3f}) [{r.rho_se_of_mean:.3f}] {r.domains_rho_positive}/56" for r in t.itertuples()))
    print(f"\nreference only: the frozen canary limit is {M1_CANARY_MAX_ABS_RHO} (not applied to these diagnostics)")


if __name__ == "__main__":
    main()

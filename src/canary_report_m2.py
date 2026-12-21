"""Day 6: report of the M2 centred canary (plan section 6i): per seed the mean per-domain rho, then mean, sd and standard error across the 3 seeds, beside real M2 and the M1 centred canary.

What:    limit_met = |mean over seeds| <= M1_CANARY_MAX_ABS_RHO (0.03, unchanged), per regime, all variants. Plain statements are printed. The check cannot detect a leak smaller than about the
         across-seed standard error of the mean (se = sd / sqrt(3)). The original M1 canary (single seed) stays FAILED; the mean-across-seeds rule was introduced after that failure.
Inputs:  results/m2_diag_centred_s<S>_per_domain.csv (S in M2_CENTRED_SEEDS), results/m2_per_domain.csv, results/m1_diagnostics_round2.csv (reference)
Outputs: results/m2_centred_canary.csv, results/logs/canary_report_m2.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/canary_report_m2.py
"""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *


def per_regime(tag):
    D = pd.read_csv(RESULTS / f"{tag}_per_domain.csv"); D = D[D.subset == "all"]; return {r: D[D.regime == r].rho for r in M1_REGIMES}


def main():
    rows = []
    for s in M2_CENTRED_SEEDS:
        for reg, r in per_regime(f"m2_diag_centred_s{s}").items(): rows.append(dict(kind="per seed", seed=s, regime=reg, rho_mean=r.mean(), rho_sd_across_domains=r.std(ddof=1), domains_rho_positive=int((r > 0).sum()), domains=int(r.notna().sum())))
    P = pd.DataFrame(rows)
    for reg in M1_REGIMES:
        v = P[P.regime == reg].rho_mean; rows.append(dict(kind="across seeds", seeds=len(v), regime=reg, rho_mean=v.mean(), rho_sd_across_seeds=v.std(ddof=1), rho_se_mean=v.std(ddof=1) / np.sqrt(len(v)), rho_min=v.min(), rho_max=v.max(), limit_met=bool(abs(v.mean()) <= M1_CANARY_MAX_ABS_RHO)))
    for name, d in (("real M2 (3 seeds)", per_regime("m2")), ("real M1 (3 seeds)", per_regime("m1"))):
        for reg, r in d.items(): rows.append(dict(kind="reference", run=name, regime=reg, rho_mean=r.mean(), rho_sd_across_domains=r.std(ddof=1)))
    R2 = pd.read_csv(RESULTS / "m1_diagnostics_round2.csv"); R2 = R2[(R2.kind == "across seeds") & R2.run.str.startswith("(b)")]
    for r in R2.itertuples(): rows.append(dict(kind="reference", run="M1 centred canary (3 seeds, mean)", regime=r.regime, rho_mean=r.rho_mean, rho_sd_across_seeds=r.rho_sd_across_seeds))
    T = pd.DataFrame(rows); T.to_csv(RESULTS / "m2_centred_canary.csv", index=False)
    print("M2 centred canary, per seed: mean per-domain rho (all variants) | domains with rho > 0 of 56")
    for s in M2_CENTRED_SEEDS: print(f"  seed {s}: " + " | ".join(f"{r.regime} {r.rho_mean:+.3f} ({r.domains_rho_positive}/56)" for r in P[P.seed == s].itertuples()))
    print(f"\nmean over the 3 seeds, sd across seeds, standard error of the mean; limit {M1_CANARY_MAX_ABS_RHO} on the absolute mean:")
    for r in T[T.kind == "across seeds"].itertuples(): print(f"  {r.regime:10s} mean {r.rho_mean:+.4f}  sd {r.rho_sd_across_seeds:.4f}  se {r.rho_se_mean:.4f}  range [{r.rho_min:+.3f}, {r.rho_max:+.3f}]  limit: {'MET' if r.limit_met else 'NOT MET'}")
    print("\nPLAIN STATEMENT: this check cannot detect a leak smaller than about the across-seed standard error of the mean (above). The mean-across-seeds limit was introduced after the original M1 canary failed; the original M1 canary stays FAILED.")
    print("\nbeside:"); [print(f"  {r.run:36s} {r.regime:10s} {r.rho_mean:+.3f}") for r in T[T.kind == "reference"].itertuples()]


if __name__ == "__main__":
    out = []
    class Tee:
        def write(s, x): sys.__stdout__.write(x); out.append(x)
        def flush(s): sys.__stdout__.flush()
    sys.stdout = Tee()
    try: main()
    finally: sys.stdout = sys.__stdout__; (RESULTS / "logs" / "canary_report_m2.txt").write_text("".join(out))

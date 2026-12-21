"""Post-hoc 5-seed read of the M2 centred canary (plan section 6j(a)). The official result stays the 3-seed result of section 6i (src/canary_report_m2.py).

What:    per seed (the 3 official shuffle seeds and the 2 extra seeds 20261243, 20261244) the mean per-domain rho (all variants), then per regime the mean, sd across seeds and standard error of the
         mean over the 5 seeds, beside the 3-seed values. No new limit and no pass or fail rule. Applies the reading rule fixed in plan 6j(a) before the seeds were run:
           (i)  absolute 5-seed mean at most 0.03 in BOTH A and B  -> "within 0.03 on 5 seeds (post-hoc); the official 3-seed result is unchanged and still fails"; consistent with seed variation; a leak smaller than
                about the standard error is not excluded;
           (ii) absolute 5-seed mean above 0.03 in A or in B       -> "beyond 0.03 on 5 seeds (post-hoc)"; adds support to the failing status; says nothing about the cause.
         Regime C primary is reported but is not part of the rule.
Inputs:  results/m2_diag_centred_s<S>_per_domain.csv for the 5 seeds
Outputs: results/m2_centred_canary_5seed.csv, results/logs/canary_report_m2_5seed.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/canary_report_m2_5seed.py
"""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *

LIM = M1_CANARY_MAX_ABS_RHO


def main():
    seeds = M2_CENTRED_SEEDS + M2_CENTRED_SEEDS_EXTRA; rows = []
    for s in seeds:
        D = pd.read_csv(RESULTS / f"m2_diag_centred_s{s}_per_domain.csv"); D = D[D.subset == "all"]
        for reg in M1_REGIMES:
            r = D[D.regime == reg].rho; rows.append(dict(kind="per seed", seed=s, official=s in M2_CENTRED_SEEDS, regime=reg, rho_mean=r.mean(), domains_rho_positive=int((r > 0).sum()), domains=int(r.notna().sum())))
    P = pd.DataFrame(rows)
    for reg in M1_REGIMES:
        for name, ss in (("3 official seeds", M2_CENTRED_SEEDS), ("5 seeds (post-hoc)", seeds)):
            v = P[(P.regime == reg) & P.seed.isin(ss)].rho_mean; rows.append(dict(kind="across seeds", seeds_used=name, n_seeds=len(v), regime=reg, rho_mean=v.mean(), rho_sd_across_seeds=v.std(ddof=1), rho_se_mean=v.std(ddof=1) / np.sqrt(len(v)), rho_min=v.min(), rho_max=v.max(), within_0_03=bool(abs(v.mean()) <= LIM)))
    T = pd.DataFrame(rows); T.to_csv(RESULTS / "m2_centred_canary_5seed.csv", index=False)
    print("per seed: mean per-domain rho (all variants), domains with rho > 0 of 56   [* = extra post-hoc seed]")
    for s in seeds: print(f"  {s}{'' if s in M2_CENTRED_SEEDS else '*'}: " + " | ".join(f"{r.regime} {r.rho_mean:+.3f} ({r.domains_rho_positive}/56)" for r in P[P.seed == s].itertuples()))
    print(f"\nmean, sd across seeds, standard error of the mean (limit {LIM} on the absolute mean; no rule applies to C primary):")
    for r in T[T.kind == "across seeds"].itertuples(): print(f"  {r.regime:10s} {r.seeds_used:20s} mean {r.rho_mean:+.4f}  sd {r.rho_sd_across_seeds:.4f}  se {r.rho_se_mean:.4f}  range [{r.rho_min:+.3f}, {r.rho_max:+.3f}]  {'within' if r.within_0_03 else 'BEYOND'} {LIM}")
    f5 = T[(T.kind == "across seeds") & (T.seeds_used == "5 seeds (post-hoc)")].set_index("regime"); ok = bool(f5.loc["A", "within_0_03"] and f5.loc["B", "within_0_03"])
    print("\nREADING under the rule of plan 6j(a):")
    if ok: print("  (i) within 0.03 on 5 seeds (post-hoc) in A and B. The official 3-seed result is unchanged and still FAILS in A and B. Consistent with seed variation in the 3-seed result; a leak smaller than about the standard error is not excluded.")
    else:
        bad = [r for r in ("A", "B") if not f5.loc[r, "within_0_03"]]; print(f"  (ii) beyond 0.03 on 5 seeds (post-hoc) in {', '.join(bad)}. Adds support to the failing status of the official 3-seed result; says nothing about the cause.")
    print("  No new limit, no further seeds. The official result stays the 3-seed result.")
    pathlib.Path(RESULTS / "logs" / "canary_report_m2_5seed.txt").write_text("")      # replaced below by the Tee in __main__


if __name__ == "__main__":
    out = []
    class Tee:
        def write(s, x): sys.__stdout__.write(x); out.append(x)
        def flush(s): sys.__stdout__.flush()
    sys.stdout = Tee()
    try: main()
    finally: sys.stdout = sys.__stdout__; (RESULTS / "logs" / "canary_report_m2_5seed.txt").write_text("".join(out))

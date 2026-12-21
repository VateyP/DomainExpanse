"""Report of the second round of post-hoc diagnostics (plan section 6h): per-seed mean per-domain rho, then the mean and spread across seeds, beside the failed canary and the real 1-seed M1.

What:    (a) global permutation, 5 seeds (the first is the first-round run); (b) centred canary, 3 seeds. For each regime: rho_mean = mean over seeds of the mean per-domain rho (all variants);
         rho_sd_across_seeds = sd over seeds (ddof 1); rho_se_mean = that sd / sqrt(seeds); limit_met = |rho_mean| <= M1_CANARY_MAX_ABS_RHO (the frozen 0.03; applied as a reading to (a), as the stated limit to (b)). Plain statements are printed.
         Descriptive only: no decision. Scores come from the per-domain tables written by src/eval_m1.py (true dev scores).
Inputs:  results/<tag>_per_domain.csv for the tags below, m1_1seed, m1_canary
Outputs: results/m1_diagnostics_round2.csv (kind = per seed | across seeds | reference), results/logs/diag_report2.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/diag_report2.py
"""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *

GROUPS = [("(a) global permutation, 5 seeds", [("m1_diag_globalperm" if s == M1_DIAG_SEED else f"m1_diag_globalperm_s{s}", s) for s in M1_DIAG_PERM_SEEDS]),
          ("(b) centred canary, 3 seeds", [(f"m1_diag_centred_s{s}", s) for s in M1_CENTRED_SEEDS])]


def per_regime(tag):
    D = pd.read_csv(RESULTS / f"{tag}_per_domain.csv"); D = D[D.subset == "all"]; return {r: D[D.regime == r].rho for r in M1_REGIMES}


def main():
    rows = []
    for name, runs in GROUPS:
        for tag, seed in runs:
            for reg, r in per_regime(tag).items(): rows.append(dict(kind="per seed", run=name, tag=tag, seed=seed, regime=reg, domains=int(r.notna().sum()), rho_mean=r.mean(), rho_sd_across_domains=r.std(ddof=1), domains_rho_positive=int((r > 0).sum())))
        P = pd.DataFrame([x for x in rows if x["kind"] == "per seed" and x["run"] == name])
        for reg in M1_REGIMES:
            v = P[P.regime == reg].rho_mean; rows.append(dict(kind="across seeds", run=name, seeds=len(v), regime=reg, rho_mean=v.mean(), rho_sd_across_seeds=v.std(ddof=1), rho_se_mean=v.std(ddof=1) / np.sqrt(len(v)), rho_min=v.min(), rho_max=v.max(), limit_met=bool(abs(v.mean()) <= M1_CANARY_MAX_ABS_RHO)))
    for name, tag in (("failed canary (within-domain shuffle, 1 seed)", "m1_canary"), ("real M1 (1 seed)", "m1_1seed")):
        for reg, r in per_regime(tag).items(): rows.append(dict(kind="reference", run=name, tag=tag, regime=reg, rho_mean=r.mean(), rho_sd_across_domains=r.std(ddof=1)))
    T = pd.DataFrame(rows); T.to_csv(RESULTS / "m1_diagnostics_round2.csv", index=False); pd.set_option("display.width", 220)
    print("per seed: mean per-domain rho (all variants) | domains with rho > 0 of 56")
    for name, _ in GROUPS:
        for s in T[(T.kind == "per seed") & (T.run == name)].seed.unique():
            t = T[(T.kind == "per seed") & (T.run == name) & (T.seed == s)]; print(f"{name:34s} seed {int(s)}: " + " | ".join(f"{r.regime} {r.rho_mean:+.3f} ({r.domains_rho_positive}/56)" for r in t.itertuples()))
    print("\nmean over seeds and spread across seeds (sd), limit 0.03 on the mean over seeds:")
    for name, _ in GROUPS:
        t = T[(T.kind == "across seeds") & (T.run == name)]
        for r in t.itertuples(): print(f"{name:34s} {r.regime:10s} mean {r.rho_mean:+.4f}  sd across seeds {r.rho_sd_across_seeds:.4f}  se of the mean {r.rho_se_mean:.4f}  range [{r.rho_min:+.3f}, {r.rho_max:+.3f}]  limit {M1_CANARY_MAX_ABS_RHO}: {'MET' if r.limit_met else 'NOT MET'}")
    print("\nPLAIN STATEMENT: a mean-across-seeds check cannot detect a leak smaller than about the across-seed standard error of the mean (se = sd / sqrt(seeds)), shown above;")
    print("a single seed cannot detect one smaller than about the across-seed sd. A mean inside the 0.03 limit is therefore not evidence of no leak below that size.")
    print("The mean-across-seeds limit was introduced AFTER the original canary (single seed, within-domain shuffle) failed; the original canary stays FAILED.")
    print("\nbeside:"); [print(f"{r.run:48s} {r.regime:10s} {r.rho_mean:+.3f}") for r in T[T.kind == "reference"].itertuples()]


if __name__ == "__main__":
    out = []
    class Tee:
        def write(s, x): sys.__stdout__.write(x); out.append(x)
        def flush(s): sys.__stdout__.flush()
    sys.stdout = Tee()
    try: main()
    finally:
        sys.stdout = sys.__stdout__; (RESULTS / "logs" / "diag_report2.txt").write_text("".join(out))

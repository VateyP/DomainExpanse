"""Day 5: is the M1 ensemble uncertainty related to the error? Spearman correlation between the ensemble standard deviation and the absolute error. Plan section 6g.

What:    for each regime (A, B, C primary) and subset (all, unflagged): (a) pooled Spearman over all out-of-fold development variants; (b) the mean (and sd) over domains of the
         within-domain Spearman (this removes differences in difficulty between domains); (c) mean absolute error and mean standard deviation by decile of the standard deviation
         (pooled), so a monotone relation can be seen. Calibration of intervals is a later stretch and is not done. Development set only; no sealed access.
Inputs:  results/<tag>_oof_predictions.csv, true scores via baselines.load()
Outputs: results/<tag>_uncertainty.csv, results/<tag>_uncertainty_deciles.csv, results/logs/uncertainty_<tag>.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/uncertainty_m1.py --tag m1
"""
import argparse, sys, pathlib
import numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
from baselines import load
import no_sealed; no_sealed.install()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--tag", required=True); a = ap.parse_args()
    S = load(); P = pd.read_csv(RESULTS / f"{a.tag}_oof_predictions.csv"); rows, dec = [], []
    for reg in M1_REGIMES:
        R = P[P.regime == reg].set_index(["DMS_filename", "mutant"]).reindex(pd.MultiIndex.from_frame(S[["DMS_filename", "mutant"]])); assert R.pred.notna().all()
        err = np.abs(R.pred.values - S.score.values); sd = R["std"].values
        for sub, mask in (("all", np.ones(len(S), bool)), ("unflagged", ~S.near_limit.values)):
            pooled = spearmanr(sd[mask], err[mask])[0]; per = []
            for dom, idx in S[mask].groupby("domain").indices.items():
                ii = S[mask].index.values[idx]
                per.append(spearmanr(sd[ii], err[ii])[0] if np.ptp(sd[ii]) > 0 else np.nan)
            per = pd.Series(per)
            rows.append(dict(regime=reg, subset=sub, variants=int(mask.sum()), pooled_spearman=pooled, domains=len(per), domains_undefined=int(per.isna().sum()), per_domain_mean=per.mean(), per_domain_sd=per.std(ddof=1), per_domain_positive=int((per > 0).sum())))
            if sub == "all":
                q = pd.qcut(pd.Series(sd), 10, labels=False, duplicates="drop"); d = pd.DataFrame(dict(sd=sd, err=err, q=q)).groupby("q").agg(variants=("sd", "size"), mean_sd=("sd", "mean"), mean_abs_error=("err", "mean")).reset_index(); d.insert(0, "regime", reg); dec.append(d)
    T = pd.DataFrame(rows); T.to_csv(RESULTS / f"{a.tag}_uncertainty.csv", index=False); Dq = pd.concat(dec); Dq.to_csv(RESULTS / f"{a.tag}_uncertainty_deciles.csv", index=False)
    pd.set_option("display.width", 220); print(f"== {a.tag}: Spearman(ensemble sd, absolute error)"); print(T.round(4).to_string(index=False))
    print("\nmean absolute error by decile of the standard deviation (all variants; decile 0 = smallest sd):"); print(Dq.round(4).to_string(index=False))


if __name__ == "__main__":
    main()

"""Day 4: leakage gap (mean per-domain rho in regime A minus regime C primary) with a paired bootstrap over domains (N_BOOTSTRAP resamples, seed TIE_SEED).
Inputs: results/baselines_per_domain.csv and results/baselines_metrics.csv (written by baseline_metrics.py).
Outputs: results/baselines_leakage_gap.csv and a printed summary (log: results/logs/baseline_bootstrap.txt)."""
import sys, pathlib, numpy as np, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
import no_sealed; no_sealed.install()

def main():
    D = pd.read_csv(RESULTS / "baselines_per_domain.csv"); R = pd.read_csv(RESULTS / "baselines_metrics.csv")
    # leakage gap A - C primary with paired bootstrap over domains
    rng = np.random.default_rng(TIE_SEED); print(f"\n== leakage gap (mean rho in A minus mean rho in C primary), paired bootstrap over {D.domain.nunique()} domains ({N_BOOTSTRAP:,} resamples), subset = all / unflagged")
    gap_rows = []
    for m in ["RANDOM", "B0 pair mean", "B1 BLOSUM62", "B2 burial x dHyd"]:
        res = []
        for sub in ["all", "unflagged"]:
            a = D[(D.regime == "A") & (D.method == m) & (D.subset == sub)].set_index("domain").rho; c = D[(D.regime == "C_primary") & (D.method == m) & (D.subset == sub)].set_index("domain").rho
            diff = (a - c).dropna(); bs = [diff.values[rng.integers(0, len(diff), len(diff))].mean() for _ in range(N_BOOTSTRAP)]
            res.append(f"{diff.mean():+.4f} [{np.quantile(bs,.025):+.4f}, {np.quantile(bs,.975):+.4f}]"); gap_rows.append(dict(method=m, subset=sub, gap=diff.mean(), lo=np.quantile(bs, .025), hi=np.quantile(bs, .975)))
        print(f"{m:20s} all {res[0]} | unflagged {res[1]}")
    pd.DataFrame(gap_rows).to_csv(RESULTS / "baselines_leakage_gap.csv", index=False)
    pm = R[(R.method.str.startswith("POS_MEAN")) & (R.subset == "all")].iloc[0]; b0a = R[(R.regime == "A") & (R.method == "B0 pair mean") & (R.subset == "all")].iloc[0]
    print(f"\nregime A diagnostic: POS_MEAN rho {pm.rho_mean:+.3f} vs B0 {b0a.rho_mean:+.3f} (position information from the same domain is available only in A)")

if __name__ == "__main__":
    main()

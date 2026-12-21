"""Day 4: leakage comparison figure for the baselines (mean per-domain Spearman rho and top-10% recall by regime; whiskers = +/- 1 sd across domains; all variants).
Inputs: results/baselines_metrics.csv and results/baselines_per_domain.csv (written by baseline_metrics.py).
Outputs: results/figures/baselines_leakage.png (log: results/logs/baseline_figure.txt)."""
import sys, pathlib, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *
import no_sealed; no_sealed.install()

def main():
    R = pd.read_csv(RESULTS / "baselines_metrics.csv"); D = pd.read_csv(RESULTS / "baselines_per_domain.csv")
    COL = {"RANDOM": "#8a8a8a", "B0 pair mean": "#257de0", "B1 BLOSUM62": "#f47230", "B2 burial x dHyd": "#00b894", "POS_MEAN (A only; leak diagnostic)": "#ee7fac"}
    MK = {"RANDOM": "x", "B0 pair mean": "o", "B1 BLOSUM62": "s", "B2 burial x dHyd": "^", "POS_MEAN (A only; leak diagnostic)": "D"}
    xs = {"A": 0, "B": 1, "C_primary": 2, "C_whole": 3.6, "C_30": 4.6}; lab = {"A": "A\nrandom\nvariants", "B": "B\nheld-out\npositions", "C_primary": "C primary\nheld-out label\ngroups", "C_whole": "C-whole\n(sensitivity)", "C_30": "C-30\n(sensitivity)"}
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 5.2), dpi=150)
    for ax, (mc, sc, ttl) in zip(axs, [("rho_mean", "rho_sd", "Per-domain Spearman rho"), ("recall_mean", "recall_sd", f"Top-{TOPK_FRAC:.0%} recall (chance about {TOPK_FRAC:.2f})")]):
        t = R[R.subset == "all"]; names = list(COL)
        for j, m in enumerate(names):
            tm = t[t.method == m]; off = (j - 2) * 0.13
            ax.errorbar([xs[r] + off for r in tm.regime], tm[mc], yerr=tm[sc], fmt=MK[m], color=COL[m], ecolor=COL[m], elinewidth=1, capsize=0, ms=6.5, mec="white", mew=0.8, label=m, alpha=.95)
        ax.axhline(0 if mc == "rho_mean" else TOPK_FRAC, color="#bbbbbb", lw=.8, zorder=0); ax.axvline(2.8, color="#dddddd", lw=.8, ls=":")
        ax.set_xticks(list(xs.values())); ax.set_xticklabels([lab[r] for r in xs], fontsize=8.5); ax.set_title(ttl, fontsize=11, loc="left"); ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", color="#eeeeee", lw=.6)
    axs[0].legend(frameon=False, fontsize=8.5, loc="upper right"); axs[0].set_ylabel(f"mean across {D.domain.nunique()} domains; whiskers = +/- 1 sd across domains", fontsize=8.5)
    fig.suptitle("Baselines under three leakage regimes (all variants; no trained model; out-of-fold). POS_MEAN exists only where position information leaks (A).", fontsize=10, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.95)); (RESULTS / "figures").mkdir(exist_ok=True); fig.savefig(RESULTS / "figures" / "baselines_leakage.png"); print("\nfigure: results/figures/baselines_leakage.png")

if __name__ == "__main__":
    main()

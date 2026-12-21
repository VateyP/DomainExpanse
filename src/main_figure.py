"""Day 13 step 1: the main figure. Scores of the baselines, M1 and M2 on the development domains under the three ways of splitting the data (regimes A, B, C), read from saved results; nothing is refitted or rescored.

WHAT: two panels (mean per-domain Spearman rho; top-10% recall), one point per method and regime, lines join a method across A, B, C. All variants, out-of-fold, regime C = the primary rule (C_primary).
      The sensitivity versions of C, the position-mean leak diagnostic and the held-out test set scored once are not drawn. The random baseline is the chance line, not a method.
Inputs:  results/baselines_metrics.csv, m1_metrics.csv, m2_metrics.csv.
Outputs: results/figures/main_leakage.png, results/figures/main_leakage_values.csv (every plotted number), results/logs/main_figure.txt.
Usage:   python -I src/main_figure.py"""
import argparse, pathlib, sys
import pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import RESULTS, TOPK_FRAC
import no_sealed; no_sealed.install()

REGIMES = {"A": "A\nrandom variants\nheld out", "B": "B\nwhole positions\nheld out", "C_primary": "C\nwhole domain bundles\nheld out"}
# saved method name -> (label in the figure, colour, marker, sideways offset). Colours run from blue (lowest-scoring baseline) through purple to red (best model), a blue, indigo, purple, plum and red ramp picked by the owner from the project logo; each method also has its own marker shape, so colour is never the only cue.
METHODS = {"B1 BLOSUM62": ("B1: amino-acid similarity", "#4a8ae8", "s", -0.12), "B2 burial x dHyd": ("B2: burial × hydrophobicity", "#3a2fb4", "^", -0.06),
           "B0 pair mean": ("B0: average for this swap", "#9060d6", "D", 0.0), "M1": ("M1: structure features", "#b82a96", "o", 0.06), "M2": ("M2: M1 + ESM-2", "#cc4a3c", "o", 0.12)}
PANELS = [("rho_mean", "rho_sd", "Rank agreement (Spearman rho)", 0.0), ("recall_mean", "recall_sd", f"Share of the best {TOPK_FRAC:.0%} found (top-{TOPK_FRAC:.0%} recall)", TOPK_FRAC)]

SUBS = {"rho_mean": "How well each method ranks mutations (0 = chance)", "recall_mean": "How many of the top 10% of mutations are found (0.10 = chance)"}   # short subheading above each chart

def load():
    R = pd.concat([pd.read_csv(RESULTS / f) for f in ("baselines_metrics.csv", "m1_metrics.csv", "m2_metrics.csv")], ignore_index=True)
    R = R[(R.subset == "all") & R.regime.isin(list(REGIMES)) & R.method.isin(list(METHODS))]
    assert len(R) == len(METHODS) * len(REGIMES) and not R.duplicated(["method", "regime"]).any(), "expected one saved row for every method and regime"
    assert R.domains.nunique() == 1 and (R.rho_undefined == 0).all(), "methods were not scored on the same domains, or a rho is undefined"
    return R

def main():
    argparse.ArgumentParser(description=__doc__.split("\n")[0]).parse_args()
    R = load(); n = int(R.domains.iloc[0]); (RESULTS / "figures").mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 10, "text.color": "#222222", "axes.labelcolor": "#222222", "xtick.color": "#222222", "ytick.color": "#555555"})
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 6.2), dpi=160)
    for ax, (mc, sc, title, chance) in zip(axs, PANELS):
        for m, (label, col, marker, off) in METHODS.items():
            t = R[R.method == m].set_index("regime").loc[list(REGIMES)]; x = [i + off for i in range(len(REGIMES))]; model = m in ("M1", "M2")
            ax.errorbar(x, t[mc], yerr=t[sc], fmt="none", ecolor=col, elinewidth=1, alpha=0.45, zorder=2)
            ax.plot(x, t[mc], marker=marker, color=col, lw=2 if model else 1.2, ms=8 if model else 6.5, mec="white", mew=1, label=label, zorder=4 if model else 3)
            if model:                                                                    # values written beside the two trained models only
                for k, (xi, v) in enumerate(zip(x, t[mc])): ax.annotate(f"{v:.2f}", (xi, v), xytext=(7, 4) if m == "M2" else ((-28, -9) if k == 0 else (7, -10)), textcoords="offset points", fontsize=8.5, zorder=5)
        ax.axhline(chance, color="#999999", lw=1, ls="--", zorder=1); ax.annotate("chance", (2.43, chance), xytext=(0, 3), textcoords="offset points", ha="right", fontsize=8.5, color="#555555")
        ax.set_xlim(-0.35, 2.45); ax.set_xticks(range(len(REGIMES))); ax.set_xticklabels(REGIMES.values(), fontsize=9); ax.set_ylabel(title, fontsize=10, labelpad=8); ax.set_title(SUBS[mc], fontsize=10, color="#444444", pad=10)
        ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", color="#eeeeee", lw=0.8); ax.set_axisbelow(True)
    fig.suptitle(f"Predictive Performance On {n} Development Domains Under Three Regimes Of Data Splitting", fontsize=15, x=0.5, ha="center", y=0.985)
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(0.5, 0.945), ncol=5, frameon=False, fontsize=9.5)
    fig.text(0.012, 0.015, "Higher is better in both charts. Points: mean across domains. Vertical bars: ± 1 standard deviation across domains (spread between domains, not a confidence interval). All variants, out-of-fold predictions.\n"
             "ESM-2 may have been pretrained on these proteins or close relatives.",
             fontsize=8.5, color="#444444", ha="left")
    fig.tight_layout(rect=(0, 0.075, 1, 0.915)); fig.savefig(RESULTS / "figures" / "main_leakage.png")
    out = R[["method", "regime", "domains", "rho_mean", "rho_sd", "recall_mean", "recall_sd"]].sort_values(["method", "regime"]); out.to_csv(RESULTS / "figures" / "main_leakage_values.csv", index=False)
    text = out.to_string(index=False, float_format=lambda v: f"{v:.4f}") + "\n\nfigure: results/figures/main_leakage.png\nplotted numbers: results/figures/main_leakage_values.csv\n"
    print(text); (RESULTS / "logs" / "main_figure.txt").write_text(text)

if __name__ == "__main__":
    main()

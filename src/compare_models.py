"""Day 6: one comparison table of the models, written from saved result files only (plan section 6i). No new metric; no number from any other paper.

What:    one row per model: RANDOM, B0, B1, B2, POS_MEAN, M1, M2. For each of regimes A, B and C primary (all variants): the mean per-domain Spearman rho and its sd across the 56 domains
         (results/baselines_metrics.csv, m1_metrics.csv, m2_metrics.csv), the leakage gap A minus C primary with its paired-bootstrap interval (baselines_leakage_gap.csv, m1_leakage_gap.csv,
         m2_leakage_gap.csv), and the range (min, max) of the fold-level mean per-domain rho over the 5 outer folds (baselines_folds.csv, m1_folds.csv, m2_folds.csv).
         fold_rho_plain_mean_<regime> (added 2026-12-13) is the plain mean of the five fold values. NOTE: the rho_mean column is the per-domain rho on ALL out-of-fold rows of each domain; the fold range is of
         per-domain rho on the rows of ONE outer fold. They are different estimators, so rho_mean need not lie inside the fold range (M2, regime B does not; see src/check_fold_ranges.py).
         The column `mark` flags POS_MEAN as a diagnostic that uses the training mean at the test positions (regime A only; no leakage gap) and M2 with the ESM-2 pretraining-overlap limit.
         Unflagged-variant results are in each model's own tables and are not repeated here.
Inputs:  the files named above (all written by src/baseline_metrics.py, src/baselines_folds.py, src/eval_m1.py, src/eval_m2.py)
Outputs: results/model_comparison.csv, results/logs/compare_models.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/compare_models.py
"""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *

MODELS = [("RANDOM", "RANDOM"), ("B0", "B0 pair mean"), ("B1", "B1 BLOSUM62"), ("B2", "B2 burial x dHyd"), ("POS_MEAN", "POS_MEAN (A only; leak diagnostic)"), ("M1", "M1"), ("M2", "M2")]
MARK = {"POS_MEAN": "DIAGNOSTIC, not a prediction method: uses the training mean of the other variants at the test positions (regime A only; no leakage gap).",
        "M2": "ESM-2 PRETRAINING-OVERLAP LIMIT: ESM-2 was pretrained on sequence-clustered UniProt (UniRef50); these domains or their homologs are likely in or close to its pretraining data, which regime C does not control; "
              "an M2 gain in C primary cannot be read as generalisation to unseen families. Overlap not measured."}


def main():
    BM = pd.read_csv(RESULTS / "baselines_metrics.csv"); BG = pd.read_csv(RESULTS / "baselines_leakage_gap.csv"); BF = pd.read_csv(RESULTS / "baselines_folds.csv")
    M = {m: pd.read_csv(RESULTS / f"{m.lower()}_metrics.csv") for m in ("M1", "M2")}; G = {m: pd.read_csv(RESULTS / f"{m.lower()}_leakage_gap.csv") for m in ("M1", "M2")}; Fo = {m: pd.read_csv(RESULTS / f"{m.lower()}_folds.csv") for m in ("M1", "M2")}
    rows = []
    for label, key in MODELS:
        met = (M[label] if label in M else BM[BM.method == key]); met = met[met.subset == "all"]
        gp = (G[label] if label in G else BG[BG.method == key]); gp = gp[gp.subset == "all"]; fo = (Fo[label] if label in Fo else BF[BF.method == key])
        r = dict(model=label)
        for reg in M1_REGIMES:
            m = met[met.regime == reg]; f = fo[fo.regime == reg]
            r[f"rho_mean_{reg}"] = m.rho_mean.iloc[0] if len(m) else np.nan; r[f"rho_sd_across_domains_{reg}"] = m.rho_sd.iloc[0] if len(m) else np.nan
            r[f"fold_rho_min_{reg}"] = f.rho_mean.min() if len(f) else np.nan; r[f"fold_rho_max_{reg}"] = f.rho_mean.max() if len(f) else np.nan; r[f"fold_rho_plain_mean_{reg}"] = f.rho_mean.mean() if len(f) else np.nan
        r["leakage_gap_A_minus_C_primary"] = gp.gap.iloc[0] if len(gp) else np.nan; r["gap_ci_lo"] = gp.lo.iloc[0] if len(gp) else np.nan; r["gap_ci_hi"] = gp.hi.iloc[0] if len(gp) else np.nan
        r["domains"] = int(met.domains.iloc[0]); r["subset"] = "all variants"; r["mark"] = MARK.get(label, ""); rows.append(r)
    T = pd.DataFrame(rows); T.to_csv(RESULTS / "model_comparison.csv", index=False); pd.set_option("display.width", 250)
    out = ["mean per-domain Spearman rho on all out-of-fold rows (sd across the 56 domains) [range of the fold-level mean over the 5 outer folds; a different estimator, so the first number need not lie inside it]; leakage gap A minus C primary; all variants", ""]
    for r in T.itertuples():
        cells = []
        for reg in M1_REGIMES:
            m, sd, lo, hi = (getattr(r, f"rho_mean_{reg}"), getattr(r, f"rho_sd_across_domains_{reg}"), getattr(r, f"fold_rho_min_{reg}"), getattr(r, f"fold_rho_max_{reg}"))
            cells.append("-" if np.isnan(m) else f"{m:+.3f} ({sd:.3f}) [{lo:+.3f}, {hi:+.3f}]")
        gap = "-" if np.isnan(r.leakage_gap_A_minus_C_primary) else f"{r.leakage_gap_A_minus_C_primary:+.3f} [{r.gap_ci_lo:+.3f}, {r.gap_ci_hi:+.3f}]"
        out.append(f"{r.model:9s} A {cells[0]:34s} B {cells[1]:34s} C {cells[2]:34s} gap {gap}")
    out += ["", "marks:"] + [f"  {m}: {t}" for m, t in MARK.items()]
    txt = "\n".join(out); print(txt); (RESULTS / "logs" / "compare_models.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main()

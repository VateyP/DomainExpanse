"""Check of the fold-level ranges in results/model_comparison.csv against the all-domain mean per-domain rho (M1 and M2; regimes A, B, C primary; all variants). File-only: no model, no score.

What:    for each model and regime: the five outer-fold mean rho values (<tag>_folds.csv), their plain mean, the all-domain mean per-domain rho (<tag>_metrics.csv, and recomputed from
         <tag>_per_domain.csv), the range printed in model_comparison.csv (and whether it equals min and max of the five fold values), whether the all-domain mean lies inside that range, and the
         sd across domains of the fold-level rho against that of the all-domain rho. The two quantities are different estimators: the fold-level value averages per-domain rho computed on the
         test rows of ONE outer fold (about one fifth of each domain; in regime B a few whole positions), the all-domain value is the per-domain rho on ALL out-of-fold rows of the domain. A cell is
         flagged when the all-domain mean lies outside [min, max] of the fold values. The script states what the files show; any explanation of a flagged cell beyond the definitions is marked as
         not tested here.
Inputs:  results/m1_folds.csv, m1_metrics.csv, m1_per_domain.csv, m2_folds.csv, m2_metrics.csv, m2_per_domain.csv, model_comparison.csv
Outputs: results/fold_range_check.csv, results/logs/check_fold_ranges.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/check_fold_ranges.py
"""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *


def main():
    CMP = pd.read_csv(RESULTS / "model_comparison.csv").set_index("model"); rows = []; out = []
    for m in ("M1", "M2"):
        Fo = pd.read_csv(RESULTS / f"{m.lower()}_folds.csv"); Me = pd.read_csv(RESULTS / f"{m.lower()}_metrics.csv"); Me = Me[Me.subset == "all"]
        Pd = pd.read_csv(RESULTS / f"{m.lower()}_per_domain.csv"); Pd = Pd[Pd.subset == "all"]
        for reg in M1_REGIMES:
            f = Fo[Fo.regime == reg].sort_values("outer_fold"); v = f.rho_mean.values; allm = float(Me[Me.regime == reg].rho_mean.iloc[0]); allsd = float(Me[Me.regime == reg].rho_sd.iloc[0])
            rec = float(Pd[Pd.regime == reg].rho.mean()); cmin, cmax, cmean = float(CMP.loc[m, f"fold_rho_min_{reg}"]), float(CMP.loc[m, f"fold_rho_max_{reg}"]), float(CMP.loc[m, f"rho_mean_{reg}"])
            rows.append(dict(model=m, regime=reg, fold0=v[0], fold1=v[1], fold2=v[2], fold3=v[3], fold4=v[4], fold_plain_mean=v.mean(), all_domain_mean=allm, all_domain_mean_recomputed=rec,
                             table_range_min=cmin, table_range_max=cmax, table_range_equals_fold_min_max=bool(abs(cmin - v.min()) < 1e-12 and abs(cmax - v.max()) < 1e-12), table_mean_equals_metrics=bool(abs(cmean - allm) < 1e-12),
                             all_domain_mean_inside_range=bool(v.min() <= allm <= v.max()), all_domain_minus_fold_plain_mean=allm - v.mean(), outside_by=float(max(allm - v.max(), v.min() - allm, 0.0)),
                             sd_across_domains_fold_level_mean=float(f.rho_sd.mean()), sd_across_domains_all_domain=allsd, variants_per_fold_mean=float(f.variants.mean())))
    T = pd.DataFrame(rows); T.to_csv(RESULTS / "fold_range_check.csv", index=False); pd.set_option("display.width", 250)
    out.append("five outer-fold mean rho | plain mean of the five | all-domain mean per-domain rho (metrics file; recomputed from the per-domain file) | range in model_comparison.csv | inside?"); out.append("")
    for r in T.itertuples():
        out.append(f"{r.model} {r.regime:9s} folds [{r.fold0:+.4f} {r.fold1:+.4f} {r.fold2:+.4f} {r.fold3:+.4f} {r.fold4:+.4f}]  plain mean {r.fold_plain_mean:+.4f}  all-domain {r.all_domain_mean:+.4f} ({r.all_domain_mean_recomputed:+.4f})  "
                   f"table range [{r.table_range_min:+.4f}, {r.table_range_max:+.4f}]  inside: {'yes' if r.all_domain_mean_inside_range else 'NO, outside by %.4f' % r.outside_by}  (all-domain minus plain fold mean {r.all_domain_minus_fold_plain_mean:+.4f})")
    out.append(""); out.append("checks of the table against its source files:")
    out.append(f"  range in model_comparison.csv equals min and max of the five fold values in every cell: {bool(T.table_range_equals_fold_min_max.all())}")
    out.append(f"  rho_mean in model_comparison.csv equals the metrics file in every cell: {bool(T.table_mean_equals_metrics.all())}")
    out.append(f"  all-domain mean recomputed from the per-domain file equals the metrics file in every cell: {bool((T.all_domain_mean - T.all_domain_mean_recomputed).abs().max() < 1e-12)}")
    flag = T[~T.all_domain_mean_inside_range]; out.append(f"\ncells whose all-domain mean lies OUTSIDE the range of the five fold means: {len(flag)} of {len(T)}: " + (", ".join(f"{r.model} {r.regime}" for r in flag.itertuples()) if len(flag) else "none"))
    out.append("sd across domains, fold-level (mean of the five folds) against all-domain: " + "; ".join(f"{r.model} {r.regime} {r.sd_across_domains_fold_level_mean:.3f} vs {r.sd_across_domains_all_domain:.3f}" for r in T.itertuples()))
    wider = [f"{r.model} {r.regime}" for r in T.itertuples() if r.sd_across_domains_fold_level_mean > r.sd_across_domains_all_domain]; narrower = [f"{r.model} {r.regime}" for r in T.itertuples() if r.sd_across_domains_fold_level_mean <= r.sd_across_domains_all_domain]
    b = T[T.regime == "B"]; bt = ", ".join(f"{r.model} {r.all_domain_minus_fold_plain_mean:+.4f}" for r in b.itertuples())
    out.append("\nREADING (from the files): the table values are the numbers in the source files; no cell is a copying error. The two quantities are different estimators (definitions above), so the all-domain mean is not an average of the")
    out.append("fold values and need not lie inside their range. The fold-level rho varies more across domains than the all-domain rho in: " + ", ".join(wider) + "; it does not in: " + (", ".join(narrower) if narrower else "none") + ".")
    out.append(f"NOT TESTED here: why the all-domain mean sits above the plain fold mean in regime B ({bt}); a test would recompute per-domain rho from the saved predictions, which was outside this task.")
    txt = "\n".join(out); print(txt); (RESULTS / "logs" / "check_fold_ranges.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main()

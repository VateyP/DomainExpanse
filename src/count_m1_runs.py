"""Count every outer-fold M1 run made so far, counted from the saved result files (not from memory).

What:    for each tag with a `<tag>_tuning.csv` and `<tag>_oof_predictions.csv`: outer-fold runs (distinct regime x outer fold in the tuning table; 5 folds x 3 regimes = 15 per
         pipeline run), tuning fits (rows of the tuning table x 4 inner folds), model seeds (pred_s* columns), member fits (10 per seed per outer fold), and the group:
         "real M1" (true target), "original canary" (the frozen canary, FAILED), "post-hoc diagnostic" (plan section 6h), "real M2" and "M2 centred canary" (plan section 6i; counted apart from M1 and from the M1 diagnostics). Totals are given per group, diagnostics separately.
         An outer-fold run is one (regime, outer fold) training of the whole pipeline: inner-fold tuning, then the bootstrap members (for every model seed) and the out-of-fold prediction.
Inputs:  results/*_tuning.csv, results/*_oof_predictions.csv
Outputs: results/m1_run_counts.csv, results/logs/count_m1_runs.txt
Run:     /opt/anaconda3/envs/domainexpanse/bin/python -I src/count_m1_runs.py
"""
import sys, pathlib
import pandas as pd
sys.path.insert(0, pathlib.Path(__file__).parent.as_posix())
from config import *

TAGS = [("m1_1seed", "real M1"), ("m1", "real M1"), ("m1_canary", "original canary (FAILED)"), ("m1_diag_domainmean", "post-hoc diagnostic"), ("m1_diag_globalperm", "post-hoc diagnostic")] \
    + [(f"m1_diag_globalperm_s{s}", "post-hoc diagnostic") for s in M1_DIAG_PERM_SEEDS[1:]] + [(f"m1_diag_centred_s{s}", "post-hoc diagnostic") for s in M1_CENTRED_SEEDS] \
    + [("m2", "real M2")] + [(f"m2_diag_centred_s{s}", "M2 centred canary") for s in M2_CENTRED_SEEDS] \
    + [(f"m2_diag_centred_s{s}", "M2 centred canary, post-hoc extra seeds (6j)") for s in M2_CENTRED_SEEDS_EXTRA]


def main():
    rows = []
    for tag, grp in TAGS:
        tp, op = RESULTS / f"{tag}_tuning.csv", RESULTS / f"{tag}_oof_predictions.csv"
        if not (tp.exists() and op.exists()): print(f"{tag}: not present (not run)"); continue
        T = pd.read_csv(tp); O = pd.read_csv(op, nrows=5); n_out = T[["regime", "outer_fold"]].drop_duplicates().shape[0]
        seeds = sum(c.startswith("pred_s") for c in O.columns); rows.append(dict(group=grp, tag=tag, outer_fold_runs=n_out, model_seeds=seeds, tuning_fits=len(T) * 4, member_fits=n_out * seeds * M1_N_MEMBERS))
    C = pd.DataFrame(rows); C.to_csv(RESULTS / "m1_run_counts.csv", index=False); pd.set_option("display.width", 200)
    out = [C.to_string(index=False), "", "totals by group (outer-fold runs | tuning fits | member fits):"]
    for g, t in C.groupby("group", sort=False): out.append(f"  {g:28s} {t.outer_fold_runs.sum():4d} outer-fold runs in {len(t)} pipeline runs | {t.tuning_fits.sum():5d} | {t.member_fits.sum():5d}")
    g = lambda n: int(C[C.group == n].outer_fold_runs.sum())
    out.append(f"\nM1 (real {g('real M1')} + original canary {g('original canary (FAILED)')}) = {g('real M1') + g('original canary (FAILED)')}; M1 post-hoc diagnostics counted separately: {g('post-hoc diagnostic')}; M2 (real {g('real M2')}); M2 centred canary counted separately: {g('M2 centred canary')} (+ {g('M2 centred canary, post-hoc extra seeds (6j)')} post-hoc extra seeds); all: {int(C.outer_fold_runs.sum())}")
    txt = "\n".join(out); print(txt); (RESULTS / "logs" / "count_m1_runs.txt").write_text(txt + "\n")


if __name__ == "__main__":
    main()

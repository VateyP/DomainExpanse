"""Day 7 report: tables S1, S2 and S3 exactly as plan section 6k(c) specifies, plus the facts that go with them. Formatting only: no new metric, no interpretation, no comparison with development scores, no leakage gap.
What:    reads results/final_eval_summary.csv and results/final_eval_sealed.csv (the single scoring run), results/sealed_bundles.csv (bundle membership, written at sealing time from identifiers only),
         results/sealed_summary.csv (counts) and results/final_eval_runs.log; refuses to run unless the log holds a DONE line. Does not open the sealed identifier file.
Inputs:  results/final_eval_summary.csv, results/final_eval_sealed.csv, results/sealed_bundles.csv, results/sealed_summary.csv, results/final_eval_runs.log.
Outputs: results/sealed_report.md (tables S1, S2, S3 and facts); the same text on the screen."""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import no_sealed; no_sealed.install()

BETA = "SAV1_MOUSE"
def f(x, d=3, plus=True): return "n/a" if pd.isna(x) else (f"{x:+.{d}f}" if plus else f"{x:.{d}f}")

def main():
    log = (ROOT / "results/final_eval_runs.log").read_text(); assert " DONE " in log, "no DONE line: the sealed scoring has not completed"
    R = pd.read_csv(ROOT / "results/final_eval_summary.csv"); D = pd.read_csv(ROOT / "results/final_eval_sealed.csv")
    B = pd.read_csv(ROOT / "results/sealed_bundles.csv"); Z = pd.read_csv(ROOT / "results/sealed_summary.csv").set_index("regime")
    out = []; w = out.append
    w("## Facts that go with every sealed table")
    w(f"- {int(Z.loc['total sealed', 'variants']):,} of the 65,887 variants ({Z.loc['total sealed', 'share_of_all'] * 100:.1f}%) are sealed. Sealed A: {int(Z.loc['A', 'variants']):,} variants in {int(Z.loc['A', 'domains'])} domains (about 36 per domain; {Z.loc['A', 'share_of_all'] * 100:.1f}% of all variants). Sealed B: {int(Z.loc['B', 'variants']):,} variants in {int(Z.loc['B', 'domains'])} domains, whole (domain, position) groups ({Z.loc['B', 'share_of_all'] * 100:.1f}%). Both are in domains that are also in the development set.")
    w(f"- Sealed C: {int(Z.loc['C', 'variants']):,} variants in {int(Z.loc['C', 'domains'])} domains ({Z.loc['C', 'share_of_all'] * 100:.1f}%), none of them in the development set, in four whole bundles (" + "; ".join(f"bundle {r.bundle}: {r.members}" for r in B.itertuples()) + "). It is ONE seeded draw (`SEAL_SEED` 20261216, rule of plan 6f), so the sampling uncertainty of its mean cannot be estimated and no interval is computed. It contains ONE Mainly Beta domain (SAV1_MOUSE), so it says almost nothing about beta-class domains.")
    w("- Each sealed variant is scored with the prediction column of its own regime. Both models were fitted once on the full development set and scored once (`results/final_eval_runs.log`); nothing was refitted, retuned, chosen or dropped after a score. Baselines were not scored on the sealed set. The mean is over domains of the per-domain Spearman rho (all-domain estimator, plan 6k(a)); recall is top-10% recall. No leakage gap is computed on the sealed set (A and C use different domains).")
    w("- Canary status. **M1:** the original single-seed canary FAILED (A +0.072, B +0.122, C primary +0.119 against 0.03); the centred canary met the limit in all three regimes over 3 seeds (A -0.006, B -0.017, C primary -0.004). **M2:** the centred canary did NOT meet the limit in A (-0.031) and B (-0.040) over 3 seeds and met it in C primary (+0.012); the post-hoc 5-seed read (A -0.009, B -0.028, C primary +0.007) does not replace the official 3-seed result. **M2 ESM-2 pretraining-overlap limit:** ESM-2 was pretrained on sequence-clustered UniProt, which probably contains these domains or close homologs; regime C does not control that overlap, and the overlap was not measured.")
    w("")
    w("## Table S1: headline (mean per-domain Spearman rho (sd across domains) | mean top-10% recall | domains, variants, domains with undefined rho)")
    w("The 'development cross-validation' reference columns that plan 6k(c) lists beside S1 are NOT shown here, because the instruction for this report says no comparison with development scores; they remain in `results/model_comparison.csv`.")
    w("")
    w("| model | subset | sealed A | sealed B | sealed C |"); w("|---|---|---|---|---|")
    for m in ("M1", "M2"):
        for s, lab in (("all", "all variants"), ("unflagged", "unflagged only")):
            cells = []
            for reg in ("A", "B", "C"):
                r = R[(R.model == m) & (R["subset"] == s) & (R.regime == reg)].iloc[0]
                cells.append(f"{f(r.rho_mean)} ({r.rho_sd:.3f}) \\| {r.recall_mean:.3f} \\| {int(r.domains)} dom., {int(r.variants):,} var., {int(r.rho_undefined)} undef.")
            w(f"| {m}{' (ESM-2 pretraining-overlap limit)' if m == 'M2' else ''} | {lab} | " + " | ".join(cells) + " |")
    w("")
    w("## Table S2: sealed C per domain (all variants; M1 and M2 each scored once)")
    w("")
    w("| domain | bundle | variants | M1 rho | M1 recall | M2 rho | M2 recall |"); w("|---|---|---|---|---|---|---|")
    bun = {d: r.bundle for r in B.itertuples() for d in r.members.split()}
    C = D[(D.regime == "C") & (D["subset"] == "all")]
    for dom in sorted(C.domain.unique(), key=lambda d: (bun[d], d)):
        a, b = C[(C.domain == dom) & (C.model == "M1")].iloc[0], C[(C.domain == dom) & (C.model == "M2")].iloc[0]; assert a.n == b.n
        w(f"| {dom}{' (the Mainly Beta domain)' if dom == BETA else ''} | {bun[dom]} | {int(a.n):,} | {f(a.rho)} | {a.recall:.3f} | {f(b.rho)} | {b.recall:.3f} |")
    for lab, name in (("sealed C mean, all 8 domains", "C"), (f"sealed C mean without {BETA} (7 domains; descriptive, fixed in advance)", "C excl. SAV1_MOUSE (descriptive)")):
        a, b = R[(R.model == "M1") & (R["subset"] == "all") & (R.regime == name)].iloc[0], R[(R.model == "M2") & (R["subset"] == "all") & (R.regime == name)].iloc[0]
        w(f"| **{lab}** | | {int(a.variants):,} | {f(a.rho_mean)} (sd {a.rho_sd:.3f}) | {a.recall_mean:.3f} | {f(b.rho_mean)} (sd {b.rho_sd:.3f}) | {b.recall_mean:.3f} |")
    w("")
    w("## Table S3: sealed A and B (per-domain values are in `results/final_eval_sealed.csv`)")
    w("")
    w("| regime | domains | variants per domain: min / median / max | M1 median rho (all; unflagged) | M2 median rho (all; unflagged) |"); w("|---|---|---|---|---|")
    for reg in ("A", "B"):
        n = D[(D.regime == reg) & (D["subset"] == "all") & (D.model == "M1")].n; cells = []
        for m in ("M1", "M2"):
            a, u = (R[(R.model == m) & (R["subset"] == s) & (R.regime == reg)].iloc[0].rho_median for s in ("all", "unflagged")); cells.append(f"{f(a)}; {f(u)}")
        w(f"| {reg} | {len(n)} | {int(n.min())} / {n.median():g} / {int(n.max())} | " + " | ".join(cells) + " |")
    w("")
    w("About 36 variants per domain make a per-domain rho noisy (sealed A). In sealed B the per-domain count varies with the whole positions drawn.")
    txt = "\n".join(out); (ROOT / "results/sealed_report.md").write_text(txt + "\n"); print(txt)

if __name__ == "__main__":
    main()

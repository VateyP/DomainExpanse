"""Day 8 step 6, item 4: where do the Fig5 rows that differ from wt_dg_med + DMS_score by more than 1e-9 concentrate? READ-ONLY, one pass, no flag or model changed.
What:    rebuilds the Day 3b comparison (src/zenodo_figs_check.py): our single substitutions matched on (PDB code, position, mutant amino acid) to the long form of Zenodo Data_tables_for_figs/dG_non_redundant_natural_Fig5.csv,
         keeping rows whose wild-type letter agrees and that have a Fig5 value (the Day 3b count is 62,632 rows, 93.07% equal within 1e-9). The comparison value is `implied_dG` of data/processed/variant_flags.csv, which is wt_dg_med
         (Zenodo Single_DMS_list.csv, via data/processed/wt_dg_by_domain.csv) + DMS_score, exactly the value the near-assay-limit flag uses.
         Reports where the rows with |Fig5 - implied_dG| >= 1e-9 ('mismatching') concentrate: by domain, by mutant amino acid, by wild-type amino acid, by band of implied dG, by size of the difference; whether the Fig5 wild-type column agrees with Single_DMS_list.csv
         (per domain, read directly from Single_DMS_list.csv by name); and how many currently flagged variants sit in the mismatching rows, and how many flags WOULD differ if the Fig5 value were used (a count only; the flags are not changed).
Inputs:  data/raw/zenodo/Data_tables_for_figs/Data_tables_for_figs/dG_non_redundant_natural_Fig5.csv, data/raw/zenodo_7992926/Single_DMS_list.csv, data/processed/{single_substitutions.csv.gz,domain_labels.csv,variant_flags.csv,wt_dg_by_domain.csv}.
Outputs: results/fig5_mismatch_by_domain.csv, results/fig5_mismatch_by_mutant_aa.csv, results/fig5_mismatch_summary.csv (key,value: the numbers quoted in the viewer's Fig5 limitation line, read by src/export_json.py), results/logs/fig5_mismatch_report.txt (the printout).
Usage:   python -I src/fig5_mismatch_report.py"""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *

D = RAW / "zenodo" / "Data_tables_for_figs" / "Data_tables_for_figs"; AA = list("QENHDRKTSAGMCLVIWYFP"); TOL = 1e-9

def main():
    lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s); lines.append(s)
    L = pd.read_csv(PROCESSED / "domain_labels.csv"); S = pd.read_csv(PROCESSED / "single_substitutions.csv.gz", usecols=["DMS_filename", "mutant", "DMS_score"]); FL = pd.read_csv(PROCESSED / "variant_flags.csv")
    W = pd.read_csv(PROCESSED / "wt_dg_by_domain.csv")
    S["domain"] = S.DMS_filename.str.replace(f"_{ASSAY_TAG}_.*", "", regex=True); S["wt"] = S.mutant.str[0]; S["mt"] = S.mutant.str[-1]; S["pos"] = S.mutant.str[1:-1].astype(int)
    S["pdb"] = S.domain.map(dict(zip(L.domain, L.pdb.str.upper()))); assert S.pdb.notna().all() and L.pdb.nunique() == 64
    S = S.merge(FL[["DMS_filename", "mutant", "implied_dG", "near_limit_low", "near_limit_high", "near_limit"]], on=["DMS_filename", "mutant"], validate="1:1")
    F5 = pd.read_csv(D / "dG_non_redundant_natural_Fig5.csv"); F5["pdb"] = F5.pdb_name.str[:4].str.upper()
    long = F5.melt(id_vars=["pdb", "pos", "wt_aa"], value_vars=[a for a in AA if a in F5.columns], var_name="mt", value_name="fig5")
    M = S.merge(long, on=["pdb", "pos", "mt"], how="left"); use = M[M.fig5.notna() & (M.wt == M.wt_aa)].copy()
    use["diff"] = use.fig5 - use.implied_dG; use["mis"] = use["diff"].abs() >= TOL
    say(f"rows matched to Fig5 with the same wild-type letter and a value: {len(use):,} of {len(S):,} (Day 3b: 62,632); equal within 1e-9: {(~use.mis).mean():.4%} (Day 3b: 93.07%); mismatching rows: {int(use.mis.sum()):,} ({use.mis.mean():.2%})")
    say(f"rows not matched: {len(S) - len(use):,}, of which mutant is Cys {int((S.mt == 'C').sum()):,}; other {len(S) - len(use) - int((S.mt == 'C').sum()):,}")
    mis = use[use.mis]; a = mis["diff"].abs()
    say(f"\nsize of the difference among mismatching rows: median {a.median():.4g}, 90th percentile {a.quantile(.9):.4g}, max {a.max():.4g}; |diff| < 0.01: {(a < 0.01).sum():,}; 0.01 to 0.1: {((a >= 0.01) & (a < 0.1)).sum():,}; 0.1 to 1: {((a >= 0.1) & (a < 1)).sum():,}; >= 1: {(a >= 1).sum():,}; mean signed diff (Fig5 - implied) {mis['diff'].mean():.4g}")
    # ---- by domain
    g = use.groupby("domain").agg(rows=("mis", "size"), mismatching=("mis", "sum")); g["share_of_domain"] = g.mismatching / g.rows; g["share_of_all_mismatches"] = g.mismatching / g.mismatching.sum()
    g["median_abs_diff_mismatching"] = mis.groupby("domain")["diff"].apply(lambda x: x.abs().median()); g = g.sort_values("share_of_domain", ascending=False); g.to_csv(RESULTS / "fig5_mismatch_by_domain.csv")
    say(f"\nBY DOMAIN ({len(g)} domains; results/fig5_mismatch_by_domain.csv)")
    say(f"domains with 0 mismatching rows: {int((g.mismatching == 0).sum())}; with more than 50% mismatching: {int((g.share_of_domain > .5).sum())}; share of domain mismatching: median {g.share_of_domain.median():.3f}, max {g.share_of_domain.max():.3f}")
    top = g.sort_values("mismatching", ascending=False); cum = top.share_of_all_mismatches.cumsum()
    say(f"the 5 domains with most mismatching rows hold {cum.iloc[4]:.1%} of all mismatching rows; the 10 hold {cum.iloc[9]:.1%}")
    say(g.head(12).round(3).to_string())
    # ---- by mutant and wild-type amino acid
    ma = use.groupby("mt").agg(rows=("mis", "size"), mismatching=("mis", "sum")); ma["share"] = ma.mismatching / ma.rows; ma = ma.sort_values("share", ascending=False); ma.to_csv(RESULTS / "fig5_mismatch_by_mutant_aa.csv")
    say("\nBY MUTANT AMINO ACID (share of rows mismatching; results/fig5_mismatch_by_mutant_aa.csv)\n" + ma.round(3).T.to_string())
    wa = use.groupby("wt").agg(rows=("mis", "size"), mismatching=("mis", "sum")); wa["share"] = wa.mismatching / wa.rows; say("\nBY WILD-TYPE AMINO ACID\n" + wa.sort_values("share", ascending=False).round(3).T.to_string())
    # ---- by band of implied dG
    bands = [-np.inf, -0.5, 0, 1, 2, 3, 4, 4.5, np.inf]; labs = ["< -0.5", "-0.5 to 0", "0 to 1", "1 to 2", "2 to 3", "3 to 4", "4 to 4.5", "> 4.5"]
    use["band"] = pd.cut(use.implied_dG, bands, labels=labs, right=False); b = use.groupby("band", observed=True).agg(rows=("mis", "size"), mismatching=("mis", "sum")); b["share"] = b.mismatching / b.rows
    say("\nBY BAND OF IMPLIED dG (kcal/mol; flagged = below -0.5 or above 4.5)\n" + b.round(3).to_string())
    # ---- Fig5 wild-type column vs Single_DMS_list.csv
    sd = pd.read_csv(RAW / "zenodo_7992926" / "Single_DMS_list.csv", usecols=["name", "wt_dg_med"]).drop_duplicates("name").set_index("name").wt_dg_med
    W["pdb"] = W.DMS_filename.map(dict(zip(S.DMS_filename, S.pdb))); direct = W.name.map(sd)
    say(f"\nwt_dg_by_domain.csv wt_dg_med vs Single_DMS_list.csv read directly by name: domains found {int(direct.notna().sum())} of {len(W)}; max |difference| {np.nanmax(np.abs(direct - W.wt_dg_med)):.2e}")
    wc = F5[F5.pdb.isin(set(S.pdb))].copy(); wc["wtval"] = [r[r.wt_aa] if r.wt_aa in F5.columns else np.nan for _, r in wc[["wt_aa"] + [x for x in AA if x in F5.columns]].iterrows()]
    q = wc.groupby("pdb").wtval.agg(median="median", sd="std", n=lambda x: int(x.notna().sum()), nan=lambda x: int(x.isna().sum())).join(W.set_index("pdb").wt_dg_med.rename("single_dms_list"))
    q["abs_diff"] = (q["median"] - q.single_dms_list).abs()
    say(f"Fig5 value in the wild-type's own column, per domain: sites with a value {int(q.n.sum()):,}, sites without {int(q.nan.sum()):,}; within-domain sd max {q.sd.max():.2e}; |domain median - Single_DMS_list wt_dg_med|: max {q.abs_diff.max():.2e}, "
        f"domains with a difference above 1e-9: {int((q.abs_diff > TOL).sum())} of {len(q)}")
    # ---- flagged variants
    fl = use[use.near_limit]; fa = S[S.near_limit]
    say(f"\nFLAGGED VARIANTS (near the assay limit, implied dG below -0.5 or above 4.5)")
    say(f"flagged in total {len(fa):,}; of these matched to Fig5 {len(fl):,} (Cys or unmatched {len(fa) - len(fl):,}); in a MISMATCHING row {int(fl.mis.sum()):,} ({fl.mis.mean():.1%} of the matched flagged); flagged and equal within 1e-9 {int((~fl.mis).sum()):,}")
    say(f"mismatching rows that are flagged: {int(mis.near_limit.sum()):,} of {len(mis):,} ({mis.near_limit.mean():.2%}); equal rows that are flagged: {int(use[~use.mis].near_limit.sum()):,} of {int((~use.mis).sum()):,} ({use[~use.mis].near_limit.mean():.2%})")
    f5flag = (use.fig5 < -0.5) | (use.fig5 > 4.5)
    say(f"if the Fig5 value were used instead of implied dG (NOT done; flags unchanged): flagged {int(f5flag.sum()):,} vs {int(use.near_limit.sum()):,} now; flagged now but not by Fig5 {int((use.near_limit & ~f5flag).sum()):,}; flagged by Fig5 but not now {int((~use.near_limit & f5flag).sum()):,}; all of these are in mismatching rows: "
        f"{bool(use[use.near_limit != f5flag].mis.all())}")
    say(f"Fig5 value range on matched rows: {use.fig5.min():.2f} to {use.fig5.max():.2f}; implied dG range: {use.implied_dG.min():.2f} to {use.implied_dG.max():.2f}")
    summ = dict(n_matched=len(use), n_mismatching=int(use.mis.sum()), share_mismatching=float(use.mis.mean()), median_abs_diff_mismatching=float(a.median()), max_abs_diff_mismatching=float(a.max()), n_domains=len(g), n_domains_with_none=int((g.mismatching == 0).sum()),
                flagged_total=len(fa), flagged_matched=len(fl), flagged_in_mismatching=int(fl.mis.sum()), flagged_now_not_by_fig5=int((use.near_limit & ~f5flag).sum()), flagged_by_fig5_not_now=int((~use.near_limit & f5flag).sum()))
    pd.DataFrame(dict(key=list(summ), value=list(summ.values()))).to_csv(RESULTS / "fig5_mismatch_summary.csv", index=False)
    (RESULTS / "logs" / "fig5_mismatch_report.txt").write_text("\n".join(lines) + "\n")

if __name__ == "__main__":
    main()

"""Build notebooks/results_overview.ipynb: tables 1 to 5 of the saved results, with the source files named under every table. Nothing is trained, scored or recomputed from raw data.
What:    writes the notebook as plain nbformat-4 JSON (the environment has no nbformat or Jupyter, and nothing may be downloaded), then EXECUTES every code cell itself (a small runner, not a Jupyter
         kernel) twice: once from the notebooks/ folder and once from the repository root, and fails if either run raises, if the two outputs differ, or if any file outside results/ was opened
         (the guard of no_sealed.py is installed, so the sealed identifier file cannot be opened). The text output of the cells is stored in the notebook so that it can be read without running it.
         In the notebook every table comes straight from a saved file in results/; each cell also cross-checks the values against a second file (e.g. fold values against model_comparison.csv,
         per-seed canary values against their across-seed rows) and raises TRACE CHECK FAILED if a source file is missing or a number does not agree. The numbers in the first (markdown) cell are
         produced by the same function, derive_facts(), that the notebook runs at the start, and the notebook checks that they still equal the saved files.
Inputs:  files in results/ only (listed in the last cell of the notebook).
Outputs: notebooks/results_overview.ipynb; results/logs/build_notebook.txt (printout).
Usage:   python -I src/build_notebook.py"""
import sys, os, io, json, pathlib, builtins, traceback, contextlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import no_sealed

ROOT = pathlib.Path(__file__).resolve().parents[1]
NB = ROOT / "notebooks" / "results_overview.ipynb"

# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
PRELUDE = r'''
import json, hashlib, pathlib
import numpy as np, pandas as pd
try:
    from IPython.display import display
except ImportError:
    def display(x): print(x.to_string() if hasattr(x, "to_string") else x)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 80); pd.set_option("display.max_rows", 300)

LIMIT = 0.03                                   # the canary limit: absolute value of the mean over seeds (checked below against the flags saved in results/)
REGS = ["A", "B", "C_primary"]
FILES_READ, _PENDING = [], []

def _find_results():
    for c in (pathlib.Path("results"), pathlib.Path("../results")):
        if (c / "final_eval_runs.log").is_file(): return c.resolve()
    raise FileNotFoundError("results/ folder not found: open this notebook from the repository root or from notebooks/")
RES = _find_results()

def need(name):
    p = RES / name
    if not p.is_file(): raise FileNotFoundError("source file missing: results/" + name)
    for lst in (FILES_READ, _PENDING):
        if name not in lst: lst.append(name)
    return p
def load(name, **kw): return pd.read_csv(need(name), **kw)
def read_text(name): return need(name).read_text()
def check(cond, msg):
    if not bool(cond): raise AssertionError("TRACE CHECK FAILED: " + msg)
def close(a, b, tol=1e-9): return bool(np.all(np.abs(np.asarray(a, float) - np.asarray(b, float)) <= tol))
def f3(x): return "-" if pd.isna(x) else f"{x:+.3f}"
def u3(x): return "-" if pd.isna(x) else f"{x:.3f}"
def show(df, note=None):
    display(df); print("Source: " + ", ".join("results/" + n for n in _PENDING))
    if note: print(note)
    _PENDING.clear()
def status(m):
    return ", ".join(lab + (" met" if abs(m[r]) <= LIMIT else " NOT met") for r, lab in zip(REGS, ["A", "B", "C primary"]))
def three(m): return " / ".join(f3(m[r]) for r in REGS)

def derive_facts():
    """Every number or status word in the first (markdown) cell, read from the saved files."""
    F = {}
    S = load("sealed_summary.csv").set_index("regime")
    sealed, dev = int(S.loc["total sealed", "variants"]), int(S.loc["development", "variants"])
    F["sealed_n"], F["dev_n"], F["all_n"] = f"{sealed:,}", f"{dev:,}", f"{sealed + dev:,}"
    check(close(S.loc["total sealed", "share_of_all"], sealed / (sealed + dev)), "sealed share in sealed_summary.csv is not sealed / (sealed + development)")
    F["sealed_pct"], F["dev_pct"] = f"{S.loc['total sealed', 'share_of_all'] * 100:.1f}%", f"{S.loc['development', 'share_of_all'] * 100:.1f}%"
    F["all_domains"], F["dev_domains"] = str(int(S.loc["total sealed", "domains"])), str(int(S.loc["development", "domains"]))
    F["sealedC_domains"], F["sealedC_n"] = str(int(S.loc["C", "domains"])), f"{int(S.loc['C', 'variants']):,}"
    B = load("sealed_bundles.csv")
    check(int(B.domains.sum()) == int(S.loc["C", "domains"]) and int(B.variants.sum()) == int(S.loc["C", "variants"]), "sealed_bundles.csv does not add up to sealed C in sealed_summary.csv")
    F["sealedC_bundles"] = str(len(B))
    rep = read_text("sealed_report.md")
    check("ONE Mainly Beta domain (SAV1_MOUSE)" in rep, "sealed_report.md does not state the single Mainly Beta domain")
    F["beta_domain"] = "SAV1_MOUSE"
    mc = load("model_comparison.csv").set_index("model")
    check("ESM-2 PRETRAINING-OVERLAP LIMIT" in str(mc.loc["M2", "mark"]), "model_comparison.csv has no pretraining-overlap mark on M2")
    F["esm_model"] = load("esm2_model_record.csv").set_index("field").value["model"]
    fp = load("feature_provenance.csv")
    F["n_feat_m1"] = str(int((fp.feature_set == "M1").sum())); F["n_feat_esm"] = str(int(fp.feature_set.str.startswith("M2").sum()))
    check(int(F["n_feat_m1"]) + int(F["n_feat_esm"]) == len(fp), "feature_provenance.csv has feature sets other than M1 and M2")
    c0 = load("m1_canary_metrics.csv"); c0 = c0[c0["subset"] == "all"].set_index("regime").rho_mean
    F["m1_canary_orig"] = three(c0); F["m1_canary_orig_status"] = "FAILED" if (c0.abs() > LIMIT).any() else "met"
    r2 = load("m1_diagnostics_round2.csv"); cc = r2[(r2.kind == "across seeds") & r2.run.str.contains("centred")].set_index("regime")
    F["m1_centred_mean"], F["m1_centred_status"] = three(cc.rho_mean), status(cc.rho_mean)
    check((cc.limit_met.astype(bool).to_numpy() == (cc.rho_mean.abs() <= LIMIT).to_numpy()).all(), "limit_met flags of the M1 centred canary disagree with a limit of 0.03")
    m5 = load("m2_centred_canary_5seed.csv"); ac = m5[m5.kind == "across seeds"]
    a3, a5 = ac[ac.seeds_used == "3 official seeds"].set_index("regime"), ac[ac.seeds_used == "5 seeds (post-hoc)"].set_index("regime")
    F["m2_centred3_mean"], F["m2_centred3_status"] = three(a3.rho_mean), status(a3.rho_mean)
    F["m2_centred5_mean"], F["m2_centred5_status"] = three(a5.rho_mean), status(a5.rho_mean)
    check((a3.within_0_03.astype(bool).to_numpy() == (a3.rho_mean.abs() <= LIMIT).to_numpy()).all() and (a5.within_0_03.astype(bool).to_numpy() == (a5.rho_mean.abs() <= LIMIT).to_numpy()).all(), "within_0_03 flags of the M2 centred canary disagree with a limit of 0.03")
    rc = load("m1_run_counts.csv"); F["runs_total"] = str(int(rc.outer_fold_runs.sum()))
    import re
    mm = re.search(r"implied dG < (-?[\d.]+) or > ([\d.]+)", read_text("logs/flags.txt")); check(mm is not None, "logs/flags.txt does not state the near-assay-limit rule")
    F["flag_low"], F["flag_high"] = mm.group(1), mm.group(2)
    m1f = load("m1_folds.csv"); cf = m1f[m1f.regime == "C_primary"]; hold = cf[cf.holds_13_domain_bundle]
    check(len(hold) == 1 and int(hold.outer_fold.iloc[0]) == 4, "the bundle fold of C primary is not outer fold 4")
    F["bundle_domains"], F["bundle_fold"], F["n_folds"] = str(int(hold.bundle13_domains_in_fold.iloc[0])), str(int(hold.outer_fold.iloc[0])), str(m1f.outer_fold.nunique())
    pcs = load("features_m2_report.csv"); check(pcs.component.str.startswith("esm_pc").all(), "features_m2_report.csv lists a non-PC feature")
    F["n_pc"] = str(len(pcs)); check(int(F["n_feat_esm"]) == 1 + len(pcs), "the ESM-2 feature count is not 1 + the number of principal components")
    F["sealedA_per_domain"] = f"{S.loc['A', 'variants'] / S.loc['A', 'domains']:.0f}"
    bb = read_text("logs/baseline_bootstrap.txt"); check("2,000 resamples" in bb, "logs/baseline_bootstrap.txt does not state the number of bootstrap resamples")
    F["n_boot"] = "2,000"
    return F
'''

# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
def cell0(F):
    return f"""# DomainExpanse: results overview (saved results only)

Leakage-controlled prediction of mutational stability on unseen protein domains. This notebook only **reads files in `results/`**: nothing is trained, nothing is scored, and the sealed identifier file is never opened. The files each table comes from are printed under the table. The notebook stops with an error if a source file is missing or a number disagrees with its cross-check.

> **LIMITATIONS (read before any table)**
> - **Sealed fraction.** {F['sealed_n']} of the {F['all_n']} variants ({F['sealed_pct']}) are sealed and were scored once (Table 3). Tables 1, 2, 4 and 5 use the other {F['dev_n']} variants ({F['dev_pct']}; the development set, {F['dev_domains']} domains), out-of-fold.
> - **Sealed C is one draw.** It is {F['sealedC_n']} variants in {F['sealedC_domains']} domains from {F['sealedC_bundles']} whole bundles, one seeded draw, so the sampling uncertainty of its mean cannot be estimated. It contains exactly one Mainly Beta domain ({F['beta_domain']}), so it says almost nothing about beta-class domains.
> - **ESM-2 pretraining overlap (M2).** ESM-2 35M (Lin et al. 2023) was pretrained on sequence-clustered UniProt (UniRef50), which probably contains these domains or close homologs. Regime C controls train-test overlap for the model trained here only, not for the pretrained model, so an M2 gain in C primary is not evidence of generalisation to unseen families. The overlap was not measured.
> - **Canary status.** *M1:* the original single-seed canary (target shuffled within each domain) **{F['m1_canary_orig_status']}** the limit of 0.03 (A / B / C primary: {F['m1_canary_orig']}); the centred canary (3 seeds, mean) was {F['m1_centred_mean']}: {F['m1_centred_status']}. *M2:* the centred canary over its 3 official seeds (mean {F['m2_centred3_mean']}): {F['m2_centred3_status']}; the post-hoc 5-seed read ({F['m2_centred5_mean']}: {F['m2_centred5_status']}) does not replace the official result. The check cannot detect a leak smaller than about the standard error across seeds (Table 4). No cause of the failures has been established.
> - Tables 1, 2, 4 and 5 are cross-validation on the development set; Table 3 is the sealed set. They use different domains and are not compared here, and no leakage gap is computed on the sealed set.

## Definitions (every acronym spelled out)

- **Variant, domain, score.** A variant is one single amino-acid substitution in one protein domain, from the Tsuboyama 2023 stability dataset as distributed in ProteinGym ({F['all_n']} variants in {F['all_domains']} domains). The score (`DMS_score`; DMS = deep mutational scanning) is the measured change in folding free energy (ΔΔG, "delta delta G"); **higher = more stable**.
- **Spearman rho (ρ).** Rank correlation between predicted and measured scores, computed **per domain** over that domain's variants: +1 same order, 0 unrelated, -1 reversed. "Mean per-domain rho" is the mean of those values over domains. **Top-10% recall:** the share of a domain's 10% highest measured variants that are also among its 10% highest predicted (a random predictor gives about 0.10).
- **Out-of-fold (OOF).** A variant is predicted only by a model that did not see it (nor, in B and C, its position or domain) in training. There are {F['n_folds']} outer folds per regime. **Development set:** the {F['dev_n']} variants used for training and cross-validation. **Sealed set:** the {F['sealed_n']} variants set aside before any model was built.
- **Regime A (random variants).** Individual variants are held out at random; the same positions and domains stay in training, so it measures interpolation within known domains.
- **Regime B (held-out positions).** Whole (domain, position) groups are held out; the domain stays in training, the position does not.
- **Regime C primary (held-out bundles; the honest headline).** Whole bundles of related domains are held out. Bundles are built from shared Pfam (protein families database) clan or family and CATH (Class, Architecture, Topology, Homologous superfamily) topology labels. No domain of a held-out bundle is in training. The largest bundle has {F['bundle_domains']} domains and sits in outer fold {F['bundle_fold']} (marked * in the tables).
- **Leakage gap.** Mean rho under A minus mean rho under C primary (development set); the interval is from a paired bootstrap over the domains.
- **RANDOM.** Uniform random predictions (the floor; expected rho about 0).
- **B0 ("baseline 0").** Mean score of the (wild-type, mutant) amino-acid pair in the training folds.
- **B1.** BLOSUM62 (BLOcks SUbstitution Matrix, 62% clustering) score of the substitution; no fitting.
- **B2.** Burial times hydrophobicity change: (1 - RSA) × (Kyte-Doolittle hydrophobicity of the mutant - that of the wild type); RSA = relative solvent accessibility; no fitting.
- **POS_MEAN (position mean).** Mean score of the other training variants at the same (domain, position). **A diagnostic, not a predictor:** it uses information a held-out position does not have, so it exists for regime A only.
- **M1.** Gradient-boosted trees (scikit-learn `HistGradientBoostingRegressor`) on {F['n_feat_m1']} sequence and structure features, an ensemble of bootstrap-resampled members; the prediction is the ensemble mean.
- **M2.** M1 plus {F['n_feat_esm']} features from the protein language model ESM-2 (Evolutionary Scale Modeling 2): one wild-type log-odds feature and {F['n_pc']} principal components (PCA = principal component analysis) of the wild-type residue embedding. ESM-2 is used as a frozen pretrained model (inference only).
- **sd / se.** Standard deviation / standard error of the mean. **Unflagged.** Excludes variants flagged as near the assay limit (implied ΔG below {F['flag_low']} or above {F['flag_high']}; rule and counts in `results/logs/flags.txt`); every table is "all variants" unless it says unflagged.
- **Estimators (used in Tables 1 and 2).** *All-domain mean* (the headline): per domain, rho over all of the domain's out-of-fold variants, then the mean over the {F['dev_domains']} domains. *Plain fold mean*: the mean of the {F['n_folds']} fold-level means, where each fold-level mean is over domains of rho on the variants of one outer fold. They are different estimators and are not interchangeable; only the all-domain mean has a counterpart on the sealed set.
"""

# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
SETUP_TAIL = '''
EXPECTED = @@EXPECTED@@
FACTS = derive_facts(); _PENDING.clear()
check(FACTS == EXPECTED, "the numbers in the first cell no longer equal the saved files: " + str({k: (EXPECTED.get(k), FACTS.get(k)) for k in set(EXPECTED) | set(FACTS) if EXPECTED.get(k) != FACTS.get(k)}))
print("results folder: results/ (found by walking up from the notebook's folder; the full path is not printed)")
print(f"{len(FACTS)} statements of the first cell re-derived from results/ files: all equal")
'''

T1 = r'''
mc = load("model_comparison.csv").set_index("model")
bf, bm = load("baselines_folds.csv"), load("baselines_metrics.csv")
m1f, m2f, m1m, m2m = load("m1_folds.csv"), load("m2_folds.csv"), load("m1_metrics.csv"), load("m2_metrics.csv")
BASE = {"RANDOM": "RANDOM", "B0": "B0 pair mean", "B1": "B1 BLOSUM62", "B2": "B2 burial x dHyd", "POS_MEAN": "POS_MEAN (A only; leak diagnostic)"}
MODELS = list(BASE) + ["M1", "M2"]; LAB = {"A": "A", "B": "B", "C_primary": "C primary"}

def fold_values(model, reg):
    d = bf[(bf.method == BASE[model]) & (bf.regime == reg)] if model in BASE else {"M1": m1f, "M2": m2f}[model].query("regime == @reg")
    d = d.sort_values("outer_fold"); return d.outer_fold.tolist(), d.rho_mean.to_numpy(float)
def all_domain(model, reg):
    d = bm[(bm.method == BASE[model]) & (bm.regime == reg) & (bm["subset"] == "all")] if model in BASE else {"M1": m1m, "M2": m2m}[model].query("regime == @reg and subset == 'all'")
    check(len(d) == 1, f"{model} {reg}: expected one all-variants row in the metrics file"); return float(d.rho_mean.iloc[0])

rows = []
for model in MODELS:
    row = {("", "model"): model}
    for reg in REGS:
        folds, vals = fold_values(model, reg)
        if len(folds) == 0:
            check(model == "POS_MEAN" and reg != "A", f"{model} {reg}: no fold values saved")
            check(pd.isna(mc.loc[model, f"rho_mean_{reg}"]), "POS_MEAN has a value in B or C in model_comparison.csv")
            allm, vals = np.nan, np.full(5, np.nan)
        else:
            check(folds == [0, 1, 2, 3, 4], f"{model} {reg}: folds {folds}")
            allm = all_domain(model, reg)
            check(close(allm, mc.loc[model, f"rho_mean_{reg}"]), f"{model} {reg}: all-domain mean differs between the metrics file and model_comparison.csv")
            check(close(vals.mean(), mc.loc[model, f"fold_rho_plain_mean_{reg}"]), f"{model} {reg}: mean of the 5 fold values differs from model_comparison.csv")
            check(close([vals.min(), vals.max()], [mc.loc[model, f"fold_rho_min_{reg}"], mc.loc[model, f"fold_rho_max_{reg}"]]), f"{model} {reg}: fold range differs from model_comparison.csv")
        row[(LAB[reg], "all-domain mean")] = f3(allm)
        for k in range(5): row[(LAB[reg], f"fold {k}" + ("*" if reg == "C_primary" and k == 4 else ""))] = f3(vals[k])
    rows.append(row)
for fdf in (m1f, m2f):
    c = fdf[fdf.regime == "C_primary"]
    check(c[c.holds_13_domain_bundle].outer_fold.tolist() == [4] and not fdf[fdf.regime != "C_primary"].holds_13_domain_bundle.any(), "the 13-domain bundle is not in C primary fold 4 only")
T = pd.DataFrame(rows); T.columns = pd.MultiIndex.from_tuples(T.columns); T = T.set_index(("", "model")); T.index.name = "model"
show(T, "Development set, out-of-fold, all variants, mean per-domain Spearman rho. 'all-domain mean' = per-domain rho over all of a domain's out-of-fold variants, mean over 56 domains (headline estimator). "
        "'fold k' = mean over domains of rho on the variants of outer fold k only (fold-level estimator; a different estimator). * C primary fold " + FACTS["bundle_fold"] + " holds the " + FACTS["bundle_domains"] + "-domain bundle, the largest (flag holds_13_domain_bundle in m1_folds.csv, m2_folds.csv). "
        "POS_MEAN is a diagnostic (regime A only). M2 carries the ESM-2 pretraining-overlap limit and fails its centred canary in A and B (Table 4).")
'''

T2 = r'''
mc = load("model_comparison.csv")
check((mc["subset"] == "all variants").all(), "model_comparison.csv holds a subset other than all variants")
gap_ref = {"M1": load("m1_leakage_gap.csv"), "M2": load("m2_leakage_gap.csv")}; bg = load("baselines_leakage_gap.csv")
pdm = {"M1": load("m1_per_domain.csv"), "M2": load("m2_per_domain.csv")}; bpd = load("baselines_per_domain.csv")
BASE = {"RANDOM": "RANDOM", "B0": "B0 pair mean", "B1": "B1 BLOSUM62", "B2": "B2 burial x dHyd", "POS_MEAN": "POS_MEAN (A only; leak diagnostic)"}
LAB = {"A": "A", "B": "B", "C_primary": "C primary"}
def per_domain(model, reg):
    d = pdm[model] if model in pdm else bpd[bpd.method == BASE[model]]
    return d[(d.regime == reg) & (d["subset"] == "all")].rho.to_numpy(float)
rows = []
for _, r in mc.iterrows():
    row = {("", "model"): r.model}
    for reg in REGS:
        pdv = per_domain(r.model, reg)
        if len(pdv) == 0:
            check(r.model == "POS_MEAN" and reg != "A", f"{r.model} {reg}: no per-domain values saved")
        else:
            check(len(pdv) == 56, f"{r.model} {reg}: {len(pdv)} domains")
            check(close(pdv.mean(), r[f"rho_mean_{reg}"]), f"{r.model} {reg}: mean of the per-domain file differs from model_comparison.csv")
            check(close(pdv.std(ddof=1), r[f"rho_sd_across_domains_{reg}"]), f"{r.model} {reg}: sd of the per-domain file differs from model_comparison.csv")
        row[(LAB[reg], "all-domain mean")] = f3(r[f"rho_mean_{reg}"]); row[(LAB[reg], "plain fold mean")] = f3(r[f"fold_rho_plain_mean_{reg}"]); row[(LAB[reg], "sd across 56 domains")] = u3(r[f"rho_sd_across_domains_{reg}"])
    if pd.notna(r.leakage_gap_A_minus_C_primary):
        check(close(r.leakage_gap_A_minus_C_primary, r.rho_mean_A - r.rho_mean_C_primary), f"{r.model}: gap is not A minus C primary of the all-domain means")
        check(r.gap_ci_lo <= r.leakage_gap_A_minus_C_primary <= r.gap_ci_hi, f"{r.model}: gap outside its interval")
        ref = gap_ref[r.model].query("subset == 'all'").iloc[0] if r.model in gap_ref else bg[(bg.method == BASE[r.model]) & (bg["subset"] == "all")].iloc[0]
        check(close([ref.gap, ref.lo, ref.hi], [r.leakage_gap_A_minus_C_primary, r.gap_ci_lo, r.gap_ci_hi]), f"{r.model}: gap and interval differ from the leakage-gap file")
    row[("gap A - C primary", "gap")] = f3(r.leakage_gap_A_minus_C_primary); row[("gap A - C primary", "interval low (2.5%)")] = f3(r.gap_ci_lo); row[("gap A - C primary", "interval high (97.5%)")] = f3(r.gap_ci_hi)
    rows.append(row)
T = pd.DataFrame(rows); T.columns = pd.MultiIndex.from_tuples(T.columns); T = T.set_index(("", "model")); T.index.name = "model"
show(T, "Development set, out-of-fold, all variants. ESTIMATORS: 'all-domain mean' (headline) = per domain the Spearman rho over all of the domain's out-of-fold variants, then the mean over 56 domains; 'sd across 56 domains' is the sd (n-1) of those 56 values. "
        "'plain fold mean' = mean of the fold-level means of Table 1 (a different estimator; in regime B it is below the all-domain mean for M1 and M2, the reason was not tested; it is not compared with sealed values). "
        "GAP = all-domain mean in A minus all-domain mean in C primary; the interval is the 2.5% to 97.5% range of paired bootstrap resamples over the 56 domains (2,000 for the baselines, stated in logs/baseline_bootstrap.txt; M1 and M2 use the same procedure, plan 6g, but their logs do not print the count); the values are saved in the leakage-gap files and checked here against model_comparison.csv. "
        "It describes the spread across domains, not significance across independent proteins. POS_MEAN is a diagnostic with no gap (regime A only). M2 carries the ESM-2 pretraining-overlap limit and fails its centred canary in A and B (Table 4).")
'''

T3_FACTS = r'''
fs, fe = load("final_eval_summary.csv"), load("final_eval_sealed.csv")
log, rep = read_text("final_eval_runs.log"), read_text("sealed_report.md")
Z, BUN = load("sealed_summary.csv").set_index("regime"), load("sealed_bundles.csv")
check(log.count(" START ") == 1 and log.count(" DONE ") == 1, "the sealed run log does not hold exactly one START and one DONE line")
done = [l for l in log.splitlines() if " DONE " in l][0]
sha = lambda n: hashlib.sha256(need(n).read_bytes()).hexdigest()
check(("output_sha256=" + sha("final_eval_sealed.csv")) in done and ("summary_sha256=" + sha("final_eval_summary.csv")) in done, "final_eval_sealed.csv or final_eval_summary.csv no longer matches the hash in the DONE line of the run log")
for (m, s, r), g in fe[fe.regime.isin(["A", "B", "C"])].groupby(["model", "subset", "regime"]):
    q = fs[(fs.model == m) & (fs["subset"] == s) & (fs.regime == r)].iloc[0]
    check(len(g) == q.domains and g.n.sum() == q.variants and close(g.rho.mean(), q.rho_mean) and close(g.rho.std(ddof=1), q.rho_sd) and close(g.recall.mean(), q.recall_mean), f"{m} {s} {r}: summary differs from the per-domain file")
print("Run integrity: one START and one DONE line in final_eval_runs.log; both output files match the hashes in the DONE line; summary rows recomputed from the per-domain file.")
print(f"Facts: {FACTS['sealed_n']} of the {FACTS['all_n']} variants ({FACTS['sealed_pct']}) are sealed. Sealed A: {int(Z.loc['A', 'variants']):,} variants in {int(Z.loc['A', 'domains'])} domains (about {FACTS['sealedA_per_domain']} per domain); sealed B: {int(Z.loc['B', 'variants']):,} variants in {int(Z.loc['B', 'domains'])} domains (whole (domain, position) groups); both in domains that are also in the development set.")
print(f"Sealed C: {int(Z.loc['C', 'variants']):,} variants in {int(Z.loc['C', 'domains'])} domains, none in the development set, in {FACTS['sealedC_bundles']} whole bundles (" + "; ".join(f"bundle {b.bundle}: {b.members}" for b in BUN.itertuples()) + f"). One seeded draw: no interval for its mean; one Mainly Beta domain ({FACTS['beta_domain']}).")
print("Each sealed variant is scored with the prediction column of its own regime; both models were fitted once on the full development set and scored once; baselines were not scored. No leakage gap and no development comparison are shown (A and C use different domains).")
print("Canary status. M1: original canary " + FACTS["m1_canary_orig_status"] + f" ({FACTS['m1_canary_orig']}); centred canary 3-seed mean {FACTS['m1_centred_mean']}: {FACTS['m1_centred_status']}. M2: centred canary 3 official seeds {FACTS['m2_centred3_mean']}: {FACTS['m2_centred3_status']}; post-hoc 5 seeds {FACTS['m2_centred5_mean']}: {FACTS['m2_centred5_status']}. M2 carries the ESM-2 pretraining-overlap limit.")
_PENDING.clear()
'''

T3_S1 = r'''
fs = load("final_eval_summary.csv"); rep = read_text("sealed_report.md")
rows = []
for m in ("M1", "M2"):
    for s, lab in (("all", "all variants"), ("unflagged", "unflagged only")):
        row = {"model": m + (" (ESM-2 pretraining-overlap limit)" if m == "M2" else ""), "subset": lab}
        for reg in ("A", "B", "C"):
            r = fs[(fs.model == m) & (fs["subset"] == s) & (fs.regime == reg)].iloc[0]
            check((f"{f3(r.rho_mean)} ({r.rho_sd:.3f})") in rep, f"{m} {s} {reg}: the value is not in sealed_report.md")
            row["sealed " + reg] = f"{f3(r.rho_mean)} ({r.rho_sd:.3f}) | recall {r.recall_mean:.3f} | {int(r.domains)} dom., {int(r.variants):,} var., {int(r.rho_undefined)} undef."
        rows.append(row)
show(pd.DataFrame(rows).set_index(["model", "subset"]), "TABLE S1. Each cell: mean per-domain Spearman rho (sd across domains) | mean top-10% recall | domains, variants, domains with undefined rho. Sealed A and B share the same 56 domains as the development set; sealed C has 8 domains that are not in the development set.")
'''

T3_S2 = r'''
fe, fs, BUN, rep = load("final_eval_sealed.csv"), load("final_eval_summary.csv"), load("sealed_bundles.csv"), read_text("sealed_report.md")
bun = {d: b.bundle for b in BUN.itertuples() for d in b.members.split()}
C = fe[(fe.regime == "C") & (fe["subset"] == "all")]
check(sorted(C.domain.unique()) == sorted(bun), "the sealed C domains differ from the domains of sealed_bundles.csv")
rows = []
for dom in sorted(C.domain.unique(), key=lambda d: (bun[d], d)):
    a, b = C[(C.domain == dom) & (C.model == "M1")].iloc[0], C[(C.domain == dom) & (C.model == "M2")].iloc[0]
    check(a.n == b.n, f"{dom}: different variant counts for M1 and M2")
    check(f"| {int(a.n):,} | {f3(a.rho)} | {a.recall:.3f} | {f3(b.rho)} | {b.recall:.3f} |" in rep, f"{dom}: row not found in sealed_report.md")
    rows.append({"domain": dom + (" (the Mainly Beta domain)" if dom == "SAV1_MOUSE" else ""), "bundle": int(bun[dom]), "variants": f"{int(a.n):,}", "M1 rho": f3(a.rho), "M1 recall": u3(a.recall), "M2 rho": f3(b.rho), "M2 recall": u3(b.recall)})
for lab, name in (("sealed C mean, all 8 domains", "C"), ("sealed C mean without SAV1_MOUSE (7 domains; descriptive, fixed in advance)", "C excl. SAV1_MOUSE (descriptive)")):
    a, b = (fs[(fs.model == m) & (fs["subset"] == "all") & (fs.regime == name)].iloc[0] for m in ("M1", "M2"))
    check(f"| {int(a.variants):,} | {f3(a.rho_mean)} (sd {a.rho_sd:.3f}) | {a.recall_mean:.3f} | {f3(b.rho_mean)} (sd {b.rho_sd:.3f}) | {b.recall_mean:.3f} |" in rep, f"{name}: mean row not found in sealed_report.md")
    rows.append({"domain": lab, "bundle": "", "variants": f"{int(a.variants):,}", "M1 rho": f"{f3(a.rho_mean)} (sd {a.rho_sd:.3f})", "M1 recall": u3(a.recall_mean), "M2 rho": f"{f3(b.rho_mean)} (sd {b.rho_sd:.3f})", "M2 recall": u3(b.recall_mean)})
show(pd.DataFrame(rows).set_index("domain"), "TABLE S2. Sealed C per domain, all variants (the unflagged values are in final_eval_sealed.csv). Sealed C is one seeded draw, so the means have no interval; SAV1_MOUSE is the only Mainly Beta domain. M2 carries the ESM-2 pretraining-overlap limit.")
'''

T3_S3 = r'''
fe, fs, rep = load("final_eval_sealed.csv"), load("final_eval_summary.csv"), read_text("sealed_report.md")
rows = []
for reg in ("A", "B"):
    n = fe[(fe.regime == reg) & (fe["subset"] == "all") & (fe.model == "M1")].n
    check(len(n) == 56, f"sealed {reg}: {len(n)} domains")
    row = {"regime": "sealed " + reg, "domains": len(n), "variants per domain (min / median / max)": f"{int(n.min())} / {n.median():g} / {int(n.max())}"}
    for m in ("M1", "M2"):
        a, u = (fs[(fs.model == m) & (fs["subset"] == s) & (fs.regime == reg)].iloc[0].rho_median for s in ("all", "unflagged"))
        row[f"{m} median rho (all; unflagged)"] = f"{f3(a)}; {f3(u)}"
    check(f"| {reg} | {len(n)} | {int(n.min())} / {n.median():g} / {int(n.max())} |" in rep, f"sealed {reg}: row not found in sealed_report.md")
    rows.append(row)
show(pd.DataFrame(rows).set_index("regime"), "TABLE S3. Sealed A and B. Per-domain variants and rho are in final_eval_sealed.csv. Few variants per domain (see the median above) make a per-domain rho noisy; in sealed B the count per domain depends on the whole positions drawn.")
'''

T4 = r'''
r2, c0, ds, m5, m2c = load("m1_diagnostics_round2.csv"), load("m1_canary_metrics.csv"), load("m1_diagnostics_summary.csv"), load("m2_centred_canary_5seed.csv"), load("m2_centred_canary.csv")
rows = []
def yn(flags): return "" if flags is None else " / ".join("yes" if x else "NO" for x in flags)
def add(check_name, model, run, vals, flags=None, plain=False):
    rows.append({"check": check_name, "model": model, "run / seed": run, "A": (u3 if plain else f3)(vals["A"]), "B": (u3 if plain else f3)(vals["B"]), "C primary": (u3 if plain else f3)(vals["C_primary"]), "limit 0.03 met? (A / B / C primary)": yn(flags)})
def stats_rows(name, model, P, A, flags, tag):
    check(close(P.mean().to_numpy(), A.rho_mean.loc[REGS].to_numpy()), f"{name}: mean of the per-seed values differs from the saved across-seed mean")
    check(close(P.std(ddof=1).to_numpy(), A.rho_sd_across_seeds.loc[REGS].to_numpy()), f"{name}: sd across seeds differs from the saved value")
    check(close(P.std(ddof=1).to_numpy() / np.sqrt(len(P)), A.rho_se_mean.loc[REGS].to_numpy()), f"{name}: standard error differs from the saved value")
    if flags is not None: check((np.asarray(flags) == (A.rho_mean.loc[REGS].abs().to_numpy() <= LIMIT)).all(), f"{name}: saved limit flags disagree with |mean| <= 0.03")
    add(name, model, f"mean of {len(P)} seeds{tag}", A.rho_mean.loc[REGS], flags)
    add(name, model, "sd across seeds", A.rho_sd_across_seeds.loc[REGS], plain=True); add(name, model, "standard error of the mean", A.rho_se_mean.loc[REGS], plain=True)

# 1. original M1 canary (1 seed, target shuffled within each domain)
o = c0[c0["subset"] == "all"].set_index("regime").rho_mean
add("original canary: target shuffled within domain (FAILED)", "M1", "1 seed (single value)", o, list(o.abs().loc[REGS] <= LIMIT))
# 2. M1 centred canary and 3. M1 global permutation, from the round-2 file
for key, name in (("centred", "centred canary (target centred per domain, then shuffled)"), ("global permutation", "global permutation of the target (post-hoc diagnostic)")):
    runs = r2[r2.run.str.contains(key)]; ps, ac = runs[runs.kind == "per seed"], runs[runs.kind == "across seeds"].set_index("regime")
    P = ps.pivot(index="seed", columns="regime", values="rho_mean")[REGS]
    for sd_, row in P.iterrows(): add(name, "M1", f"seed {int(sd_)}", row)
    stats_rows(name, "M1", P, ac, ac.limit_met.astype(bool).loc[REGS].to_numpy(), "")
# 4. M1 domain-mean target (1 seed, no seed rule)
d1 = ds[ds.run.str.contains("domain-mean")].set_index("regime").rho_mean
add("domain-mean target (post-hoc diagnostic, 1 seed)", "M1", "1 seed (single value)", d1, list(d1.abs().loc[REGS] <= LIMIT))
# 5. M2 centred canary: 5 seeds, official rule on the first 3
ps, ac = m5[m5.kind == "per seed"], m5[m5.kind == "across seeds"]
P = ps.pivot(index="seed", columns="regime", values="rho_mean")[REGS]; off = ps.drop_duplicates("seed").set_index("seed").official.astype(bool)
name = "centred canary (target centred per domain, then shuffled)"
for sd_, row in P.iterrows(): add(name, "M2", f"seed {int(sd_)} " + ("(official)" if off[sd_] else "(post-hoc extra)"), row)
a3, a5 = ac[ac.seeds_used == "3 official seeds"].set_index("regime"), ac[ac.seeds_used == "5 seeds (post-hoc)"].set_index("regime")
stats_rows(name, "M2", P[off.reindex(P.index).to_numpy()], a3, a3.within_0_03.astype(bool).loc[REGS].to_numpy(), " (official; the limit applies)")
stats_rows(name, "M2", P, a5, a5.within_0_03.astype(bool).loc[REGS].to_numpy(), " (post-hoc; no rule)")
m2off = m2c[(m2c.kind == "across seeds")].set_index("regime"); check((m2off.limit_met.astype(bool).loc[REGS].to_numpy() == a3.within_0_03.astype(bool).loc[REGS].to_numpy()).all(), "m2_centred_canary.csv and m2_centred_canary_5seed.csv disagree on the official limit flags")
show(pd.DataFrame(rows).set_index(["check", "model", "run / seed"]),
     "Mean per-domain Spearman rho against the TRUE scores of a model trained on a destroyed target (all variants, development set, 56 domains; expected about 0). LIMIT 0.03 applies to the absolute value of the MEAN over seeds; this mean-over-seeds rule was introduced after the original M1 canary failed. "
     "The original M1 canary stays FAILED; M2's official 3-seed centred canary is NOT met in A and B; the 5-seed read is post-hoc, adds no new limit and does not replace the official result; a leak smaller than about the standard error cannot be detected. "
     "Flags: saved in the files for the across-seed rows (checked here against |mean| <= 0.03); for the single-value rows computed here from the saved value. The seeds themselves are the shuffle seeds of the diagnostics.")
'''

T4_RUNS = r'''
rc = load("m1_run_counts.csv")
check((rc.tuning_fits == 32 * rc.outer_fold_runs).all() and (rc.member_fits == 10 * rc.model_seeds * rc.outer_fold_runs).all(), "tuning or member fit counts are not 32 and 10 per seed per outer-fold run")
g = rc.groupby("group", sort=False).agg(runs_listed=("tag", "count"), outer_fold_runs=("outer_fold_runs", "sum"), tuning_fits=("tuning_fits", "sum"), member_fits=("member_fits", "sum"))
g.loc["TOTAL"] = g.sum()
check(int(g.loc["TOTAL", "outer_fold_runs"]) == int(FACTS["runs_total"]), "total number of outer-fold runs differs from the first-cell figure")
show(g.astype(int), "OUTER-FOLD RUN COUNT. One outer-fold run = one regime x outer-fold training (32 inner tuning fits plus 10 bootstrap members per model seed; checked above). Real runs, the original canary and the post-hoc diagnostics are counted in separate rows; the full-development fits for the sealed predictions are not outer-fold runs and are not in this count.")
'''

T5 = r'''
m1p, m2p, m1m, m2m, m1f = load("m1_per_domain.csv"), load("m2_per_domain.csv"), load("m1_metrics.csv"), load("m2_metrics.csv"), load("m1_folds.csv")
o1, o2 = load("m1_oof_predictions.csv", usecols=["regime", "domain", "outer_fold"]), load("m2_oof_predictions.csv", usecols=["regime", "domain", "outer_fold"])
fold = {}
for nm, o in (("M1", o1), ("M2", o2)):
    c = o[o.regime == "C_primary"].drop_duplicates(["domain", "outer_fold"])
    check(c.domain.is_unique and len(c) == 56, f"{nm}: a development domain is in more than one C primary fold")
    fold[nm] = c.set_index("domain").outer_fold.sort_index()
check(fold["M1"].equals(fold["M2"]), "M1 and M2 files give different C primary folds")
fold = fold["M1"]
cf = m1f[m1f.regime == "C_primary"].set_index("outer_fold")
bundle_fold = int(cf[cf.holds_13_domain_bundle].index[0])
check(fold.value_counts().sort_index().tolist() == cf.domains.sort_index().tolist(), "domains per C primary fold differ from m1_folds.csv")
check(int((fold == bundle_fold).sum()) == int(cf.loc[bundle_fold, "bundle13_domains_in_fold"]), "the 13-domain bundle fold does not hold 13 bundle domains")
def col(p, m, reg):
    d = p[(p.regime == reg) & (p["subset"] == "all")].set_index("domain").rho
    check(len(d) == 56 and d.notna().all() and d.between(-1, 1).all(), f"{m} {reg}: per-domain rho missing or out of range")
    ref = (m1m if m == "M1" else m2m).query("regime == @reg and subset == 'all'").rho_mean.iloc[0]
    check(close(d.mean(), ref), f"{m} {reg}: mean of the per-domain file differs from the metrics file"); return d
T = pd.DataFrame({"C primary fold": [f"{int(fold[d])}" + ("*" if fold[d] == bundle_fold else "") for d in sorted(fold.index)]}, index=sorted(fold.index))
nA = m1p[(m1p.regime == "A") & (m1p["subset"] == "all")].set_index("domain").n; T.insert(0, "variants (A)", nA.reindex(T.index).astype(int))
for m, p in (("M1", m1p), ("M2", m2p)):
    for reg, lab in zip(REGS, ["A", "B", "C primary"]): T[f"{m} {lab}"] = col(p, m, reg).reindex(T.index).map(f3)
T.index.name = "domain"
show(T, "Development set, out-of-fold, all variants, per-domain Spearman rho (all-domain estimator: rho over all of the domain's out-of-fold variants) for the 56 development domains. 'C primary fold' = the outer fold in which the domain was held out (each domain is in exactly one); * = fold 4, which holds the largest bundle "
        f"({int((fold == bundle_fold).sum())} domains). The columns average to the all-domain means of Table 1 (checked). M2 carries the ESM-2 pretraining-overlap limit and fails its centred canary in A and B (Table 4).")
'''

T_END = r'''
print("Files read by this notebook (all in results/):")
for n in sorted(FILES_READ): print("  results/" + n)
check(not any("held" in n for n in FILES_READ), "a held-out identifier file was read")
print(f"{len(FILES_READ)} files; no file outside results/ and no sealed identifier file.")
'''

MD = {
 "t1": "## Table 1: mean per-domain Spearman rho by model, with the five outer folds (development set, out-of-fold)\nSource files are printed under the table.",
 "t2": "## Table 2: estimators, spread across domains and the development leakage gap\nThe gap is the development A minus C primary gap with the interval saved in the files. Source files are printed under the table.",
 "t3": "## Table 3: the sealed set (scored once; separate from Tables 1, 2, 4, 5)\nTables S1, S2 and S3 as plan section 6k(c) specifies, from the saved sealed-scoring outputs. **No development column, no leakage gap and no comparison with other papers appear here.**",
 "t4": "## Table 4: canary and diagnostic results, per seed and mean, and the outer-fold run count\nA canary trains the pipeline on a destroyed target and scores it against the true scores; it should give about 0. Limit 0.03 on the absolute mean over seeds.",
 "t5": "## Table 5: per-domain rho for the 56 development domains (M1 and M2; regimes A, B, C primary)\nThe C primary outer fold of each domain is marked; the fold with * holds the largest bundle.",
}

# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
def md_cell(src): return {"cell_type": "markdown", "metadata": {}, "source": src.splitlines(keepends=True)}
def code_cell(src): return {"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [], "source": src.strip("\n").splitlines(keepends=True)}

def run_cells(cells, cwd, label):
    """Execute the code cells in order in one namespace (a minimal stand-in for a kernel); returns the text output of each code cell and the list of files opened."""
    ns, outs, opened = {"__name__": "__notebook__"}, [], []
    old_cwd, real_open, real_io_open = os.getcwd(), builtins.open, io.open
    def rec(f):
        if isinstance(f, (str, os.PathLike)): opened.append(os.path.abspath(os.fspath(f)))
    def open_(f, *a, **k): rec(f); return real_open(f, *a, **k)
    def io_open_(f, *a, **k): rec(f); return real_io_open(f, *a, **k)
    os.chdir(cwd); builtins.open, io.open = open_, io_open_
    try:
        for i, c in enumerate(cells):
            if c["cell_type"] != "code": continue
            buf = io.StringIO()
            try:
                with contextlib.redirect_stdout(buf): exec(compile("".join(c["source"]), f"<cell {i}>", "exec"), ns)
            except BaseException:
                sys.stdout.write(buf.getvalue()); print(f"\nRUN {label}: cell {i} FAILED"); traceback.print_exc(); raise SystemExit(1)
            outs.append((i, buf.getvalue()))
    finally:
        builtins.open, io.open = real_open, real_io_open; os.chdir(old_cwd)
    res = str(ROOT / "results"); prefixes = (res, sys.prefix, sys.base_prefix, "/dev/", "/proc/")
    stray = sorted({p for p in opened if not p.startswith(prefixes)})
    return outs, stray

def main():
    no_sealed.install()
    (ROOT / "notebooks").mkdir(exist_ok=True)
    os.chdir(ROOT / "notebooks"); g = {"__name__": "__notebook__"}; exec(compile(PRELUDE, "<prelude>", "exec"), g); F = g["derive_facts"]()      # facts for the first cell: the prelude run once from notebooks/
    cells = [md_cell(cell0(F)), code_cell(PRELUDE + SETUP_TAIL.replace("@@EXPECTED@@", json.dumps(F, indent=1, ensure_ascii=False)))]
    cells += [md_cell(MD["t1"]), code_cell(T1), md_cell(MD["t2"]), code_cell(T2), md_cell(MD["t3"]), code_cell(T3_FACTS), code_cell(T3_S1), code_cell(T3_S2), code_cell(T3_S3),
              md_cell(MD["t4"]), code_cell(T4), code_cell(T4_RUNS), md_cell(MD["t5"]), code_cell(T5), md_cell("## Files read"), code_cell(T_END)]
    outs_nb, stray1 = run_cells(cells, ROOT / "notebooks", "from notebooks/")
    outs_root, stray2 = run_cells(cells, ROOT, "from the repository root")
    if outs_nb != outs_root: print("RUN FAILED: the outputs from notebooks/ and from the repository root differ"); raise SystemExit(1)
    if stray1 or stray2: print("RUN FAILED: files outside results/ were opened:", stray1 + stray2); raise SystemExit(1)
    for i, text in outs_nb: cells[i]["outputs"] = [{"output_type": "stream", "name": "stdout", "text": text.splitlines(keepends=True)}] if text else []; cells[i]["execution_count"] = i
    nb = {"cells": cells, "metadata": {"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"}, "language_info": {"name": "python"},
          "outputs_note": "Text outputs were produced by src/build_notebook.py (a plain runner of the code cells, not a Jupyter kernel); running the notebook in Jupyter shows the tables as HTML."}, "nbformat": 4, "nbformat_minor": 4}
    NB.write_text(json.dumps(nb, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    # re-read the saved file and run it again from its own contents
    saved = json.loads(NB.read_text(encoding="utf-8")); assert saved["nbformat"] == 4 and all(set(c) >= {"cell_type", "metadata", "source"} for c in saved["cells"])
    outs3, stray3 = run_cells(saved["cells"], ROOT / "notebooks", "saved file")
    if outs3 != outs_nb or stray3: print("RUN FAILED: the saved notebook does not reproduce its stored outputs"); raise SystemExit(1)
    print(f"wrote {NB.relative_to(ROOT)}: {len(cells)} cells ({sum(c['cell_type'] == 'code' for c in cells)} code); executed 3 times (from notebooks/, from the repository root, from the saved file): no error, identical outputs, no file outside results/ opened")
    for i, text in outs_nb[:1]: print(f"\n--- output of cell {i} ---\n{text}")

def self_test():
    """Run the SAVED notebook against a temporary copy of results/ (symlinks; the real files are never changed) with one source file removed or one number altered; each must stop the notebook with a clear error."""
    import tempfile, shutil
    cells = json.loads(NB.read_text(encoding="utf-8"))["cells"]; res = ROOT / "results"; ok_all = True
    def scenario(name, expect, remove=None, edit=None):
        nonlocal ok_all
        with tempfile.TemporaryDirectory() as td:
            tres = pathlib.Path(td) / "results"; tres.mkdir()
            for f in res.iterdir():
                if f.name == remove: continue
                (tres / f.name).symlink_to(f)
            if edit:
                fname, a, b = edit; (tres / fname).unlink(); t = (res / fname).read_text(); assert a in t, f"self-test edit not found in {fname}"; (tres / fname).write_text(t.replace(a, b, 1))
            err, out = io.StringIO(), io.StringIO()
            try:
                with contextlib.redirect_stderr(err), contextlib.redirect_stdout(out): run_cells(cells, td, name)
                raised = False
            except SystemExit: raised = True
            text = err.getvalue() + out.getvalue(); hit = raised and expect in text
            ok_all &= (hit if expect else (not raised)); print(f"  [{'PASS' if (hit if expect else not raised) else 'FAIL'}] {name}" + (f"  (stopped with: {expect})" if expect else "  (runs to the end)"))
    print("self-test of the notebook's failure behaviour (temporary copy of results/; real files untouched):")
    scenario("unchanged copy of results/", None)
    scenario("a source file is missing (m1_folds.csv)", "source file missing: results/m1_folds.csv", remove="m1_folds.csv")
    scenario("a number is altered in model_comparison.csv (M2 regime B all-domain mean)", "TRACE CHECK FAILED", edit=("model_comparison.csv", "0.6920", "0.6930"))
    scenario("a sealed value is altered in sealed_report.md", "TRACE CHECK FAILED", edit=("sealed_report.md", "+0.691 (0.147)", "+0.690 (0.147)"))
    scenario("final_eval_sealed.csv no longer matches the hash in the run log", "TRACE CHECK FAILED", edit=("final_eval_sealed.csv", "M1,all,A,AMFR_HUMAN,28,0.8188", "M1,all,A,AMFR_HUMAN,28,0.8189"))
    scenario("a canary per-seed value is altered (m2_centred_canary_5seed.csv)", "TRACE CHECK FAILED", edit=("m2_centred_canary_5seed.csv", "-0.0412992", "-0.0402992"))
    print("ALL SELF-TESTS PASSED" if ok_all else "SOME SELF-TEST FAILED"); return 0 if ok_all else 1

if __name__ == "__main__":
    if "--self-test" in sys.argv: no_sealed.install(); sys.exit(self_test())
    main()

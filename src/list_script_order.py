"""Write the run guide for the scripts in src/: docs/script_order.md and results/script_order.csv.

What:    lists every script of src/ that is part of the repository, grouped by pipeline stage and in the order the stages are run, with a one-line purpose and the files each script
         writes. The purpose and output texts are kept in STAGES below; the script checks that every script in src/ appears exactly once, that no script named here is missing, and that every
         listed output path under results/, viewer/, docs/ or notebooks/ exists in the repository (paths with a <placeholder> are checked by their folder).
Inputs:  src/*.py (names only), the repository file list (through git).
Outputs: docs/script_order.md (the run guide), results/script_order.csv (stage, order, script, purpose, output), results/logs/list_script_order.txt.
Run:     python -I src/list_script_order.py
Test:    python -I src/list_script_order.py --self-test
"""
import sys, csv, argparse, subprocess, pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
LIB = "Library, imported by other scripts (no command line). "

INTRO = """# Script order

Run each script from the repository root with the project's Python environment, for example `python -I src/inventory.py`. The stages below are in the order the pipeline is run, and a script reads files that earlier stages write. Raw inputs (`data/raw/`) and derived tables (`data/processed/`) are not in the repository; the header of each script lists its inputs and options (`Run:` or `Usage:` line). Most scripts also save their printout in `results/logs/<script>.txt`.

Two scripts must not be run again: `src/seal_heldout.py` makes the sealed draw once, and `src/final_eval.py` scores the sealed set once and refuses a second run. Their saved outputs are in `results/`. `src/config.py` holds the constants shared by all scripts and needs no command.
"""

STAGES = [
 ("1. Data tables and checks", [
  ("config", LIB + "Constants shared by all scripts: paths, seeds, limits and the frozen file hashes.", "none"),
  ("load", LIB + "Loads and filters the Tsuboyama 2023 assays of ProteinGym.", "none"),
  ("inventory", "Inventories the assays, classifies the mutants and writes the single-substitution table.", "data/processed/inventory.csv, data/processed/single_substitutions.csv.gz"),
  ("flags", "Flags variants near the assay limits.", "data/processed/variant_flags.csv"),
  ("zip_remote_list", "Lists the members of a remote zip file with HTTP range requests (reads the central directory only).", "printout only"),
  ("zip_remote_fetch", "Fetches one member of a remote zip file by HTTP range request and inflates it locally.", "the fetched member, in the folder given on the command line"),
  ("match_wt_dg", "Matches the 64 domains to the Zenodo domain list by wild-type sequence and compares the wild-type stability with the score floor.", "data/processed/wt_dg_by_domain.csv"),
  ("fig5_mismatch_report", "Reports where the rows that differ from the published Fig5 values concentrate.", "results/fig5_mismatch_by_domain.csv, results/fig5_mismatch_by_mutant_aa.csv, results/fig5_mismatch_summary.csv"),
 ]),
 ("2. Structures", [
  ("fetch_structures", "Downloads the PDB entry named by each assay from RCSB.", "data/processed/structure_fetch_log.csv"),
  ("mapping", "Maps assay positions to PDB residues by sequence alignment.", "data/processed/position_maps.csv, data/processed/mapping_summary.csv"),
  ("qa_structures", "Checks each position map, the experiment type of each structure and which domains pass.", "data/processed/mapping_summary.csv"),
  ("trim_structures", "Writes the trimmed structure copies used by the viewer.", "viewer/structures/<PDB>.pdb, results/structure_trim.csv"),
 ]),
 ("3. Domain labels and sequence identity", [
  ("fetch_families", "Downloads family and fold annotation for the 64 domains from public EBI and UniProt services.", "data/processed/families_fetch_log.csv"),
  ("fetch_clans", "Downloads the Pfam clan of every Pfam family found in the constructs from InterPro.", "cached raw JSON in data/raw/"),
  ("label_domains", "Parses the cached annotation into one label table per domain.", "data/processed/domain_labels.csv"),
  ("label_groups", "Groups domains by shared Pfam family, Pfam clan, CATH topology, CATH superfamily and SCOP fold.", "results/label_shared_groups.csv, results/label_group_summary.csv, results/label_fold_preview.csv"),
  ("identity", "Computes pairwise global sequence identity of the 64 domains and a shuffled-sequence null.", "data/processed/pairwise_identity.csv, results/null_identity.csv.gz"),
  ("clusters", "Clusters domains by identity threshold, checks chaining, previews fold sizes and plots real against null identity.", "results/cluster_summary.csv, results/fold_preview.csv, results/figures/identity_vs_null.png"),
  ("nearest_identity", "Computes the identity of every held-out domain to its nearest training domain.", "results/nearest_identity.csv, results/nearest_identity_summary.csv"),
  ("nearest_identity_null", "Computes a shuffled reference for the nearest-training-domain identity.", "results/nearest_identity_null_dist.csv.gz, results/nearest_identity_null_summary.csv, results/nearest_identity_null_domains.csv"),
 ]),
 ("4. Splits and the sealed set", [
  ("split_tools", LIB + "Split logic shared by the sealed draw and the development splits.", "none"),
  ("no_sealed", LIB + "Guard that makes the sealed identifier file unreadable from development and baseline code.", "none"),
  ("seal_heldout", "Draws the sealed set once (regime C bundles and random variants) and writes the development set. Run once.", "data/processed/dev_set.csv, results/sealed_summary.csv, results/sealed_per_domain.csv, results/sealed_bundles.csv"),
  ("dev_splits", "Builds the cross-validation regimes A, B and C on the development set only.", "data/processed/dev_splits.csv, results/dev_fold_table.csv, results/dev_components.csv"),
  ("check_splits_independent", "Independent audit of the sealed set and the development splits.", "printout only"),
  ("sealed_vs_dev_descriptive", "Describes the sealed set against the development set (variants, length, labels).", "results/sealed_vs_dev_per_domain.csv, results/sealed_vs_dev_summary.csv"),
  ("write_plan", "Writes the analysis plan from saved outputs.", "docs/analysis_plan.md"),
 ]),
 ("5. Baselines", [
  ("baselines", LIB + "Baseline predictions B0, B1, B2, random and position mean.", "none"),
  ("baseline_metrics", "Per-domain Spearman rho and top-10% recall for the baselines.", "results/baselines_metrics.csv, results/baselines_per_domain.csv"),
  ("baseline_bootstrap", "Leakage gap of the baselines (regime A minus regime C) with a paired bootstrap over domains.", "results/baselines_leakage_gap.csv"),
  ("baseline_figure", "Leakage comparison figure for the baselines.", "results/figures/baselines_leakage.png"),
  ("evaluate", "Runs baseline_metrics.py, baseline_bootstrap.py and baseline_figure.py in order.", "the outputs of those three scripts"),
  ("baselines_folds", "Fold-level results for the baselines.", "results/baselines_folds.csv"),
  ("compare_baselines", "Compares the baseline results on the first draft splits, the first development set and the current development set.", "results/baselines_old_vs_new.csv, results/baselines_gap_old_vs_new.csv"),
 ]),
 ("6. Model M1 (17 features)", [
  ("features", "Builds the 17 M1 features for every single substitution from sequence and structure.", "data/processed/features.csv, results/features_missing.csv"),
  ("train_m1", "Trains M1 (gradient boosting with a bootstrap ensemble) on the development set and writes out-of-fold predictions.", "results/m1_oof_predictions.csv, results/m1_tuning.csv"),
  ("eval_m1", "Evaluates the M1 out-of-fold predictions: per-domain rho, top-10% recall, folds and leakage gap.", "results/m1_metrics.csv, results/m1_per_domain.csv, results/m1_folds.csv, results/m1_leakage_gap.csv"),
  ("uncertainty_m1", "Tests whether the M1 ensemble spread is related to the error.", "results/m1_uncertainty.csv, results/m1_uncertainty_deciles.csv"),
  ("count_m1_runs", "Counts every outer-fold M1 run from the saved result files.", "results/m1_run_counts.csv"),
  ("feature_provenance", "Records the provenance of the 17 M1 and 9 M2 features and checks that none reads the measured score.", "results/feature_provenance.csv, results/feature_domain_identification.csv"),
 ]),
 ("7. Model M2 (M1 plus ESM-2 features)", [
  ("embed_wt", "Computes the ESM-2 35M wild-type features, one pass per domain, and caches them.", "data/processed/esm2_cache/, results/esm2_model_record.csv"),
  ("features_m2", "Builds the M2 features: the 17 M1 features plus 9 ESM-2 features.", "data/processed/features_m2.csv, results/features_m2_report.csv"),
  ("train_m2", "Trains M2 on the development set and writes out-of-fold predictions.", "results/m2_oof_predictions.csv, results/m2_tuning.csv"),
  ("eval_m2", "Evaluates the M2 out-of-fold predictions with the same code as M1.", "results/m2_metrics.csv, results/m2_per_domain.csv, results/m2_folds.csv, results/m2_leakage_gap.csv"),
 ]),
 ("8. Diagnostics", [
  ("diag_common", LIB + "Shared M1 pipeline for the diagnostics.", "none"),
  ("diag_domain_mean", "Diagnostic 1: predicts with the domain-mean target.", "results/m1_diag_domainmean_oof_predictions.csv, results/m1_diag_domainmean_tuning.csv"),
  ("diag_global_permutation", "Diagnostic 2: fits M1 on a globally permuted target.", "results/m1_diag_globalperm_oof_predictions.csv, results/m1_diag_globalperm_tuning.csv"),
  ("diag_report", "Reports diagnostics 1 and 2.", "results/m1_diagnostics_summary.csv"),
  ("diag_centred_canary", "Centred canary for M1: the same pipeline on a target centred within each domain.", "results/m1_diag_centred_s<seed>_oof_predictions.csv"),
  ("diag_report2", "Reports the centred canary for M1 per seed and across seeds.", "results/m1_diagnostics_round2.csv"),
  ("diag_centred_canary_m2", "Centred canary for M2.", "results/m2_diag_centred_s<seed>_oof_predictions.csv"),
  ("canary_report_m2", "Reports the M2 centred canary per seed and across seeds.", "results/m2_centred_canary.csv"),
  ("canary_report_m2_5seed", "Reports the M2 centred canary over five seeds.", "results/m2_centred_canary_5seed.csv"),
 ]),
 ("9. Model comparison and main figure", [
  ("compare_models", "Writes one comparison table of baselines, M1 and M2 from saved results.", "results/model_comparison.csv"),
  ("check_fold_ranges", "Checks the fold-level ranges in the comparison table against the all-domain means.", "results/fold_range_check.csv"),
  ("main_figure", "Draws the main figure and saves every plotted value.", "results/figures/main_leakage.png, results/figures/main_leakage_values.csv"),
 ]),
 ("10. Sealed set", [
  ("predict_sealed", "Fits M1 or M2 on the full development set with the frozen settings and predicts every variant outside it.", "results/sealed_predictions_m1.csv, results/sealed_predictions_m2.csv"),
  ("final_eval", "Scores M1 and M2 on the sealed set once. Run once; it refuses a second run.", "results/final_eval_sealed.csv, results/final_eval_summary.csv"),
  ("report_sealed", "Writes the sealed-set tables S1 to S3 and the facts that go with them.", "results/sealed_report.md"),
 ]),
 ("11. Viewer", [
  ("export_json", "Exports the viewer data for the domains (use --all for all 64).", "viewer/data/index.json, viewer/data/<domain>.json, viewer/structures/<PDB>.pdb"),
  ("export_glossary", "Writes the viewer text that is not in the domain files: introduction, key, colour options, legend and definitions.", "viewer/data/glossary.json"),
  ("export_ranking", "Writes the numbers of the viewer's ranking panels.", "viewer/data/ranking.json"),
  ("export_validation", "Writes the numbers of the viewer's validation panel.", "viewer/data/validation.json"),
  ("check_export", "Checks the exported viewer data against the saved results.", "results/logs/check_export.txt"),
  ("check_empty_positions", "Explains why a position has no shown variant.", "results/empty_positions.csv"),
  ("test_viewer_linking", "Tests the link between the sequence strip and the 3D view in headless Chrome.", "results/test_viewer_linking.csv"),
  ("test_viewer_table", "Tests the substitution table for every position of all 64 domains in headless Chrome.", "results/test_viewer_table.csv"),
  ("test_viewer_ranking", "Tests the ranking panels and the legend under the strip in headless Chrome.", "results/test_viewer_ranking.csv, results/test_viewer_legend.csv"),
  ("test_viewer_validation", "Tests the validation panel in headless Chrome.", "results/test_viewer_validation.csv"),
  ("test_viewer_panel", "Tests that the selected-position panel shows the same values as the data files.", "results/test_viewer_panel.csv"),
  ("audit_traceability", "Traces every number the viewer shows to a saved file.", "results/traceability.csv"),
 ]),
 ("12. Notebook, README and reproducibility checks", [
  ("build_notebook", "Builds the results notebook: tables 1 to 5 with their source files named.", "notebooks/results_overview.ipynb"),
  ("check_readme", "Checks the README against the project files.", "results/logs/check_readme.txt"),
  ("check_fresh_copy", "Copies the repository files to a new folder and checks that the main figure rebuilds there with the same plotted values.", "results/logs/check_fresh_copy.txt"),
  ("list_script_order", "Writes this run guide.", "docs/script_order.md, results/script_order.csv"),
 ]),
]


def rows():
    out, n = [], 0
    for stage, items in STAGES:
        for name, purpose, outputs in items:
            n += 1; out.append(dict(stage=stage, order=n, script=f"src/{name}.py", purpose=purpose, outputs=outputs))
    return out


def upload_scripts(root):
    ls = subprocess.run(["git", "ls-files", "--cached", "--others", "--exclude-standard", "src"], cwd=root, capture_output=True, text=True, check=True).stdout.split("\n")
    return sorted(pathlib.Path(p).stem for p in ls if p.startswith("src/") and p.endswith(".py") and "/" not in p[4:])


def problems(root):
    """Every script listed once, none missing, and every listed output path (outside data/) found in the repository."""
    bad, R = [], rows(); listed = [r["script"][4:-3] for r in R]; have = upload_scripts(root)
    bad += [f"listed twice: {n}" for n in sorted({n for n in listed if listed.count(n) > 1})]
    bad += [f"in src/ but not listed: {n}" for n in have if n not in listed]
    bad += [f"listed but not in src/: {n}" for n in listed if n not in have]
    for r in R:
        for o in [x.strip() for x in r["outputs"].split(",")]:
            if not o.startswith(("results/", "viewer/", "docs/", "notebooks/")): continue
            p = o.split("<")[0]
            if not ((root / o).exists() if "<" not in o else (root / p).parent.exists()): bad.append(f"{r['script']}: output not found: {o}")
    return bad


def write(root):
    R = rows()
    with open(root / "results" / "script_order.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["stage", "order", "script", "purpose", "output"])
        for r in R: w.writerow([r["stage"], r["order"], r["script"], r["purpose"], r["outputs"]])
    md = [INTRO]
    for stage, _ in STAGES:
        md += ["", f"## {stage}", "", "| # | Script | What it does | Output |", "|---|---|---|---|"]
        md += [f"| {r['order']} | `{r['script']}` | {r['purpose']} | {r['outputs']} |" for r in R if r["stage"] == stage]
    text = "\n".join(md) + "\n"
    (root / "docs" / "script_order.md").write_text(text)
    return text


def self_test():
    ok_cov = problems(ROOT) == []
    text = write(ROOT); sealed = "sealed" + "_held" + "out"
    ok_clean = sealed not in text and "Day " not in text and "owner" not in text.lower()
    n = len(rows())
    for name, ok in [("every script in src/ listed once, no missing script, every listed output found", ok_cov), ("the run guide names no sealed file and holds no schedule label", ok_clean)]: print(("ok    " if ok else "FAIL  ") + name)
    print(f"{n} scripts in {len(STAGES)} stages")
    if not (ok_cov and ok_clean): print("\n".join(problems(ROOT))); sys.exit(1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--self-test", action="store_true"); a = ap.parse_args()
    if a.self_test: self_test()
    else:
        bad = problems(ROOT)
        if bad: print("\n".join(bad)); sys.exit(1)
        write(ROOT); print(f"wrote docs/script_order.md and results/script_order.csv: {len(rows())} scripts in {len(STAGES)} stages")

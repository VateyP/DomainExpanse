# Script order

Run each script from the repository root with the project's Python environment, for example `python -I src/inventory.py`. The stages below are in the order the pipeline is run, and a script reads files that earlier stages write. Raw inputs (`data/raw/`) and derived tables (`data/processed/`) are not in the repository; the header of each script lists its inputs and options (`Run:` or `Usage:` line). Most scripts also save their printout in `results/logs/<script>.txt`.

Two scripts must not be run again: `src/seal_heldout.py` makes the sealed draw once, and `src/final_eval.py` scores the sealed set once and refuses a second run. Their saved outputs are in `results/`. `src/config.py` holds the constants shared by all scripts and needs no command.


## 1. Data tables and checks

| # | Script | What it does | Output |
|---|---|---|---|
| 1 | `src/config.py` | Library, imported by other scripts (no command line). Constants shared by all scripts: paths, seeds, limits and the frozen file hashes. | none |
| 2 | `src/load.py` | Library, imported by other scripts (no command line). Loads and filters the Tsuboyama 2023 assays of ProteinGym. | none |
| 3 | `src/inventory.py` | Inventories the assays, classifies the mutants and writes the single-substitution table. | data/processed/inventory.csv, data/processed/single_substitutions.csv.gz |
| 4 | `src/flags.py` | Flags variants near the assay limits. | data/processed/variant_flags.csv |
| 5 | `src/zip_remote_list.py` | Lists the members of a remote zip file with HTTP range requests (reads the central directory only). | printout only |
| 6 | `src/zip_remote_fetch.py` | Fetches one member of a remote zip file by HTTP range request and inflates it locally. | the fetched member, in the folder given on the command line |
| 7 | `src/match_wt_dg.py` | Matches the 64 domains to the Zenodo domain list by wild-type sequence and compares the wild-type stability with the score floor. | data/processed/wt_dg_by_domain.csv |
| 8 | `src/fig5_mismatch_report.py` | Reports where the rows that differ from the published Fig5 values concentrate. | results/fig5_mismatch_by_domain.csv, results/fig5_mismatch_by_mutant_aa.csv, results/fig5_mismatch_summary.csv |

## 2. Structures

| # | Script | What it does | Output |
|---|---|---|---|
| 9 | `src/fetch_structures.py` | Downloads the PDB entry named by each assay from RCSB. | data/processed/structure_fetch_log.csv |
| 10 | `src/mapping.py` | Maps assay positions to PDB residues by sequence alignment. | data/processed/position_maps.csv, data/processed/mapping_summary.csv |
| 11 | `src/qa_structures.py` | Checks each position map, the experiment type of each structure and which domains pass. | data/processed/mapping_summary.csv |
| 12 | `src/trim_structures.py` | Writes the trimmed structure copies used by the viewer. | viewer/structures/<PDB>.pdb, results/structure_trim.csv |

## 3. Domain labels and sequence identity

| # | Script | What it does | Output |
|---|---|---|---|
| 13 | `src/fetch_families.py` | Downloads family and fold annotation for the 64 domains from public EBI and UniProt services. | data/processed/families_fetch_log.csv |
| 14 | `src/fetch_clans.py` | Downloads the Pfam clan of every Pfam family found in the constructs from InterPro. | cached raw JSON in data/raw/ |
| 15 | `src/label_domains.py` | Parses the cached annotation into one label table per domain. | data/processed/domain_labels.csv |
| 16 | `src/label_groups.py` | Groups domains by shared Pfam family, Pfam clan, CATH topology, CATH superfamily and SCOP fold. | results/label_shared_groups.csv, results/label_group_summary.csv, results/label_fold_preview.csv |
| 17 | `src/identity.py` | Computes pairwise global sequence identity of the 64 domains and a shuffled-sequence null. | data/processed/pairwise_identity.csv, results/null_identity.csv.gz |
| 18 | `src/clusters.py` | Clusters domains by identity threshold, checks chaining, previews fold sizes and plots real against null identity. | results/cluster_summary.csv, results/fold_preview.csv, results/figures/identity_vs_null.png |
| 19 | `src/nearest_identity.py` | Computes the identity of every held-out domain to its nearest training domain. | results/nearest_identity.csv, results/nearest_identity_summary.csv |
| 20 | `src/nearest_identity_null.py` | Computes a shuffled reference for the nearest-training-domain identity. | results/nearest_identity_null_dist.csv.gz, results/nearest_identity_null_summary.csv, results/nearest_identity_null_domains.csv |

## 4. Splits and the sealed set

| # | Script | What it does | Output |
|---|---|---|---|
| 21 | `src/split_tools.py` | Library, imported by other scripts (no command line). Split logic shared by the sealed draw and the development splits. | none |
| 22 | `src/no_sealed.py` | Library, imported by other scripts (no command line). Guard that makes the sealed identifier file unreadable from development and baseline code. | none |
| 23 | `src/seal_heldout.py` | Draws the sealed set once (regime C bundles and random variants) and writes the development set. Run once. | data/processed/dev_set.csv, results/sealed_summary.csv, results/sealed_per_domain.csv, results/sealed_bundles.csv |
| 24 | `src/dev_splits.py` | Builds the cross-validation regimes A, B and C on the development set only. | data/processed/dev_splits.csv, results/dev_fold_table.csv, results/dev_components.csv |
| 25 | `src/check_splits_independent.py` | Independent audit of the sealed set and the development splits. | printout only |
| 26 | `src/sealed_vs_dev_descriptive.py` | Describes the sealed set against the development set (variants, length, labels). | results/sealed_vs_dev_per_domain.csv, results/sealed_vs_dev_summary.csv |
| 27 | `src/write_plan.py` | Writes the analysis plan from saved outputs. | docs/analysis_plan.md |

## 5. Baselines

| # | Script | What it does | Output |
|---|---|---|---|
| 28 | `src/baselines.py` | Library, imported by other scripts (no command line). Baseline predictions B0, B1, B2, random and position mean. | none |
| 29 | `src/baseline_metrics.py` | Per-domain Spearman rho and top-10% recall for the baselines. | results/baselines_metrics.csv, results/baselines_per_domain.csv |
| 30 | `src/baseline_bootstrap.py` | Leakage gap of the baselines (regime A minus regime C) with a paired bootstrap over domains. | results/baselines_leakage_gap.csv |
| 31 | `src/baseline_figure.py` | Leakage comparison figure for the baselines. | results/figures/baselines_leakage.png |
| 32 | `src/evaluate.py` | Runs baseline_metrics.py, baseline_bootstrap.py and baseline_figure.py in order. | the outputs of those three scripts |
| 33 | `src/baselines_folds.py` | Fold-level results for the baselines. | results/baselines_folds.csv |
| 34 | `src/compare_baselines.py` | Compares the baseline results on the first draft splits, the first development set and the current development set. | results/baselines_old_vs_new.csv, results/baselines_gap_old_vs_new.csv |

## 6. Model M1 (17 features)

| # | Script | What it does | Output |
|---|---|---|---|
| 35 | `src/features.py` | Builds the 17 M1 features for every single substitution from sequence and structure. | data/processed/features.csv, results/features_missing.csv |
| 36 | `src/train_m1.py` | Trains M1 (gradient boosting with a bootstrap ensemble) on the development set and writes out-of-fold predictions. | results/m1_oof_predictions.csv, results/m1_tuning.csv |
| 37 | `src/eval_m1.py` | Evaluates the M1 out-of-fold predictions: per-domain rho, top-10% recall, folds and leakage gap. | results/m1_metrics.csv, results/m1_per_domain.csv, results/m1_folds.csv, results/m1_leakage_gap.csv |
| 38 | `src/uncertainty_m1.py` | Tests whether the M1 ensemble spread is related to the error. | results/m1_uncertainty.csv, results/m1_uncertainty_deciles.csv |
| 39 | `src/count_m1_runs.py` | Counts every outer-fold M1 run from the saved result files. | results/m1_run_counts.csv |
| 40 | `src/feature_provenance.py` | Records the provenance of the 17 M1 and 9 M2 features and checks that none reads the measured score. | results/feature_provenance.csv, results/feature_domain_identification.csv |

## 7. Model M2 (M1 plus ESM-2 features)

| # | Script | What it does | Output |
|---|---|---|---|
| 41 | `src/embed_wt.py` | Computes the ESM-2 35M wild-type features, one pass per domain, and caches them. | data/processed/esm2_cache/, results/esm2_model_record.csv |
| 42 | `src/features_m2.py` | Builds the M2 features: the 17 M1 features plus 9 ESM-2 features. | data/processed/features_m2.csv, results/features_m2_report.csv |
| 43 | `src/train_m2.py` | Trains M2 on the development set and writes out-of-fold predictions. | results/m2_oof_predictions.csv, results/m2_tuning.csv |
| 44 | `src/eval_m2.py` | Evaluates the M2 out-of-fold predictions with the same code as M1. | results/m2_metrics.csv, results/m2_per_domain.csv, results/m2_folds.csv, results/m2_leakage_gap.csv |

## 8. Diagnostics

| # | Script | What it does | Output |
|---|---|---|---|
| 45 | `src/diag_common.py` | Library, imported by other scripts (no command line). Shared M1 pipeline for the diagnostics. | none |
| 46 | `src/diag_domain_mean.py` | Diagnostic 1: predicts with the domain-mean target. | results/m1_diag_domainmean_oof_predictions.csv, results/m1_diag_domainmean_tuning.csv |
| 47 | `src/diag_global_permutation.py` | Diagnostic 2: fits M1 on a globally permuted target. | results/m1_diag_globalperm_oof_predictions.csv, results/m1_diag_globalperm_tuning.csv |
| 48 | `src/diag_report.py` | Reports diagnostics 1 and 2. | results/m1_diagnostics_summary.csv |
| 49 | `src/diag_centred_canary.py` | Centred canary for M1: the same pipeline on a target centred within each domain. | results/m1_diag_centred_s<seed>_oof_predictions.csv |
| 50 | `src/diag_report2.py` | Reports the centred canary for M1 per seed and across seeds. | results/m1_diagnostics_round2.csv |
| 51 | `src/diag_centred_canary_m2.py` | Centred canary for M2. | results/m2_diag_centred_s<seed>_oof_predictions.csv |
| 52 | `src/canary_report_m2.py` | Reports the M2 centred canary per seed and across seeds. | results/m2_centred_canary.csv |
| 53 | `src/canary_report_m2_5seed.py` | Reports the M2 centred canary over five seeds. | results/m2_centred_canary_5seed.csv |

## 9. Model comparison and main figure

| # | Script | What it does | Output |
|---|---|---|---|
| 54 | `src/compare_models.py` | Writes one comparison table of baselines, M1 and M2 from saved results. | results/model_comparison.csv |
| 55 | `src/check_fold_ranges.py` | Checks the fold-level ranges in the comparison table against the all-domain means. | results/fold_range_check.csv |
| 56 | `src/main_figure.py` | Draws the main figure and saves every plotted value. | results/figures/main_leakage.png, results/figures/main_leakage_values.csv |

## 10. Sealed set

| # | Script | What it does | Output |
|---|---|---|---|
| 57 | `src/predict_sealed.py` | Fits M1 or M2 on the full development set with the frozen settings and predicts every variant outside it. | results/sealed_predictions_m1.csv, results/sealed_predictions_m2.csv |
| 58 | `src/final_eval.py` | Scores M1 and M2 on the sealed set once. Run once; it refuses a second run. | results/final_eval_sealed.csv, results/final_eval_summary.csv |
| 59 | `src/report_sealed.py` | Writes the sealed-set tables S1 to S3 and the facts that go with them. | results/sealed_report.md |

## 11. Viewer

| # | Script | What it does | Output |
|---|---|---|---|
| 60 | `src/export_json.py` | Exports the viewer data for the domains (use --all for all 64). | viewer/data/index.json, viewer/data/<domain>.json, viewer/structures/<PDB>.pdb |
| 61 | `src/export_glossary.py` | Writes the viewer text that is not in the domain files: introduction, key, colour options, legend and definitions. | viewer/data/glossary.json |
| 62 | `src/export_ranking.py` | Writes the numbers of the viewer's ranking panels. | viewer/data/ranking.json |
| 63 | `src/export_validation.py` | Writes the numbers of the viewer's validation panel. | viewer/data/validation.json |
| 64 | `src/check_export.py` | Checks the exported viewer data against the saved results. | results/logs/check_export.txt |
| 65 | `src/check_empty_positions.py` | Explains why a position has no shown variant. | results/empty_positions.csv |
| 66 | `src/test_viewer_linking.py` | Tests the link between the sequence strip and the 3D view in headless Chrome. | results/test_viewer_linking.csv |
| 67 | `src/test_viewer_table.py` | Tests the substitution table for every position of all 64 domains in headless Chrome. | results/test_viewer_table.csv |
| 68 | `src/test_viewer_ranking.py` | Tests the ranking panels and the legend under the strip in headless Chrome. | results/test_viewer_ranking.csv, results/test_viewer_legend.csv |
| 69 | `src/test_viewer_validation.py` | Tests the validation panel in headless Chrome. | results/test_viewer_validation.csv |
| 70 | `src/test_viewer_panel.py` | Tests that the selected-position panel shows the same values as the data files. | results/test_viewer_panel.csv |
| 71 | `src/audit_traceability.py` | Traces every number the viewer shows to a saved file. | results/traceability.csv |

## 12. Notebook, README and reproducibility checks

| # | Script | What it does | Output |
|---|---|---|---|
| 72 | `src/build_notebook.py` | Builds the results notebook: tables 1 to 5 with their source files named. | notebooks/results_overview.ipynb |
| 73 | `src/check_readme.py` | Checks the README against the project files. | results/logs/check_readme.txt |
| 74 | `src/check_fresh_copy.py` | Copies the repository files to a new folder and checks that the main figure rebuilds there with the same plotted values. | results/logs/check_fresh_copy.txt |
| 75 | `src/list_script_order.py` | Writes this run guide. | docs/script_order.md, results/script_order.csv |

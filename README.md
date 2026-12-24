# DomainExpanse

Leakage-controlled prediction of mutational stability on unseen protein domains, with an interactive viewer.

**Hosted viewer (nothing to download):** https://domainexpanse.netlify.app

> **Independent project, not peer reviewed.** Public data only.

## What this project is:

**Question:** How much of a stability-prediction score comes from the model having seen similar data, and how much from real ability on new proteins?

**Contribution:**

1. A leakage audit of the splits. `src/check_splits_independent.py` checks that no variant, position or domain bundle is shared between a training fold and its test fold. Its saved printout (`results/logs/check_splits_independent.txt`) shows that all checks pass: sealed and development variants together are the 65,887 single substitutions, each exactly once; no sealed variant appears in the development files; the 8 sealed C domains share no Pfam clan, family or CATH topology with any development domain; the sealed B groups do not appear in development, and no sealed A variant sits at a sealed B position; and in regime C no training domain and test domain share a Pfam clan, family or CATH topology. `src/audit_traceability.py` checks that every number shown in the viewer traces to a saved file or to the author's private run record; it found none without one (that record is not part of this repository, see the limitations).
2. A comparison of three evaluation regimes, shown together with the leakage gap.
3. An interactive viewer.


## Headline results (development set, out-of-fold):

Mean per-domain Spearman rank correlation (rho) over 56 development domains. Source: `results/model_comparison.csv`.

**The three regimes:**

- **Regime A: random variants held out.** Random individual mutations are hidden from the model while it trains, so it has seen other mutations of the same protein. This is the easiest test.
- **Regime B: whole positions held out.** Every mutation at some positions is hidden, so the model has seen the protein but not the positions it is tested on.
- **Regime C: whole domain bundles held out.** Whole domain bundles, groups of domains that share a Pfam clan or family, or a CATH topology, are hidden, so the model is tested on domains that are not close relatives of any it trained on. This is the hardest test.

| Method | A: random variants | B: held-out positions | C: held-out domain bundles | Leakage gap (A minus C) |
|---|---|---|---|---|
| B0 (baseline) | 0.460 | 0.459 | 0.454 | +0.006 |
| M1 | 0.704 | 0.608 | 0.604 | +0.100 (0.089 to 0.112) |
| M2 (adds ESM-2 features) | 0.788 | 0.692 | 0.678 | +0.109 (0.097 to 0.122) |

Gaps are computed from unrounded means, so they need not equal the difference of the rounded values shown. The interval is a 95% paired bootstrap over domains (2,000 resamples). It reflects variation across domains only, not seed or fold variation.

![Main figure](results/figures/main_leakage.png)

A positive gap indicates that part of the score in A comes from the model having seen the same domains in training. It is a measured difference, not proof of leakage on its own, since A and C score different variants. B0's gap of +0.006 suggests that difficulty differences between regimes are small.

### Sealed held-out set (scored once):

11,341 variants (17.2% of the 65,887), scored once by `src/final_eval.py`. The split files and the sealed identifier file have SHA-256 hashes fixed in `src/config.py` and `docs/analysis_plan.md`; the scripts check them before they run, and the split-audit printout shows that all three match. A guard (`src/no_sealed.py`) makes the sealed file unreadable from the baseline, training and evaluation code, which the audit tests at run time. `src/final_eval.py` checks the sealed file's hash, writes the hashes of both prediction files to `results/final_eval_runs.log` before it scores, and refuses a second run. Source: `results/sealed_report.md`. The values are from the final model, fitted on the whole development set (sealed, final model), not out-of-fold.

| Method | A | B | C |
|---|---|---|---|
| M1 | 0.691 | 0.522 | 0.608 |
| M2 | 0.770 | 0.593 | 0.675 |

Sealed values are not compared with development values, because the sealed C domains differ from the development ones. No leakage gap and no baselines are computed on the sealed set.

## Method:

1. **Splits.** A holds out random variants, B holds out whole positions, C (primary) holds out whole domain bundles, groups of domains that share a Pfam clan or family, or a CATH topology. The 56 development domains form 22 domain bundles (`results/dev_components.csv`). The split rules are written in `docs/analysis_plan.md`, and the split files are checked against stored SHA-256 hashes by the scripts.
2. **Baselines.** B0 (mean of the same wild-type to mutant pair), B1 (BLOSUM62), B2 (burial times change in hydropathy), RANDOM, and POS_MEAN (a reference score only). B1 and B2 have no fitted parameters, so their gap is 0 by construction.
3. **Models.** Both are scikit-learn `HistGradientBoostingRegressor` models trained here (squared error, 100 iterations, grid of 8 settings tuned on 4 grouped inner folds). M1 uses 17 features: hydrophobicity, volume and charge of the wild type and mutant and their differences, proline and glycine flags, BLOSUM62, relative solvent accessibility, contact number and relative position. M2 adds 9 features from the pretrained ESM-2 35M protein language model of Lin et al. 2023 [2]. Each prediction is the mean of an ensemble of 10 bootstrap members for each of 3 seeds. `ensemble_spread` is their disagreement.
4. **Canary check.** Each model is also trained on destroyed targets, where the score should be near 0 (limit 0.03). The outcomes are in the limitations.
5. **Run counts.** 45 real outer-fold training runs (30 for M1, 15 for M2). Canary and diagnostic runs are additional and are counted separately in `results/logs/count_m1_runs.txt`.
6. **Seeds.** All seeds are fixed in `src/config.py`. The split seed is 20261213, the model seeds are 20261221 to 20261223, and the bootstrap seed is 20261215.
7. **Sealed set.** Scored once by `src/final_eval.py`.

## Data and licences:

- Tsuboyama et al. 2023 [1] (Nature 620, 434-444, doi 10.1038/s41586-023-06328-6), via ProteinGym [6, 7]. 64 stability assays, 65,887 single substitutions (multiple mutants excluded).
- ProteinGym: the reference file (`data/raw/DMS_substitutions.csv`, a file you place yourself, see Reproducing) carries a `ProteinGym_version` field, which reads `1.0` for all 64 of these assays. The ProteinGym Zenodo record cited as [6] is doi 10.5281/zenodo.14997691. No other release number is stated here.
- Structures: the structure files come from the RCSB Protein Data Bank (Berman et al. 2000 [3]), downloaded by `src/fetch_structures.py`. The 64 PDB IDs, one per domain, are listed in `results/structure_trim.csv` (columns `domain` and `pdb`) and in `viewer/data/index.json`.
- Licences: article CC BY 4.0; Zenodo record (https://zenodo.org/records/7992926, doi 10.5281/zenodo.7992926, version v2_230420) CC BY 4.0; ProteinGym MIT (the LICENSE file of its repository, which covers the software, and the licence field of its Zenodo record, both say MIT).
- Changes made: filtered to single substitutions and reformatted into viewer JSON.
- Redistribution: `viewer/data/*.json` contain measured values derived from the Tsuboyama data and `viewer/structures/` holds PDB files, so the CC BY 4.0 terms apply (credit, licence link, statement of changes). The credit is also in the viewer footer. The derived tables in `data/processed/` (including the file with the scores) are not part of this repository.

## Limitations and disclosures:

The full table, with the file that evidences each row, is in `docs/limitations.md`.

- **Scope.** One assay, 64 small domains, single substitutions only. Variants whose implied stability (wild-type stability plus `DMS_score`) lies outside -0.5 to 4.5 are flagged as near the assay limits (`src/flags.py`), not removed. For 6.9% of the 62,632 variants that can be matched to the paper's per-variant delta G table (Zenodo Fig5 file), the table value differs from that implied value by 1e-9 or more (median difference 0.07); the cause is not explained, and the flags are not changed (`results/fig5_mismatch_summary.csv`).
- **What a prediction means.** Predictions describe the folding stability of the assayed construct only, not binding, function or expression. No structural change is measured for a mutant. No claim is made for large enzymes or clinical use.
- **Regime C.** Domains are grouped by Pfam and CATH labels, so remote homology is not controlled. The largest domain bundle (13 domains, 23.8% of development variants) makes one fold 1.192 times the mean size.
- **Split design.** Baseline scores on an earlier split design were seen before the sealed-set design was fixed (`docs/analysis_plan.md`, section 8). No trained-model score existed at that point. The earlier results are not part of this repository.
- **Sealed set.** It is one seeded draw. Sealed C is one draw of 8 domains from 4 domain bundles, with a single Mainly Beta domain. Sealed C rests on 8 domains, so its per-domain spread is wide. The sealed set was scored once, and its values are not compared with development values.
- **Canary checks.** The original M1 canary check (training on destroyed targets) does not meet its 0.03 limit. A centred variant of the check was defined after that failure, and M1 meets the limit under it. For M2 the official 3-seed centred check does not meet the limit in regimes A and B; a 5-seed read within the limit is post hoc and does not replace it. Trust in the evaluation pipeline is correspondingly limited, for both models (`results/m1_canary_metrics.csv`, `results/m2_centred_canary.csv`, `results/m2_centred_canary_5seed.csv`).
- **POS_MEAN above M1.** A position-mean reference score (POS_MEAN) reaches 0.731 in A, above M1's 0.704. A model that only knows the average effect at each position therefore does better than M1 in the easy regime. Only M2 clearly exceeds it. This is a reference score only; no saved test shows why M1 falls below it. The tuning grid is small and the models run 100 iterations, so a smaller learning rate may underfit.
- **Top-10% recall.** M1 has lower top-10% recall than B0 in B and C (0.16 against 0.19). The rho gain over B0 is real, but M1 should not be described as better at finding the most stabilising variants.
- **ESM-2 overlap.** M2 uses ESM-2, which was pretrained on sequences that probably include these domains or close relatives. Regime C does not control for this, and the overlap was not measured, so an M2 gain in C is not evidence of generalisation to unseen families.
- **`ensemble_spread` is not an interval.** It is the disagreement of 30 ensemble members (10 members for each of 3 seeds), not a prediction interval, and no calibration is claimed. It is not available for the sealed domains. The leakage-gap interval is a bootstrap over domains only.
- **Traceability audit.** `src/audit_traceability.py` and `src/check_readme.py` read the author's private run record, which is not in this repository, so they cannot be re-run from the repository alone.

## Viewer:

Open the hosted viewer at https://domainexpanse.netlify.app in any current browser. Nothing needs to be downloaded or installed.

To run it on your own computer instead, from the repository root:

```
python3 -m http.server 8000
```

Then open http://localhost:8000/viewer/ in a browser. Opening `index.html` directly does not work.

For each of the 64 domains the viewer shows the measured effect of every substitution beside the model's prediction, position by position: a strip with one cell per position (coloured by measured mean effect, predicted mean effect or model error) next to the structure in 3D, with a ranking panel and a validation panel. The viewer shows only out-of-fold predictions for development domains and final-model predictions for the 8 sealed C domains. There is no download-CSV button. The author has also looked at it by eye in Chrome and Safari.

Automated checks (headless Chrome, `test_viewer_*` scripts, `src/check_export.py`): clicking a strip cell selects the right residue in the 3D view for 365 of 365 positions; the substitution-table cells match the source files for 773,432 of 773,432.

## Reproducibility:

```
conda env create -f environment.yml
conda activate domainexpanse
```

Some script headers (the `Run:` or `Usage:` lines) show a full path to Python from the author's computer, for example `/opt/anaconda3/envs/domainexpanse/bin/python`. After activating the environment, replace that path with `python`.

**Files to place by hand** (not committed):

- the ProteinGym substitution assay CSVs in `data/raw/DMS_ProteinGym_substitutions/`; the scripts use the 64 files whose name contains `Tsuboyama_2023` (`ASSAY_TAG` in `src/config.py`);
- the ProteinGym reference file at `data/raw/DMS_substitutions.csv`.

**Files the scripts download** (into `data/raw/`, not committed):

- `src/fetch_structures.py` downloads the structures from RCSB, one file per domain, into `data/raw/structures/`; `src/trim_structures.py` then writes the trimmed copies that the viewer uses into `viewer/structures/` (these are committed);
- `src/fetch_families.py` and `src/fetch_clans.py` download family and fold annotation (InterPro, UniProt, PDBe, CATH) into `data/raw/families/`;
- `src/embed_wt.py` downloads the ESM-2 35M weights into `data/raw/models/` when it is run with `--hub-id <organisation>/<model name>`.

**Script order, in short.** Each step has its own script in `src/`, most with a `Run:` or `Usage:` line at the top. Every script is listed with what it does and where its output is in `docs/script_order.md` (generated by `src/list_script_order.py`; the scripts are grouped by stage in pipeline order, which is not a tested run order). The main path:

1. Tables: `src/inventory.py` (single-substitution table), `src/flags.py` (near-limit flags).
2. Structures: `src/fetch_structures.py`, `src/mapping.py` (assay positions to PDB residues), `src/trim_structures.py`.
3. Labels: `src/fetch_families.py`, `src/fetch_clans.py`, `src/label_domains.py`, `src/label_groups.py`, `src/identity.py` (pairwise identity and a shuffled null).
4. Splits: `src/seal_heldout.py` (the sealed draw; made once), `src/dev_splits.py`, then the audit `src/check_splits_independent.py`.
5. Baselines: `src/evaluate.py` (runs the baseline metrics, bootstrap and figure scripts).
6. M1: `src/features.py`, `src/train_m1.py`, `src/eval_m1.py`, `src/uncertainty_m1.py`.
7. M2: `src/embed_wt.py`, `src/features_m2.py`, `src/train_m2.py`, `src/eval_m2.py`.
8. Comparison and figure: `src/compare_models.py`, `src/main_figure.py`.
9. Sealed set: `src/predict_sealed.py`, `src/final_eval.py` (scores once and refuses a second run), `src/report_sealed.py`. The saved outputs are in `results/`; do not run `src/seal_heldout.py` or `src/final_eval.py` again.
10. Viewer: `src/export_json.py --all`, `src/export_glossary.py`, `src/export_ranking.py`, `src/export_validation.py`, then the `src/test_viewer_*.py` and `src/check_export.py` checks.

`src/check_fresh_copy.py` copies the files this repository holds into a new folder, rebuilds the main figure there with `src/main_figure.py` and compares its 15 plotted values with the stored file (`results/logs/check_fresh_copy.txt`). The training scripts read files that earlier steps create in `data/processed/`.

## Repository layout:

`src/` scripts; `data/raw/` inputs (not in the repository); `data/processed/` derived tables (not in the repository); `results/` saved outputs and printouts; `viewer/` the web page, its data and its 3D library; `notebooks/results_overview.ipynb`; `docs/analysis_plan.md` the plan; `docs/limitations.md`; `docs/viewer_schema.md`; `docs/script_order.md`.

## References:

1. Tsuboyama, K., Dauparas, J., Chen, J., Laine, E., Mohseni Behbahani, Y., Weinstein, J.J., Mangan, N.M., Ovchinnikov, S. and Rocklin, G.J. (2023). Mega-scale experimental analysis of protein folding stability in biology and design. Nature, 620(7973), pp.434-444. doi:10.1038/s41586-023-06328-6.
2. Lin, Z., Akin, H., Rao, R., Hie, B., Zhu, Z., Lu, W., Smetanin, N., Verkuil, R., Kabeli, O., Shmueli, Y., dos Santos Costa, A., Fazel-Zarandi, M., Sercu, T., Candido, S. and Rives, A. (2023). Evolutionary-scale prediction of atomic-level protein structure with a language model. Science, 379(6637), pp.1123-1130. doi:10.1126/science.ade2574.
3. Berman, H.M., Westbrook, J., Feng, Z., Gilliland, G., Bhat, T.N., Weissig, H., Shindyalov, I.N. and Bourne, P.E. (2000). The Protein Data Bank. Nucleic Acids Research, 28(1), pp.235-242. doi:10.1093/nar/28.1.235.
4. Cock, P.J.A. et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics, 25(11), pp.1422-1423. doi:10.1093/bioinformatics/btp163.
5. Rego, N. and Koes, D. (2015). 3Dmol.js: molecular visualization with WebGL. Bioinformatics, 31(8), pp.1322-1324. doi:10.1093/bioinformatics/btu829.
6. Notin, P., Kollasch, A., Ritter, D., van Niekerk, L., Paul, S., Spinner, A., Rollins, N., Shaw, A., Weitzman, R., Frazer, J., Dias, M., Franceschi, D., Orenbuch, R., Gal, Y. and Marks, D. (2023). ProteinGym. Zenodo. doi:10.5281/zenodo.14997691.
7. Pascal Notin, Aaron W. Kollasch, Ritter, D., van Niekerk, L., Paul, S., Spinner, H., Rollins, N., Ada Shaw, Weitzman, R., Frazer, J., Dias, M., Franceschi, D., Orenbuch, R., Gal, Y. and Debora S. Marks (2023). ProteinGym: Large-Scale Benchmarks for Protein Fitness Prediction and Design.
8. Chu, S.K.S., Narang, K. and Siegel, J.B. (2024). Protein stability prediction by fine-tuning a protein language model on a mega-scale dataset. PLOS Computational Biology, 20(7), e1012248. doi:10.1371/journal.pcbi.1012248.

Used for: [1] the stability data; [6] and [7] the ProteinGym files and reference file that the scripts read; [2] the pretrained ESM-2 35M model behind the M2 features (MIT licence, as recorded in `results/esm2_model_record.csv`); [3] the structure files; [4] Biopython, used for structure handling; [5] 3Dmol.js 3.0.0 (BSD-3-Clause; licence text in `viewer/lib/3Dmol.LICENSE.txt`), the 3D view in the viewer; [8] related work.

## Author and licence:

Author: Vatey P.

Licence: The repository does not yet include a licence file for the code. 

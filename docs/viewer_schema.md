# Viewer data schema (version 1)

DomainExpanse: leakage-controlled prediction of mutational stability on unseen protein domains.

This file describes, in plain words, the JSON that `src/export_json.py` writes to `viewer/data/` and that the viewer reads. `src/check_export.py` reloads that JSON and re-computes the per-domain Spearman rho. Nothing is computed in the browser except what is said under "Derived values".

Models, splits and the sealed set are final. The export reads saved files only. It never fits a model, never opens the sealed identifier file, and never reads a sealed A or B row for a development domain.

## Words used

- **Development (dev) domain.** One of the 56 domains whose variants were used for training and validation. Its predictions in the viewer are **out-of-fold**: each variant was predicted by a model that never saw its whole bundle (regime C primary, five outer folds).
- **Sealed domain.** One of the 8 domains whose variants were held back whole (regime C, sealed). Its predictions come from the **final model**, fitted once on all development variants. They are never out-of-fold, and the viewer must never call them that.
- **Withheld variants.** A dev domain also has a few variants in the sealed A and B sets. They are not exported. The count is recorded so that shown + withheld = total.
- **Measured.** The `DMS_score` of the variant in `single_substitutions.csv.gz` (Tsuboyama et al. 2023, via ProteinGym). Higher means more stable. It is a change in folding free energy (kcal/mol per the brief).
- **Residual.** measured minus predicted. A positive residual means the model under-predicted stability.
- **ensemble_spread.** The population standard deviation (divisor n) of the predictions of all 30 ensemble members: 10 bootstrap members for each of the 3 model seeds. It describes how much the 30 members disagree. It is **not** an interval, **not** a confidence and **not** a probability. The name `ensemble_spread` is the only name used for it, in the files and in the viewer.

## Files

`viewer/data/index.json` (one list) and one file per domain, `viewer/data/<domain id>.json`. The PDB files are copied to `viewer/structures/<PDB code>.pdb`, so the viewer works offline. Paths inside the JSON are relative to `viewer/`.

## index.json

Top level:

| field | meaning |
|---|---|
| `schema_version` | the string `"1"` |
| `export_date` | date of the export (UTC, YYYY-MM-DD) |
| `exported_domains` | number of domains in this file (3 in the Day 8 export; the other 61 are not exported yet) |
| `domains` | list, one object per exported domain, fields below |

One object per domain:

| field | meaning | source |
|---|---|---|
| `id` | domain id, for example `AMFR_HUMAN` (ProteinGym's UniProt-style entry name) | `data/raw/DMS_substitutions.csv` `UniProt_ID` |
| `pdb` | PDB code | `data/processed/inventory.csv` `pdb` |
| `protein_name` | full protein name | `DMS_substitutions.csv` `molecule_name` |
| `length` | number of residues of the assayed sequence | `inventory.csv` `seq_len` |
| `n_variants` | variants shown in the viewer for this domain | counted from the exported file, checked against the logged count |
| `n_variants_withheld` | variants of this domain that are in the sealed A or B sets and are not exported (0 for a sealed domain) | `results/sealed_per_domain.csv` |
| `n_variants_assay_total` | single substitutions in the assay (shown + withheld) | `inventory.csv` `n_single` |
| `split_role` | `"dev_oof"` or `"sealed_final"` | derived: see "Roles" |
| `fold` | the C-primary outer fold k (0 to 4) for a dev domain; `null` for a sealed domain | `data/processed/dev_splits.csv` `fold_C_primary` |
| `bundle_id` | `"dev-<n>"` for a dev domain or `"sealed-<n>"` for a sealed domain | see "Bundle ids" |
| `label` | text for the badge: `"held-out in fold k"` (dev) or `"sealed, final model"` (sealed) | derived from `split_role` and `fold` |
| `spread_available` | `true` for a dev domain, `false` for a sealed domain | see "ensemble_spread for sealed domains" |
| `file` | name of the domain's JSON file | |

### Roles

`dev_oof` is given only when the saved files show the domain has development variants and no sealed C variants (`sealed_per_domain.csv`). `sealed_final` is given only when every variant of the domain is a sealed C variant. The export stops if the two checks disagree with the role requested.

### Bundle ids

A bundle is a set of domains that share a fold-assignment group (domains connected by the frozen combined-label rule). Development bundles and sealed bundles were numbered separately and their numbers collide (dev bundle 10 and sealed bundle 10 are different groups). So the id always carries a prefix: `dev-<n>` is `component` in `results/dev_components.csv` (equal to `group_C_primary` in `dev_splits.csv`); `sealed-<n>` is `bundle` in `results/sealed_bundles.csv`. The column `group_C_whole` is not used.

## <domain id>.json

Three blocks: `metadata`, `positions`, `variants`.

### metadata

| field | meaning |
|---|---|
| `schema_version`, `export_date`, `exporter` | `"1"`, the UTC date, and `"src/export_json.py"` |
| `domain` | object, see below |
| `models` | object, see below |
| `predictions` | object, see below |
| `ensemble_spread` | object: `available` (true/false), `definition` (text), `note` (text; for a sealed domain it says the sealed run did not save it, the cause being that `predict_sealed.py` was specified to save predictions only, a plan gap and not a bug) |
| `position_means` | object: `includes_flagged_variants` (true: position means are taken over all shown variants, flagged ones included; none is excluded) and `note` (text shown as the tooltip of the "Measured mean" label in the position panel) |
| `numbering` | object: `numbering_mismatches_checked` (true once every mapped residue was compared with the PDB file), `numbering_mismatch_count` (positions whose PDB residue differs from the assayed residue, or that have no mapped residue), `modified_residues_used` (list of `pos`, `pdb_resnum`, `pdb_resname`, `note` for each position whose PDB residue is a modified amino acid stored as HETATM, for example selenomethionine MSE, and accepted by the single rule `is_residue()` in `src/export_json.py`; empty list for most domains), `method` (text), `n_distinct_offsets` (how many different values of PDB number minus assay position occur; recorded for information; the export never uses an offset) |
| `structure` | object, see below |
| `provenance` | object with two blocks, below. It replaces the earlier field `proteingym_version`. **No single ProteinGym version is stated** in the metadata, the viewer or any README. |
| `attribution` | `"Data: Tsuboyama et al. 2023, Nature 620, 434-444 (doi 10.1038/s41586-023-06328-6), CC BY 4.0, from the Zenodo record https://zenodo.org/records/7992926 (version v2_230420) via ProteinGym. Filtered to single substitutions and reformatted for this viewer. Licence: https://creativecommons.org/licenses/by/4.0/"` |
| `limitations` | list of the limitation sentences that must be shown with this domain (text from the Log; see below) |
| `sources` | list of `{role, path, sha256}`: every saved file the export read, with its SHA-256 |

`provenance.raw_data`: `source` (Tsuboyama et al. 2023, Nature, doi), `zenodo_record` (doi 10.5281/zenodo.7992926), `zenodo_version` (`v2_230420`), `zenodo_published` (21 April 2023, owner-supplied: the saved record check holds the version and licence only), `licence` (CC BY 4.0), `file_used` (`Single_DMS_list.csv`, the wild-type delta G table used only for the near-assay-limit flag), `file_path`, `file_sha256`, and a `note`: the measured values are ProteinGym's `DMS_score`, the raw Zenodo table behind them is not in the ProteinGym download, so which Zenodo version ProteinGym used is not verified.

`provenance.proteingym`: `reference_file` (`data/raw/DMS_substitutions.csv`) and its `reference_file_sha256`; `version_column` (the `ProteinGym_version` column of the reference file read literally: 1.0 for this assay and for all 64 Tsuboyama assays); `version_column_values_among_the_64_assays` (1.0 only); `downloaded_release` (1.2, owner-reported, not verified from the files because the original download archive was deleted); `newer_release` (1.3 exists, owner-reported, and was not used); `statement`. Nothing was upgraded or re-downloaded.

`domain` fields: `id`, `assay_id` (ProteinGym `DMS_id`), `dms_filename`, `uniprot_accession`, `source_organism`, `pdb`, `pdb_chain`, `protein_name`, `length`, `wt_sequence` (the full assayed wild-type sequence, one letter per residue), `pfam_in_construct`, `pfam_clan`, `cath_codes` (as saved, text), `split_role`, `fold`, `bundle_id`, `label`, `n_variants_shown`, `n_variants_withheld`, `n_variants_assay_total`, `n_positions`, `n_positions_without_shown_variants` (positions whose variants are all withheld).

`models` has `M1` and `M2`, each with `name`, `description`, `n_features`, `ensemble_members_per_seed` (10), `seeds` (`[20261221, 20261222, 20261223]`), `ensemble_members_total` (30). M2 also has the ESM-2 model id and revision (from `results/esm2_model_record.csv`) and the ESM-2 pretraining-overlap limit.

`predictions`:

| field | meaning |
|---|---|
| `kind` | `"out_of_fold"` (dev) or `"final_model"` (sealed) |
| `regime` | `"C_primary"` for both |
| `outer_fold` | the fold k (dev), `null` (sealed) |
| `label` | same text as in the index |
| `run_identifiers` | dev: result tags `m1` and `m2` (files `results/m1_oof_predictions.csv`, `results/m2_oof_predictions.csv`). Sealed: START and DONE lines of `results/final_eval_runs.log` and the two sealed prediction files |
| `prediction_files` | the prediction files read, with SHA-256 |

`structure`: `pdb_file` (path relative to `viewer/`), `pdb_sha256` (computed at export from the trimmed viewer copy), `pdb_source_sha256` (the untouched original in `data/raw/structures/`), `trimming` (the trimming rule text), `n_models_in_source`, `method` (from the saved structure summary: NMR, X-ray or POWDER DIFFRACTION), `resolution_angstrom` (null when the summary has none), `notes` (list of texts shown in the 3D panel: NMR entries say "first model of an ensemble" or "the file holds a single model"; X-ray entries give the resolution; a powder-diffraction entry carries a structure-quality note built from the PDB header), `chain`, `model_used` (1 = the first model, as in the Day 2 map), `burial` (text: relative solvent accessibility from Biopython Shrake-Rupley on the chosen chain, divided by the Sander maximum-accessibility table), `biopython_version` (the installed version, labelled "recorded at export, not the original burial run"; the version of the original run was not logged). Secondary structure is not in the schema: 3Dmol.js draws it from the PDB file.

### positions

One object per assayed position, 1 to `length`, in order.

| field | meaning | how it is obtained |
|---|---|---|
| `pos` | position in the assayed sequence (1-based) | position map |
| `pdb_chain`, `pdb_resnum`, `pdb_icode` | chain, residue number and insertion code in the PDB file (`""` if none) | `data/processed/position_maps.csv`, built by sequence alignment (never a constant offset) |
| `wt_aa` | wild-type amino acid, one letter | position map; equals the assayed sequence |
| `mapping_status` | `"match"`, or another status if the PDB residue differs | position map |
| `rsa` | relative solvent accessibility, as saved (can exceed 1; the model features clip it to 0..1) | position map |
| `n_variants` | variants at this position that are shown | counted |
| `n_out_of_range` | shown variants at this position that are flagged as near the assay limit (implied delta G below -0.5 or above 4.5 kcal/mol); shown in the viewer as `n_out_of_range` out of `n_variants` | counted from `variant_flags.csv` |
| `measured_mean` | mean measured value over **all** shown variants, flagged ones included; `null` if none are shown | derived |
| `m1_predicted_mean`, `m2_predicted_mean` | mean prediction over the same variants | derived |
| `m1_mean_error`, `m2_mean_error` | mean of the residuals (measured minus predicted) over the same variants; equals measured_mean minus predicted mean | derived |
| `neighbours_5A` | list of `pos` of residues that have at least one heavy atom within 5.0 Å of a heavy atom of this residue, in the same chain and the same first model, protein residues only (standard residues, and modified amino acids stored as HETATM such as MSE), sequence neighbours included | computed at export from the bundled PDB |
| `n_neighbours_5A_unmapped` | neighbours that are PDB residues with no assayed position (construct extras) | computed |
| `flagged` | true if `flag_reasons` is not empty | derived |
| `flag_reasons` | list of codes: `"numbering_mismatch"` if `mapping_status` is not `match`; `"out_of_dynamic_range"` if `n_out_of_range` is at least 1 | derived from the position map and from `variant_flags.csv` (rule: implied ΔG below -0.5 or above 4.5 kcal/mol) |

A position with no shown variant has `null` means and `n_variants` 0. It is either withheld for the sealed set or not assayed; the viewer cannot tell which. (The project's own counts, `results/empty_positions.csv` from `src/check_empty_positions.py`, show that in the 56 development domains every such position is withheld, and that the only positions not assayed are 3 in sealed domains; the data file does not carry this.)

### variants

One object per shown variant, sorted by position then mutant amino acid.

| field | meaning |
|---|---|
| `mutant` | the variant id, for example `A10C` (wild type, assayed position, mutant) |
| `pos` | assayed position |
| `wt_aa`, `mut_aa` | wild-type and mutant amino acids |
| `measured` | measured value |
| `m1_prediction` | M1 prediction (dev: mean of the 30 members, out-of-fold; sealed: final-model prediction) |
| `m1_ensemble_spread` | M1 ensemble spread (dev); `null` (sealed) |
| `m2_prediction`, `m2_ensemble_spread` | same for M2 |
| `m1_residual`, `m2_residual` | measured minus prediction |
| `out_of_range` | true if the variant is flagged as near the assay limit (`near_limit` in `variant_flags.csv`; the field name is kept from the schema's first version) |
| `out_of_range_side` | `"low"`, `"high"` or `null` |

All numbers are written at full precision; no value may be missing, duplicated or not finite.

## ensemble_spread for sealed domains

The sealed run saved predictions only (`predict_sealed.py` was specified that way; this is a plan gap, not a bug), so no spread exists for a sealed variant. The export therefore writes `ensemble_spread` as `null`, sets `spread_available` to `false`, and says so in `metadata.ensemble_spread.note`. The viewer must show "not saved for sealed domains" and must not draw a spread bar. Nothing is refitted or re-run to fill it.

## Derived values and their derivation

- **Flagged sites** (position `flagged`, `flag_reasons`): from the position map status and from `variant_flags.csv`, as in the positions table. No site flag is saved in any file.
- **Ranking inputs** (brief section 6, item 5): the viewer ranks by `m1_prediction` or `m2_prediction`, descending, with `m1_ensemble_spread` or `m2_ensemble_spread` as the uncertainty column (dev only). Nothing else is stored for ranking. The header text is "ranked by predicted folding stability only; binding, function and expression are not modelled".
- **Position means and mean error:** computed in `export_json.py` from the variant rows; the check re-computes them.

## Limitations text (shown with every domain)

1. The sealed set is 17.2% of the variants (11,341 of 65,887). Sealed C is a single seeded draw of 8 domains from 4 bundles, with one Mainly Beta domain (SAV1_MOUSE); it is not a sample of all domain types. Sealed values must not be compared with development values.
2. M2 uses ESM-2 (`facebook/esm2_t12_35M_UR50D`), which was pretrained on sequences that may include these domains or close relatives; M2 results carry this overlap limit.
3. Canary status: the original M1 canary failed. The centred canary is a post-hoc redesign made after that failure; M1 met its 0.03 limit under it in all three regimes. For M2 the official 3-seed centred canary did not meet the limit in regimes A and B and met it in C; a post-hoc 5-seed read is within the limit in all three regimes but does not replace the official result (see the Log).
4. Predictions describe the folding stability of the assayed construct only, not binding, function or expression. The viewer shows the experimental structure only.
5. `ensemble_spread` is the disagreement of 30 ensemble members, not a prediction interval.
6. The Fig5 line (built by `src/export_json.py` from `results/fig5_mismatch_summary.csv`, written by `src/fig5_mismatch_report.py`): for 6.9% of the 62,632 variants matched to the paper's per-variant delta G table (Zenodo Fig5 file), the table's value differs from the wild-type delta G plus `DMS_score` (the value used for the flag) by 1e-9 or more; median difference 0.07; cause not explained; 158 of the 1,835 flagged variants with a table value are among them and 143 variants not flagged here would be flagged by the table's value; the flags were not changed. (The numbers are read from the summary file at export.)

## Checks that stop the export

Every prediction of a dev domain comes from the out-of-fold files (never the sealed final-model files, and the exported variants share no id with them); a sealed domain is never labelled out-of-fold and never read from the out-of-fold files; the variant counts equal the logged counts (shown + withheld = total); no value is missing, duplicated or not finite; the position map equals the saved alignment map row for row, and every mapped residue is found in the PDB file with the same amino acid. `src/export_json.py --self-test` shows that each check fails on a deliberately damaged copy. `src/check_export.py` reloads only the JSON and compares per-domain Spearman rho (M1 and M2, all variants and unflagged) with the logged values, tolerance 1e-6.

## glossary.json (viewer text)

`viewer/data/glossary.json` is written by `src/export_glossary.py`. It holds every piece of viewer text that is not in a domain file: `intro` (three sentences), `how_to_read`, `key` (the five symbols and the template for the first and last residue and the count), `colour_by` (what each colouring means, including the sign of the error), `legend` and `context` (templates for the scale and for "where the value sits in the domain range"), `terms` (definitions of wild type, mutant, position, PDB residue number, RSA, residues within 5 Å, ensemble_spread, withheld, flagged, held-out fold, sealed, measured, predicted, error, position mean, domain range), `ui` (interface labels) and `numbers` (read from `src/config.py` and `src/export_json.py`). Every entry carries `sources`: a file and an exact quote. The script stops if a quote is not found in its file. `viewer/index.html` contains no such text; `src/check_export.py` checks that every label the page asks for exists.

## Scope of the export

Schema version 1 is written for all 64 domains by `src/export_json.py --all` (56 development domains with out-of-fold predictions, 8 sealed domains with final-model predictions). The role of each domain is read from where the splits list it (`dev_splits.csv` or `sealed_bundles.csv`), not from a per-domain setting.

## Structure files

`viewer/structures/<PDB>.pdb` are trimmed copies written by `src/trim_structures.py` (and rewritten identically by `src/export_json.py`): first model only, the exported chain only, protein atoms only (ATOM records, and HETATM records of modified amino acids such as MSE); water, ligands, other chains and other models are removed; kept lines are unchanged. `structure.pdb_source_sha256` is the hash of the untouched original in `data/raw/structures`, `structure.pdb_sha256` the hash of the trimmed copy, `structure.trimming` the rule. `provenance.structures` gives the PDB licence (CC0 1.0, from the wwPDB usage-policy page, read 2026-12-14) and the attribution request.

## 3D panel and residue linking (step 7)

`viewer/index.html` loads `viewer/lib/3Dmol-min.js` (3Dmol.js 3.0.0, BSD-3-Clause; licence text in `viewer/lib/3Dmol.LICENSE.txt`) and draws `structure.pdb_file` as a cartoon coloured by the same Colour by setting as the strip. A residue is identified only by `positions[].pdb_chain`, `pdb_resnum` and `pdb_icode`: no fixed chain and no offset. The selected residue is drawn as sticks and its neighbours as thin sticks, taken from `positions[].neighbours_5A` (not recomputed in the page); `n_neighbours_5A_unmapped` neighbours have no identity in the file and are not drawn. `rsa` is shown as stored: it was not recomputed on the trimmed files (`src/check_export.py` compares it with `data/processed/position_maps.csv`). A position whose PDB residue is a modified amino acid (listed in `numbering.modified_residues_used`) has `rsa` null and the page says "modified residue, no burial value". `src/test_viewer_linking.py` tests the linking in headless Chrome.

## Page layout and colours (step 7b)

Order of the page: header, one-line limitations banner (sticky), then the sequence strip and the 3D panel side by side (each about half of the main column, the picker on the left), the selected position and variant, and at the bottom four collapsible sections: Limitations (open on first load), the about and how-to-read section, Model details (the provenance paragraph for the domain and the two model descriptions), and the glossary (closed). "Colour by" shows one short line per option; the longer explanation is in an info mark next to it (hover or keyboard focus). The symbols of the strip (wild type, PDB number, mutant, hatched cell, triangle with k/n) are defined once, in the legend under the strip.

Colours: every colour of `viewer/index.html`, including the two data scales (a red, magenta, purple, blue scale for measured and predicted, low to high; blue, light grey, purple for error) and the colours used for the 3D drawing, is defined in one block of CSS variables between the comment markers `THEME:START` and `THEME:END`; the script reads the same variables. `glossary.json` holds no colour. `src/check_export.py` fails if a hex, `rgb()`, `hsl()`, `0xRRGGBB` colour or colour name appears outside the block, if a variable used is not defined in it, or if the sealed and out-of-fold badges are not distinct in colour and in border style (sealed: dashed, brown; out-of-fold: solid, blue). `python -I src/check_export.py --colour-self-test` shows that eight damaged copies are caught.

## Substitution table (step 8)

Under the position panel, for the selected position, a table lists the 19 possible substitutions (every amino acid except the wild type, in the order A C D E F G H I K L M N P Q R S T V W Y): mutant, measured, prediction of the chosen model (labelled out-of-fold or final-model, with the model name), error (measured minus prediction), `ensemble_spread` of the chosen model, and flag. Values are written with two decimals from the variant entries of the domain file (`measured`, `m1_prediction` or `m2_prediction`, `m1_residual` or `m2_residual`, `m1_ensemble_spread` or `m2_ensemble_spread`, `out_of_range`, `out_of_range_side`). A flagged variant shows "yes (low)" or "yes (high)", an unflagged one "no". A substitution with no shown variant shows the glossary text "withheld or not assayed" in place of all values (never 0, never blank), and its mutant button is disabled. For a sealed domain the spread column shows the glossary text "not saved for sealed run". All words come from `glossary.json` (`ui`); the numbers and the flag side come from the domain file. `src/test_viewer_table.py` compares every rendered cell with the source CSVs.

The legend under the strip now spans the width of the strip and the 3D panel; the 3D panel's structure notes are in a collapsed "Structure notes" section (the structure line stays visible). Step 9 change: a domain whose structure file carries a quality note (only SRBS1_HUMAN) shows one short line from `glossary.json` (`v3d_quality_flag`) under the structure line, and the full note, in the same colour, is the first paragraph of "Structure notes"; before this change the full five-line note was always visible and pushed the legend below the bottom of a 1280x650 viewport.

## Ranking panels (step 9)

Under the substitution table. Header of the panel (a dropdown, closed at first), exactly: "Ranked by predicted folding stability only" (`glossary.json`, `ui.rank_header`). Controls: flagged variants exclude (default) or include; rows shown 10, 20 (default), 50 or all k; the model follows the M1/M2 choice. The flag choice is also in the page address (`flagged=include`).

Per-domain list: the shown variants of the selected domain, highest predicted value first (ties: position, then amino acid), with the rank, mutant, prediction of the chosen model, `ensemble_spread` (development) or "not saved for sealed run" (sealed), measured value and flag; the badge of the domain (solid: out-of-fold; dashed: sealed, final model). Beside it, the top-k recall of the domain, k and n. Clicking a mutant selects its position and variant above.

"Global rankings" (a dropdown, closed at first), two separate lists that are never merged: the 50 development (out-of-fold) variants and the 50 sealed variants with the highest predicted value over the domains of each set, each with its badge, a domain column, and beside it the saved mean top-10% recall over the domains of that set. Development and sealed values are never in one list or compared. The recall beside a global list is the saved mean over domains of each domain's recall (k = ceil(0.10 x the domain's variants)); it is not the recall of the pooled list shown and no pooled recall was computed.

`viewer/data/ranking.json` (written by `src/export_ranking.py`): `topk_fraction`; `global_rows`; `recall[domain][M1|M2][all|unflagged]` = `{n, k, recall}` read from the saved files (development: `results/m1_per_domain.csv`, `m2_per_domain.csv`, regime C_primary; sealed: `results/final_eval_sealed.csv`, regime C); `recall_mean[dev_oof|sealed_final][M1|M2][all|unflagged]` = `{domains, recall_mean, recall_sd}` (`m1_metrics.csv`, `m2_metrics.csv`, `final_eval_summary.csv`); `counts`; `global_lists[dev_oof|sealed_final][M1|M2][all|unflagged]` = the 50 rows `{domain, mutant, pos, prediction, ensemble_spread (null for sealed), measured, flagged, side}`, taken from the per-domain files, so a variant withheld for the sealed set cannot appear. "all" = flagged variants included, "unflagged" = excluded; the saved recall uses the same two subsets. The script stops if a saved n differs from the number of shown variants. The recall is read, never recomputed, in the viewer.

## Validation panel (step 10)

Under the ranking panel. Every number is copied from `viewer/data/validation.json` (written by `src/export_validation.py` from saved result files; the script stops on any inconsistency), every word is from `glossary.json`, and the panel is a dropdown, closed at first. The two limits (canary status; the sealed set was scored once) are shown in the Limitations panel, from `metadata.limitations` of the domain file, and are not repeated here.

Regime figure: development (nested, out-of-fold) and sealed (scored once, final model) are two separate panels with their badges, never merged. Marks: regime A circle, B square, C diamond, colours `--reg-a`, `--reg-b`, `--reg-c` of the THEME block. Methods M1, M2, B0, B1, B2 (development); M1 and M2 only (sealed). The bars are chosen by the reader: fold spread (lowest to highest of the 5 outer-fold means; default), spread across domains (plus and minus the sd of the per-domain rho) or seed spread (plus and minus the sd over 3 seeds of the mean rho; M1 and M2 only). The sealed set has only the spread across domains. The mean is the per-domain rho over all variants, not the average of the fold means, so it can lie outside the fold range. The leakage gap (A minus C primary, development only) has its own figure with the paired bootstrap bounds (lo, hi) saved with it; B1 and B2 have no fitted parameters, so their gap is 0 by construction. Baselines and the gap are not scored on the sealed set, and sealed A and C are not subtracted. The Day 4 caveat for the baseline scores is the glossary term `baseline_caveat`.

Per-domain scatter: measured (x) against the chosen model's prediction (y) for the shown variants, same range on both axes, dashed line for equality, open circles for flagged variants; out-of-fold for development domains, saved final-model predictions (badge "sealed, final model") for sealed domains; the caption gives the saved per-domain Spearman rho and top-10% recall.

Nearest-training-domain identity (`results/nearest_identity.csv`, written by `src/nearest_identity.py` from the saved pairwise identities): for a development domain the training set is the development domains in the other folds of regime C primary, for a sealed domain all 56 development domains; id_short (matches over the shorter sequence) is primary, id_aln is alongside. The strip shows the nearest identity of the 64 domains (development and sealed separately). Under each dot row (step 11) are marks for the shuffled reference of a MAXIMUM over n training domains (`results/nearest_identity_null_dist.csv.gz`, `nearest_identity_null_summary.csv`, `nearest_identity_null_domains.csv`, written by `src/nearest_identity_null.py`): 10,000 sets of n pairs drawn from the 100,800 saved shuffled pairs (seed `NEAREST_NULL_SEED` in `config.py`, one stream per n), the maximum of each set; thin line lowest to highest, box 2.5th to 97.5th percentile, tick at the median; development has two rows (n = 43 and n = 46), sealed one (n = 56). The saved null has no pair identifiers, so its pairs are treated as exchangeable (stated next to the strip). The single-pair means (real 0.208, shuffled 0.207) stay as text only: identity does not show similarity; the single-pair dashed lines of step 10 were removed. A sentence for the selected domain gives how many of the 10,000 null maxima are at or above its nearest id_short (and id_aln), as a count and a percentage rounded half up from the integer count; no test, no threshold.

The UMAP map is not built (no saved embedding exists); the counts of domains and variants per C-primary fold (`results/dev_fold_table.csv`) and for sealed C are shown instead.

`validation.json`: `methods`, `n_bootstrap`, `dev.cells[method][A|B|C]` (rho_mean, rho_sd, recall_mean, recall_sd, domains, fold_rho (5 values), fold_min, fold_max, seed_sd, seeds), `dev.gap[method]` (gap, lo, hi), `sealed.cells[M1|M2][A|B|C]` (rho_mean, rho_sd, recall_mean, recall_sd, domains, variants), `per_domain[domain][M1|M2]` (rho, recall, n), `counts`, `identity.rows` (one per domain) and `identity.summary`, `sources`. Step 11 adds `identity.null_max` = `{draws, seed, summary: [{n_training, definition, draws, n_domains, mean, sd, min, q025, q05, q25, median, q75, q95, q975, q99, max}], rows: [{domain, role, n_training, observed_id_short, null_median_id_short, null_ge_observed_id_short, frac_null_ge_observed_id_short, observed_id_aln, null_median_id_aln, null_ge_observed_id_aln, frac_null_ge_observed_id_aln}]}` copied from `results/nearest_identity_null_summary.csv` and `nearest_identity_null_domains.csv`.

## Traceability audit (step 11)

`src/audit_traceability.py` writes `results/traceability.csv`: one row per file kind and path pattern (domain ids, methods and regimes folded into the pattern) for every numeric value in `index.json`, the 64 domain files, `ranking.json`, `validation.json` and `glossary.json`, every number written inside a text, the page body text, and every page-script line that formats or counts a number. Columns: kind, rendered_file, path_pattern, n_numbers, example, source_file, source_column, how (copied, derived, config constant, typed constant), exporter, read_by_page (string match of the key name in `index.html`), value_named, small_integer, source_named_only, none (the numbers with no Log entry), log_names_derivation, log_source_entries. The source of each pattern comes from a registry in the script, written from the exporter code. The printout lists the gaps and stops; it fixes nothing.

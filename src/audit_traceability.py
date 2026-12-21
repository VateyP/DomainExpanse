"""Day 11 step 11: traceability audit of every number the viewer renders. It only READS files; nothing is modelled, scored, refitted, fixed or changed; the sealed identifier file is not opened (guard in no_sealed.py).
What:    For the numbers that reach the page, record (1) the source file and column, from the exporter code that wrote them (a registry in this script, each entry naming the exporter and what it does: copied, derived or a typed constant), and (2) whether a Log entry names them.
         Scope: viewer/data/index.json, the 64 domain files, ranking.json, validation.json, glossary.json (every numeric value, and every number written inside a text), the text of viewer/index.html outside <script> and <style>,
         and every line of the page script that formats or counts a number for display (a registry of those lines: what is shown and from which JSON values it is computed).
         Rows are grouped: one row per (file kind, path pattern); domain ids, the methods M1/M2/B0/B1/B2 and the regimes A/B/C are folded into the pattern; the count of numbers in each row is given, so every number is covered by exactly one row.
Log:     the Log is section 12 of PROJECT_BRIEF.md. A number is `value_named` if the Log contains that number (a float: equal after rounding to 3 or 4 decimals, as the page shows it; an integer of 100 or more; a number in a text: the same token).
         Small integers (below 100: positions, indices, counts such as 5 or 56) cannot be tested by value and are counted as `small_integer`. Otherwise a number is `source_named_only` if the Log names the SOURCE FILE (or, for a constant, the config name or the literal exporter) but not the number itself,
         and `none` if the Log names neither. These are string matches, not a judgement of meaning. The headline count is the number of values with NO Log entry: `none` (neither the value nor its source file or config name).
Gaps:    the script lists every gap and stops. It fixes nothing: (a) a pattern with no registered source (NO SOURCE MAPPING); (b) a number with no Log entry; (c) a page line that formats a number but is not in the registry (UNREGISTERED PAGE LINE); (d) a registry line that no longer exists (STALE REGISTRY ENTRY).
         Heuristic columns: `read_by_page` is whether the key name of the value occurs in viewer/index.html (a string match); values the page does not read are still listed.
Inputs:  viewer/data/*.json, viewer/index.html, PROJECT_BRIEF.md (section 12 only), src/config.py (constants named), the exporter sources (read only to check that the registry's exporter file exists).
Outputs: results/traceability.csv (one row per file kind, path pattern; plus the page-line rows), results/logs/audit_traceability.txt (the printout, with the gap list and the counts).
Usage:   python -I src/audit_traceability.py
         python -I src/audit_traceability.py --self-test"""
import sys, pathlib, re, json, argparse, collections, math
from decimal import Decimal, ROUND_HALF_UP
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import no_sealed; no_sealed.install()

VIEWER = ROOT / "viewer"; DATA = VIEWER / "data"; BRIEF = ROOT.parent / "PROJECT_BRIEF.md"; OUT = RESULTS / "traceability.csv"; LOG = RESULTS / "logs" / "audit_traceability.txt"
INV, SPLITS, POSMAP, MSUM, SINGLES, FLAGS, REFS = "data/processed/inventory.csv", "data/processed/dev_splits.csv", "data/processed/position_maps.csv", "data/processed/mapping_summary.csv", "data/processed/single_substitutions.csv.gz", "data/processed/variant_flags.csv", "data/raw/DMS_substitutions.csv"
OOF = "results/m1_oof_predictions.csv, results/m2_oof_predictions.csv"; SEALP = "results/sealed_predictions_m1.csv, results/sealed_predictions_m2.csv"

# ------------------------------------------------------------------ registry of JSON paths
# (file kind, path regex over the normalised path, source file(s), source column(s), how, exporter)
# normalised path: dict keys that are domain ids -> *, M1/M2/B0/B1/B2 -> {m}, A/B/C -> {r}; list items -> []
EJ, ER, EV, EG = "src/export_json.py", "src/export_ranking.py", "src/export_validation.py", "src/export_glossary.py"
JSONREG = [
 ("index", r"exported_domains", "viewer/data/index.json entries (one per domain in data/processed/inventory.csv)", "domain (row count)", "derived: number of entries", EJ),
 ("index", r"domains\.\[\]\.length", INV, "seq_len", "copied", EJ), ("index", r"domains\.\[\]\.n_variants", OOF + " (rows of the domain); " + SEALP + " (rows, sealed)", "mutant (row count)", "derived: count of shown variants", EJ),
 ("index", r"domains\.\[\]\.n_variants_withheld", SEALP, "mutant (row count of the domain; equals results/sealed_per_domain.csv sealed_total, checked)", "derived: count", EJ), ("index", r"domains\.\[\]\.n_variants_assay_total", INV, "n_single", "copied", EJ),
 ("index", r"domains\.\[\]\.fold", SPLITS, "fold_C_primary (null for a sealed domain)", "copied", EJ),
 ("domain", r"metadata\.domain\.fold", SPLITS, "fold_C_primary (null for a sealed domain)", "copied", EJ), ("domain", r"metadata\.predictions\.(run_identifiers\.)?outer_fold", "results/m1_oof_predictions.csv, results/m2_oof_predictions.csv; " + SPLITS, "outer_fold; fold_C_primary (equal, checked by the exporter: A1)", "copied", EJ),
 ("domain", r"metadata\.numbering\.modified_residues_used\.\[\]\.(pos|pdb_resnum)", POSMAP + "; data/raw/structures/<PDB>.pdb", "target_pos; pdb_resseq (residues stored as HETATM, accepted by is_residue())", "derived from the PDB file", EJ),
 ("domain", r"metadata\.domain\.length", INV, "seq_len", "copied", EJ), ("domain", r"metadata\.domain\.n_positions", INV, "seq_len (positions 1..length)", "derived", EJ),
 ("domain", r"metadata\.domain\.n_positions_without_shown_variants", POSMAP + "; " + OOF + " (dev); " + SEALP + " (sealed)", "target_pos; mutant (positions of the sequence with no shown variant)", "derived: count", EJ),
 ("domain", r"metadata\.domain\.n_variants_shown", OOF + " (dev); " + SEALP + " (sealed)", "mutant (row count)", "derived: count", EJ), ("domain", r"metadata\.domain\.n_variants_withheld", SEALP, "mutant (row count of the domain; equals results/sealed_per_domain.csv sealed_total, checked)", "derived: count", EJ),
 ("domain", r"metadata\.domain\.n_variants_assay_total", INV, "n_single", "copied", EJ),
 ("domain", r"metadata\.models\.\{m\}\.ensemble_members_per_seed", "src/config.py", "M1_N_MEMBERS", "config constant (M2 uses the M1 settings, config.py comment)", EJ), ("domain", r"metadata\.models\.\{m\}\.ensemble_members_total", "src/config.py", "M1_N_MEMBERS * len(M1_SEEDS)", "config constants, multiplied", EJ),
 ("domain", r"metadata\.models\.\{m\}\.seeds\.\[\]", "src/config.py", "M1_SEEDS", "config constant", EJ), ("domain", r"metadata\.models\.\{m\}\.n_features", "src/export_json.py (typed 17 and 26); src/config.py M1_FEATURES, M2_FEATURES (lengths, checked here)", "-", "typed constant in the exporter", EJ),
 ("domain", r"metadata\.numbering\.n_distinct_offsets", POSMAP, "pdb_resseq minus target_pos (distinct values)", "derived", EJ), ("domain", r"metadata\.numbering\.numbering_mismatch_count", POSMAP, "status (count not equal to match)", "derived", EJ),
 ("domain", r"metadata\.provenance\.proteingym\.version_column_values_among_the_64_assays\.\[\]", REFS, "ProteinGym_version", "copied (distinct values)", EJ), ("domain", r"metadata\.structure\.model_used", "src/export_json.py (typed 1: the first model)", "-", "typed constant in the exporter", EJ),
 ("domain", r"metadata\.structure\.n_models_in_source", "data/raw/structures/<PDB>.pdb", "MODEL records (src/trim_structures.py); mapping_summary.csv n_models holds the same count", "derived from the PDB file", EJ), ("domain", r"metadata\.structure\.resolution_angstrom", MSUM, "resolution", "copied", EJ),
 ("domain", r"positions\.\[\]\.pos", POSMAP, "target_pos", "copied", EJ), ("domain", r"positions\.\[\]\.pdb_resnum", POSMAP, "pdb_resseq", "copied", EJ), ("domain", r"positions\.\[\]\.rsa", POSMAP, "rsa", "copied", EJ),
 ("domain", r"positions\.\[\]\.n_variants", OOF + " (dev); " + SEALP + " (sealed)", "mutant (count of shown variants per position)", "derived", EJ), ("domain", r"positions\.\[\]\.n_out_of_range", FLAGS, "near_limit (count per position of the shown variants)", "derived", EJ),
 ("domain", r"positions\.\[\]\.measured_mean", SINGLES, "DMS_score (mean per position over the shown variants)", "derived", EJ), ("domain", r"positions\.\[\]\.m(1|2)_predicted_mean", OOF + " pred (dev); " + SEALP + " prediction_C_primary (sealed)", "mean per position over the shown variants", "derived", EJ),
 ("domain", r"positions\.\[\]\.m(1|2)_mean_error", SINGLES + "; " + OOF + " (dev); " + SEALP + " (sealed)", "DMS_score minus pred (prediction_C_primary), mean per position", "derived", EJ), ("domain", r"positions\.\[\]\.neighbours_5A\.\[\]", "data/raw/structures/<PDB>.pdb", "heavy-atom coordinates (5 A, first model, same chain; Bio.PDB NeighborSearch)", "derived from the PDB file", EJ),
 ("domain", r"positions\.\[\]\.n_neighbours_5A_unmapped", "data/raw/structures/<PDB>.pdb", "heavy-atom coordinates (residues within 5 A not in the position map)", "derived from the PDB file", EJ),
 ("domain", r"variants\.\[\]\.pos", SINGLES, "mutant (the number inside the name, e.g. M1A is position 1)", "derived: parsed from the mutant name", EJ), ("domain", r"variants\.\[\]\.measured", SINGLES, "DMS_score", "copied", EJ),
 ("domain", r"variants\.\[\]\.m(1|2)_prediction", OOF + " (dev, regime C_primary); " + SEALP + " (sealed, final model)", "pred (dev); prediction_C_primary (sealed)", "copied", EJ), ("domain", r"variants\.\[\]\.m(1|2)_ensemble_spread", OOF + " (dev only; null for sealed: not saved)", "std", "copied", EJ),
 ("domain", r"variants\.\[\]\.m(1|2)_residual", SINGLES + "; " + OOF + " (dev); " + SEALP + " (sealed)", "DMS_score minus pred (prediction_C_primary)", "derived in the exporter, line 201", EJ),
 ("ranking", r"counts\.\w+\.(domains|variants|unflagged)", OOF + " (dev); " + SEALP + " (sealed); " + FLAGS, "mutant (count of shown variants); near_limit (unflagged)", "derived: counts over the domain files", ER), ("ranking", r"global_rows", "src/export_ranking.py (typed GLOBAL_ROWS = 50)", "-", "typed constant in the exporter", ER),
 ("ranking", r"global_lists\..*\.\[\]\.(pos|measured|prediction|ensemble_spread)", "viewer/data/<domain>.json (variants.[].pos, measured, m?_prediction, m?_ensemble_spread)", "see the domain rows (their sources: single_substitutions.csv.gz DMS_score; the prediction files)", "copied from the domain files", ER),
 ("ranking", r"recall\.\*\.\{m\}\.(all|unflagged)\.(n|recall)", "results/m1_per_domain.csv, m2_per_domain.csv (dev, regime C_primary); results/final_eval_sealed.csv (sealed, regime C)", "n; recall (subset all or unflagged)", "copied", ER),
 ("ranking", r"recall\.\*\.\{m\}\.(all|unflagged)\.k", "src/config.py TOPK_FRAC with the saved n", "k = ceil(TOPK_FRAC * n); checked: recall * k is a whole number", "derived", ER),
 ("ranking", r"recall_mean\.\w+\.\{m\}\.(all|unflagged)\.(domains|recall_mean|recall_sd)", "results/m1_metrics.csv, m2_metrics.csv (dev); results/final_eval_summary.csv (sealed)", "domains, recall_mean, recall_sd (subset all or unflagged)", "copied", ER), ("ranking", r"topk_fraction", "src/config.py", "TOPK_FRAC", "config constant", ER),
 ("validation", r"n_bootstrap", "src/config.py", "N_BOOTSTRAP", "config constant", EV),
 ("validation", r"dev\.cells\.\{m\}\.\{r\}\.(rho_mean|rho_sd|recall_mean|recall_sd|domains)", "results/m1_metrics.csv, m2_metrics.csv, baselines_metrics.csv", "rho_mean, rho_sd, recall_mean, recall_sd, domains (subset all)", "copied", EV),
 ("validation", r"dev\.cells\.\{m\}\.\{r\}\.fold_(min|max)", "results/m1_folds.csv, m2_folds.csv, baselines_folds.csv", "rho_mean (min or max over the 5 outer folds)", "derived", EV), ("validation", r"dev\.cells\.\{m\}\.\{r\}\.fold_rho\.\[\]", "results/m1_folds.csv, m2_folds.csv, baselines_folds.csv", "rho_mean (per outer fold)", "copied", EV),
 ("validation", r"dev\.cells\.\{m\}\.\{r\}\.fold_recall\.\[\]", "results/m1_folds.csv, m2_folds.csv, baselines_folds.csv", "recall_mean (per outer fold)", "copied", EV), ("validation", r"dev\.cells\.\{m\}\.\{r\}\.seed_sd", "results/m1_seed_spread.csv, m2_seed_spread.csv", "rho_mean_sd_over_seeds", "copied", EV),
 ("validation", r"dev\.cells\.\{m\}\.\{r\}\.seeds", "results/m1_seed_spread.csv, m2_seed_spread.csv", "seeds", "copied", EV), ("validation", r"dev\.gap\.\{m\}\.(gap|lo|hi)", "results/m1_leakage_gap.csv, m2_leakage_gap.csv, baselines_leakage_gap.csv", "gap, lo, hi (subset all)", "copied", EV),
 ("validation", r"sealed\.cells\.\{m\}\.\{r\}\.(rho_mean|rho_sd|recall_mean|recall_sd|domains|variants)", "results/final_eval_summary.csv", "rho_mean, rho_sd, recall_mean, recall_sd, domains, variants (subset all)", "copied", EV),
 ("validation", r"sealed\.(development_variants|sealed_variants_total)", "results/sealed_summary.csv", "variants (rows development, total sealed)", "copied", EV),
 ("validation", r"per_domain\.\*\.\{m\}\.(n|rho|recall)", "results/m1_per_domain.csv, m2_per_domain.csv (dev, regime C_primary); results/final_eval_sealed.csv (sealed, regime C)", "n, rho, recall (subset all)", "copied", EV),
 ("validation", r"counts\.dev_folds\.\[\]\.(fold|domains|variants)", "results/dev_fold_table.csv", "fold, domains, variants (regime C_primary)", "copied", EV), ("validation", r"counts\.dev_domains", "src/export_validation.py (typed 56; the fold counts must add up to it, checked)", "-", "typed constant in the exporter", EV),
 ("validation", r"counts\.dev_variants", "results/sealed_summary.csv", "variants (row development)", "copied", EV), ("validation", r"counts\.sealed_(domains|C_variants)", "results/sealed_summary.csv", "domains, variants (row C)", "copied", EV),
 ("validation", r"identity\.rows\.\[\]\.\w+", "results/nearest_identity.csv", "same column name", "copied", EV), ("validation", r"identity\.summary\.\[\]\.\w+", "results/nearest_identity_summary.csv", "same column name", "copied", EV),
 ("validation", r"identity\.null_max\.rows\.\[\]\.\w+", "results/nearest_identity_null_domains.csv", "same column name", "copied", EV), ("validation", r"identity\.null_max\.summary\.\[\]\.\w+", "results/nearest_identity_null_summary.csv", "same column name", "copied", EV),
 ("validation", r"identity\.null_max\.draws", "src/config.py (NEAREST_NULL_DRAWS = 10000); results/nearest_identity_null_summary.csv draws", "draws", "config constant; checked equal to the file", EV), ("validation", r"identity\.null_max\.seed", "src/config.py", "NEAREST_NULL_SEED", "config constant", EV),
 ("glossary", r"numbers\.ensemble_members_per_seed", "src/config.py", "M1_N_MEMBERS", "config constant", EG), ("glossary", r"numbers\.model_seeds", "src/config.py", "len(M1_SEEDS)", "config constant", EG), ("glossary", r"numbers\.ensemble_members_total", "src/config.py", "M1_N_MEMBERS * len(M1_SEEDS)", "config constants", EG),
 ("glossary", r"numbers\.near_limit_(low|high)", "src/config.py", "NEAR_LIMIT_LOW, NEAR_LIMIT_HIGH", "config constant", EG), ("glossary", r"numbers\.neighbour_radius_angstrom", "src/export_json.py (typed 5.0 A in NeighborSearch)", "-", "typed constant read from the exporter code", EG),
]
TEXTSRC = {"glossary": ("src/export_glossary.py (text typed in the exporter; a number inside a definition is checked only by the source quote of that definition, not read from a result file)", "typed text"),
           "domain": ("src/export_json.py (text typed in the exporter: LIMITS, notes, provenance)", "typed text"), "validation": ("src/export_validation.py", "typed text"), "ranking": ("src/export_ranking.py", "typed text"), "index": ("src/export_json.py", "typed text"),
           "html": ("viewer/index.html (text in the page body)", "typed text")}

# ------------------------------------------------------------------ registry of page lines that format or count a number (snippet unique to the line, what is shown, computed from)
PAGE = [
 ("const f2 = (x)", "formatter: two decimals, minus sign", "no number of its own"), ("const fs = (x, nd)", "formatter: nd decimals, minus sign", "no number of its own"),
 ("tpl(S.gloss.legend.domain, { mmin:", "range of measured, M1 and M2 values of the selected domain (shown in the key)", "min and max over variants.[].measured, m1_prediction, m2_prediction of the domain file (computeRanges)"),
 ("const [lo, hi] = range, ok = hi > lo, pct =", "a value in context: the position within the range as a percentage (the marker on the bar)", "the displayed value and its range (min, max of the domain file's values); percentage = round(100 * (value - min) / (max - min))"),
 ("const txt = ok ? tpl(template || S.gloss.context.template", "tooltip and aria-label of a bar: range ends and the percentage (UI fix: no longer written on the page)", "the displayed value and its range (min, max of the domain file's values); percentage as above"),
 ("function flagText(p)", "flag text: n_out_of_range, n_variants, near-limit bounds", "positions.[].n_out_of_range, n_variants; glossary.json numbers.near_limit_low, near_limit_high (config.py)"),
 ("err ? tpl(G.legend.error", "colour-scale legend ends (value or error)", "min and max over positions.[] of measured_mean and m?_predicted_mean; for error, plus or minus the largest absolute m?_mean_error (extent())"),
 ("h(\"span\", {}, f2(hi) + \" \" + G.ui.units)", "colour-bar end values", "the same extent()"),
 ("const label = G.ui.position + ", "accessible label of a strip cell: position, PDB number, value", "positions.[].pos, pdb_resnum, pdb_icode, and the plotted metric of the position"),
 ("rows.push(h(\"tr\", { \"data-mut\": a", "substitution table: measured, prediction, residual", "variants.[].measured, m?_prediction, m?_residual of the domain file"),
 ("sp == null ? G.ui.spread_not_saved : sp.toFixed(2)", "substitution table: ensemble_spread", "variants.[].m?_ensemble_spread of the domain file"),
 ("const num = (cls, f, x) =>", "position and variant panels: a number with two decimals", "positions.[].* or variants.[].* of the domain file"), ("p.rsa == null ? h(\"span\", { class: \"sm\"", "position panel: rsa", "positions.[].rsa"),
 ("const pred = m.predictions, oof =", "variant panel: spread format (inside Details)", "variants.[].m?_ensemble_spread"), ("term(\"measured\", G.ui.measured)", "variant panel: measured value and its place in the domain range", "variants.[].measured; range as above"),
 ("num(\"mid\", kk + \"_prediction\"", "variant panel: M1 and M2 prediction (cells of the three-cell strip)", "variants.[].m1_prediction, m2_prediction"), ("h(\"span\", { class: \"res\" }, term(\"error\", G.ui.residual_label)", "variant panel: M1 and M2 residual", "variants.[].m1_residual, m2_residual"),
 ("h(\"td\", { class: \"val\" }, f2(r.prediction))", "ranking table: rank (row number), prediction, spread, measured", "ranking.json global_lists.[] or the domain file; the rank is the row number, starting at 1"),
 ("tpl(G.ui.rank_recall_value", "ranking: saved top-k recall, k and n of the selected domain", "ranking.json recall.<domain>.{m}.{subset}.recall, k, n"), ("tpl(G.ui.rank_global_recall", "ranking: mean and sd of the saved recall over the domains of a set", "ranking.json recall_mean.*.{m}.{subset}.domains, recall_mean, recall_sd"),
 ("t.toFixed(o.nd)", "axis tick labels of the regime and gap figures", "layout: the tick values are typed in the page (0 to 1 step 0.2; 0 to 0.15 step 0.05); no data"), ("tip: m.label + \", \" + U(\"val_regime_\" + rg)", "regime figure marker (position and tooltip)", "validation.json dev.cells.{m}.{r}.rho_mean and bar ends (fold_min, fold_max; rho_mean plus or minus rho_sd; or plus or minus seed_sd)"),
 ("return sealed ? [m.label, rg, fs(c.rho_mean, 4)", "regime table cells", "validation.json dev.cells or sealed.cells: rho_mean, rho_sd, fold_min, fold_max, seed_sd, recall_mean, domains, variants"),
 ("note: zero ? G.ui.val_gap_zero : null", "gap figure marker and tooltip", "validation.json dev.gap.{m}.gap, lo, hi"), ("plainTable([G.ui.val_th_method, G.ui.val_th_gap", "gap table cells", "validation.json dev.gap.{m}.gap, lo, hi"),
 ("t <= hi + 1e-9; t += step", "scatter axis ticks", "derived: floor and ceil to 0.5 of the minimum and maximum of the shown measured and predicted values; step 0.5 or 1"),
 ("tpl(G.ui.val_scatter_caption", "scatter caption: n points, per-domain rho and recall", "n = number of plotted variants (domain file); rho and recall from validation.json per_domain.<domain>.{m}"),
 ("for (let t = 0; t <= 0.5001; t += 0.1)", "identity strip axis ticks", "layout: ticks typed in the page (0 to 0.5 step 0.1); no data"), ("\"data-id\": String(r.nearest_id_short)", "identity strip dot position and tooltip", "validation.json identity.rows.[].nearest_id_short"),
 ("const selTxt = tpl(G.ui.val_id_sel", "identity sentence of the selected domain", "validation.json identity.rows.[] (nearest_id_short, id_aln_of_that_pair, tie range, n_training_domains, median_id_short_all_training, nearest_id_aln, ties)"),
 ("const pc = (k)", "percentage of the draws (from the integer count)", "validation.json identity.null_max.rows.[].null_ge_observed_*: round(count / 10) / 10"), ("const nullTxt = tpl(G.ui.val_id_sel_null", "shuffled-highest sentence of the selected domain", "validation.json identity.null_max.rows.[] and identity.null_max.draws"),
 ("const tab = plainTable(head, I.summary.map", "identity summary table cells", "validation.json identity.summary.[]"), ("const ntab = plainTable(nhead", "shuffled-highest table cells", "validation.json identity.null_max.summary.[]"),
 ("$(\"val-id\").replaceChildren(", "identity: real and null means in the text", "validation.json identity.summary.[] (rows 'all 2016' and 'shuffled null', id_short mean); identity.null_max.draws, seed"),
 ("const a = hex(stops[i])", "colour interpolation of the scale", "no displayed number: the colours are in the THEME block of the page"),
 ("data-method\": r.id, \"data-group\"", "position of a regime or gap marker and its bar ends", "the value (validation.json dev.cells or dev.gap) mapped by the linear axis scale of the figure; data-* attributes repeat the value for the test"),
 ("\"data-xq025\"", "position of the shuffled-highest marks (line, box, median tick)", "validation.json identity.null_max.summary.[] (min, q025, median, q975, max, id_short) mapped by the identity axis scale"),
 ("rows = C.dev_folds.map((f)", "counts table: domains and variants per C-primary fold", "validation.json counts.dev_folds.[]"), ("rows.push([G.ui.val_counts_dev", "counts table: development and sealed totals", "validation.json counts.dev_domains, dev_variants, sealed_domains, sealed_C_variants"),
 ("for (const v of [\"10\", \"20\", \"50\", \"k\"])", "ranking rows selector: the options 10, 20, 50 (and the default 20)", "typed in the page (a choice, not a data value); k for a domain is the saved k of ranking.json"),
 ("tpl(U(\"v3d_desc\")", "3D panel: structure resolution", "metadata.structure.resolution_angstrom of the domain file"),
]
FMT = re.compile(r"toFixed\(|\bfs\(|\bf2\(|String\(\w+\.\w+\)|Math\.round|\bsvg\b.*\bt\b.*toFixed")

# ------------------------------------------------------------------ helpers
def norm_key(k):
    if re.fullmatch(r"[A-Z0-9]+_[A-Z0-9]+", k): return "*"
    if k in ("M1", "M2", "B0", "B1", "B2"): return "{m}"
    if k in ("A", "B", "C"): return "{r}"
    return k

def walk(o, path, out):
    if isinstance(o, dict):
        for k, v in o.items(): walk(v, path + [norm_key(k)], out)
    elif isinstance(o, list):
        for v in o: walk(v, path + ["[]"], out)
    else: out[".".join(path)].append(o)

TOK = re.compile(r"(?<![\w.])[-−]?\d[\d,]*(?:\.\d+)?(?![\w])|(?<![\w.\-−])\d[\d,]*(?:\.\d+)?(?![\w])")
def text_tokens(s):
    s = re.sub(r"[0-9a-fA-F]{32,}", " ", s); s = re.sub(r"\d{4}-\d{2}-\d{2}(T[\d:.]+Z?)?", " ", s); s = re.sub(r"https?://\S+", " ", s)
    return [t.replace(",", "").lstrip("-−") for t in TOK.findall(s) if re.search(r"\d", t)]

def rnd(v, d): return str(Decimal(repr(float(v))).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP))

def log_blocks():
    t = BRIEF.read_text().split("\n"); i = next(k for k, l in enumerate(t) if l.startswith("## 12. Log")); t = t[i + 1:]; blocks = []; cur = None
    for l in t:
        if re.match(r"^(#{3,4} |\*\*2026-|2026-12-1\d \(|- 2026-)", l): cur = [l, [l]]; blocks.append(cur)
        elif cur is None: cur = [l, [l]]; blocks.append(cur)
        else: cur[1].append(l)
    return [(b[0][:90], "\n".join(b[1])) for b in blocks if "src/audit_traceability.py" not in "\n".join(b[1])]      # this audit's own Log entry is not read: it must not make the gaps it lists look closed

class Log:
    def __init__(self, blocks):
        self.blocks = blocks; self.text = "\n".join(b[1] for b in blocks); self.tokens = set(t.replace(",", "").lstrip("-+−") for t in re.findall(r"[-+−]?\d[\d,]*(?:\.\d+)?", self.text))
    def names(self, files):
        """(all_named, some_named, heads, missing, words): the Log names EVERY file / config name in `files` (all_named), at least one (some_named); heads = first two Log entries naming one; missing = names that no Log entry contains and no phrase covers;
        words = config names the Log does not contain but describes in words (PHRASES: the constant's meaning, written in this script; informational, listed as a gap).
        Keys: the base name of every file path in the text, and every config name in capitals (for a source in src/config.py the constant must be named: the file name alone does not count).
        A file of an m1/m2 pair counts as named if either file of the pair is named; a structure file <PDB>.pdb counts as named if the Log names the folder structures/, a domain file <domain>.json if it names viewer/data."""
        keys = set()
        for f in files:
            for m in re.findall(r"(?:results|data|src|viewer)/[\w./<>-]+\.(?:csv(?:\.gz)?|py|json|log|pdb)|[\w-]+\.(?:csv(?:\.gz)?|py|json)", f): keys.add("structures/" if m.endswith("<PDB>.pdb") else "viewer/data" if m.endswith("<domain>.json") else pathlib.Path(m).name)
            consts = set(re.findall(r"\b[A-Z][A-Z0-9_]{3,}\b", f)); keys |= consts
            if consts: keys.discard("config.py")
        def present(k): return any((k in b) or (re.search(r"m[12]", k) and any(re.sub(r"m[12]", e, k, count=1) in b for e in ("m1", "m2"))) for _, b in self.blocks)
        hit = {k for k in keys if present(k)}; words = {k for k in keys - hit if k in PHRASES and re.search(PHRASES[k], self.text, re.I)}; heads = [h for h, b in self.blocks if any(k in b for k in hit)]
        return (bool(keys) and (hit | words) == keys, bool(hit | words), heads[:2], sorted(keys - hit - words), sorted(words))
    def value(self, v):
        """value_named / small_integer / none-by-value for one number"""
        if isinstance(v, bool): return "small_integer"
        if isinstance(v, int) or (isinstance(v, float) and v == int(v) and abs(v) < 1e9 and "." not in repr(v)):
            iv = int(abs(v)); return "small_integer" if iv < 100 else ("value_named" if str(iv) in self.tokens else "not_named")
        if isinstance(v, float):
            a = abs(v)
            if a == 0 or a == int(a): return "small_integer" if a < 100 else ("value_named" if str(int(a)) in self.tokens else "not_named")
            return "value_named" if any(rnd(a, d) in self.tokens for d in (3, 4, 5, 6)) else "not_named"
        return "not_named"

PHRASES = {"TOPK_FRAC": r"top-10%|ceil\(", "M1_N_MEMBERS": r"bootstrap members|ensemble members", "M1_SEEDS": r"3 seeds|three seeds|model seeds", "NEAR_LIMIT_LOW": r"near the assay limit|near-limit|near assay limit|dynamic range", "NEAR_LIMIT_HIGH": r"near the assay limit|near-limit|near assay limit|dynamic range",
           "GLOBAL_ROWS": r"top 50|50 variants|50 development|50 highest", "M1_FEATURES": r"17 (hand-built )?features|17 features", "M2_FEATURES": r"26 features|26-feature|17 \+ 9", "MODEL": r"MODEL records|models in the (source|PDB)|n_models|NMR models", "N_BOOTSTRAP": r"2,?000 (bootstrap )?resamples|2,?000 resamples", "NEAREST_NULL_SEED": r"20261250"}
KEYWORDS = [(r"positions\.\[\]\.m\(1\|2\)_mean_error", r"mean error|mean_error"), (r"variants\.\[\]\.m\(1\|2\)_residual", r"residual"), (r"positions\.\[\]\.measured_mean", r"measured_mean|position mean|mean measured"),
            (r"positions\.\[\]\.m\(1\|2\)_predicted_mean", r"predicted_mean|position mean|mean predicted"), (r"positions\.\[\]\.neighbours_5A", r"neighbour"), (r"positions\.\[\]\.n_out_of_range", r"n_out_of_range|near the assay limit|near-limit|out_of_range"),
            (r"positions\.\[\]\.n_variants", r"n_variants|variants per position"), (r"metadata\.domain\.n_positions_without_shown_variants", r"without shown variants|hatched|n_positions_without"), (r"recall\.\*\.\{m\}\.\(all\|unflagged\)\.k", r"ceil"),
            (r"metadata\.numbering\.n_distinct_offsets", r"offset"), (r"metadata\.numbering\.numbering_mismatch_count", r"mismatch"), (r"variants\.\[\]\.pos", r"mutant"), (r"dev\.cells\.\{m\}\.\{r\}\.fold_\(min\|max\)", r"fold range|fold min|fold_min")]
def keyword_for(pattern_regex):
    for k, kw in KEYWORDS:
        if k == pattern_regex: return kw
    return None

def audit(log, say, drop=None):
    rows = []; gaps = []; kinds = {"index": [DATA / "index.json"], "ranking": [DATA / "ranking.json"], "validation": [DATA / "validation.json"], "glossary": [DATA / "glossary.json"]}
    idx = json.loads((DATA / "index.json").read_text()); kinds["domain"] = [DATA / e["file"] for e in idx["domains"]]; assert len(kinds["domain"]) == 64
    page = (VIEWER / "index.html").read_text(); jsreg = [r for i, r in enumerate(JSONREG) if i != drop]; unused = collections.Counter()
    for kind, files in kinds.items():
        nums = collections.defaultdict(list); txts = collections.defaultdict(collections.Counter)
        for f in files:
            out = collections.defaultdict(list); walk(json.loads(f.read_text()), [], out)
            for p, vs in out.items():
                for v in vs:
                    if isinstance(v, (int, float)) and not isinstance(v, bool): nums[p].append(v)
                    elif isinstance(v, str):
                        for t in text_tokens(v): txts[p][t] += 1
        regs = [r for r in jsreg if r[0] == kind]
        for p, vs in sorted(nums.items()):
            hit = [r for r in regs if re.fullmatch(r[1], p)]
            if len(hit) > 1: gaps.append(("AMBIGUOUS REGISTRY", kind, p, len(hit)))
            r = hit[0] if hit else None; stat = collections.Counter(log.value(v) for v in vs); key = p.split(".")[-1].replace("[]", ""); key = key if key else p.split(".")[-2]
            if r is None: gaps.append(("NO SOURCE MAPPING", kind, p, len(vs))); rows.append(dict(kind="json_numeric", rendered_file=kind, path_pattern=p, n_numbers=len(vs), example=vs[0], source_file="NO SOURCE MAPPING", source_column="", how="", exporter="", read_by_page=key in page, value_named=stat["value_named"], small_integer=stat["small_integer"], source_named_only=0, none=len(vs) - stat["value_named"] - stat["small_integer"], log_source_entries="")); continue
            allnamed, some, heads, missing, words = log.names([r[2]] + ([r[3]] if r[3] != "-" else [])); nn = len(vs) - stat["value_named"]; kw = keyword_for(r[1]); dn = "n.a. (copied or config)" if kw is None else ("yes" if re.search(kw, log.text, re.I) else "NO")
            if dn == "NO": gaps.append(("DERIVATION NOT DESCRIBED IN THE LOG", kind, p, len(vs)))
            rows.append(dict(kind="json_numeric", rendered_file=kind, path_pattern=p, n_numbers=len(vs), example=vs[0], source_file=r[2], source_column=r[3], how=r[4], exporter=r[5], read_by_page=key in page, value_named=stat["value_named"], small_integer=stat["small_integer"],
                             source_named_only=nn if allnamed else 0, source_partly_named=nn if (some and not allnamed) else 0, none=0 if some else nn, log_names_derivation=dn, log_not_named=" ".join(missing), log_named_in_words_only=" ".join(words), log_source_entries=" | ".join(heads)))
            if not some and nn: gaps.append(("NO LOG ENTRY (value or source)", kind, p, nn))
            elif some and not allnamed and nn: gaps.append(("SOURCE ONLY PARTLY NAMED IN THE LOG (not named: " + " ".join(missing) + ")", kind, p, nn))
            if words and nn: gaps.append(("CONFIG NAME NOT IN THE LOG, MEANING DESCRIBED IN WORDS (" + " ".join(words) + ")", kind, p, nn))
        for p, c in sorted(txts.items()):
            src, how = TEXTSRC[kind]; n = sum(c.values()); vn = sum(k for t, k in c.items() if t in log.tokens); named, _s, heads, _m, _w = log.names([src.split(" ")[0]])
            rows.append(dict(kind="number_in_text", rendered_file=kind, path_pattern=p, n_numbers=n, example=" ".join(sorted(c)[:6]), source_file=src, source_column="(number typed inside the text)", how=how, exporter=src.split(" ")[0], read_by_page="text shown", value_named=vn, small_integer=0,
                             source_named_only=(n - vn) if named else 0, none=0 if named else n - vn, log_source_entries=" | ".join(heads)))
            if not named and n - vn: gaps.append(("NO LOG ENTRY (value or source)", kind + " text", p, n - vn))
    # html body text
    b = page[page.index("<body"):]; b = re.sub(r"<script.*?</script>", " ", b, flags=re.S); b = re.sub(r"<[^>]+>", " ", b); toks = text_tokens(re.sub(r"\s+", " ", b)); c = collections.Counter(toks)
    rows.append(dict(kind="number_in_text", rendered_file="html", path_pattern="body text outside script and style", n_numbers=len(toks), example=" ".join(sorted(c)[:6]), source_file=TEXTSRC["html"][0], source_column="(number typed inside the text)", how="typed text", exporter="viewer/index.html", read_by_page="text shown", value_named=sum(k for t, k in c.items() if t in log.tokens), small_integer=0,
                     source_named_only=0, none=sum(k for t, k in c.items() if t not in log.tokens), log_source_entries=""))
    if sum(k for t, k in c.items() if t not in log.tokens): gaps.append(("NO LOG ENTRY (value or source)", "html text", "body text outside script and style: " + " ".join(sorted(t for t in c if t not in log.tokens)), sum(k for t, k in c.items() if t not in log.tokens)))
    # page lines
    L = page.split("\n"); reg = list(PAGE); seen = set(); lines_hit = collections.defaultdict(list)
    sc = page.index("<script", page.index("</style>")); first_line = page[:sc].count("\n") + 1
    for i, line in enumerate(L, 1):
        if i < first_line: continue
        m = [r for r in reg if r[0] in line]
        if FMT.search(line) and not m: gaps.append(("UNREGISTERED PAGE LINE", "html script", f"line {i}: " + line.strip()[:110], 1))
        for r in m: lines_hit[r[0]].append(i); seen.add(r[0])
    for r in reg:
        if r[0] not in seen and r[0] not in page: gaps.append(("STALE REGISTRY ENTRY", "html script", r[0][:80], 0))
    for r in reg:
        ln = lines_hit.get(r[0], []); srcs = r[2]; named, _s, heads, _m, _w = log.names(re.findall(r"[\w./-]+\.(?:csv|json|py)|[A-Z][A-Z_0-9]{4,}", srcs) or ["-"])
        rows.append(dict(kind="page_line", rendered_file="html script", path_pattern=("lines " + ",".join(map(str, ln))) if ln else "(line not found)", n_numbers=len(ln), example=r[1], source_file="(computed in the page from) " + srcs, source_column="", how="displayed number is formatted or computed here", exporter="viewer/index.html", read_by_page="yes", value_named="", small_integer="", source_named_only="", none="", log_source_entries=" | ".join(heads)))
    return rows, gaps

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--self-test", action="store_true"); a = ap.parse_args(); lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s, flush=True); lines.append(s)
    log = Log(log_blocks())
    if a.self_test:
        r0, g0 = audit(log, say); drop = next(i for i, r in enumerate(JSONREG) if r[1].startswith("variants") and "m(1|2)_residual" in r[1])
        r1, g1 = audit(log, say, drop=drop); new = [g for g in g1 if g not in g0]; ok1 = any(g[0] == "NO SOURCE MAPPING" and "m(1|2)" not in g[2] and "residual" in g[2] for g in new)
        empty = Log([("empty", "nothing")]); r2, g2 = audit(empty, say); ok2 = sum(int(r["none"] or 0) for r in r2 if r["kind"] != "page_line") > sum(int(r["none"] or 0) for r in r0 if r["kind"] != "page_line")
        say(f"self-test: one registry entry removed (variants.[].m?_residual): new gaps {[(g[0], g[2], g[3]) for g in new][:3]} -> {'caught' if ok1 else 'NOT CAUGHT'}")
        say(f"self-test: an empty Log: values with no Log entry {sum(int(r['none'] or 0) for r in r2 if r['kind'] != 'page_line'):,} against {sum(int(r['none'] or 0) for r in r0 if r['kind'] != 'page_line'):,} with the real Log -> {'caught' if ok2 else 'NOT CAUGHT'}")
        say("SELF-TEST " + ("PASS" if ok1 and ok2 else "FAIL")); raise SystemExit(0 if ok1 and ok2 else 1)
    import pandas as pd
    rows, gaps = audit(log, say); df = pd.DataFrame(rows); df.to_csv(OUT, index=False)
    num = df[df.kind != "page_line"]; tot = int(num.n_numbers.sum()); vn = int(num.value_named.sum()); sm = int(num.small_integer.sum()); so = int(num.source_named_only.sum()); no = int(num["none"].sum()); sp = int(num.source_partly_named.fillna(0).sum())
    say(f"traceability audit: {len(df)} rows written to {OUT.relative_to(ROOT)} (json numeric patterns {int((df.kind == 'json_numeric').sum())}, text-number patterns {int((df.kind == 'number_in_text').sum())}, page lines {int((df.kind == 'page_line').sum())})")
    say(f"Log: {len(log.blocks)} entries/blocks read from section 12 of PROJECT_BRIEF.md; {len(log.tokens)} distinct numbers in it")
    say(f"numbers covered (JSON numeric values + numbers inside texts + html body text): {tot:,}")
    for k in ("json_numeric", "number_in_text"):
        d = df[df.kind == k]; say(f"  {k}: {int(d.n_numbers.sum()):,} numbers; value named in the Log {int(d.value_named.sum()):,}; small integers {int(d.small_integer.sum()):,}; source named but not the value {int(d.source_named_only.sum()):,}; NO Log entry {int(d['none'].sum()):,}")
    say(f"  by file kind: " + "; ".join(f"{k} {int(g.n_numbers.sum()):,} (no Log entry {int(g['none'].sum()):,})" for k, g in num.groupby("rendered_file")))
    say(f"\nNUMBERS WITH NO LOG ENTRY (neither the value nor its source file or config name is named in the Log): {no:,} of {tot:,}")
    say(f"numbers whose value is named in the Log: {vn:,}; small integers (value not testable): {sm:,}; value not named, every source file or config name named: {so:,}; value not named, source only partly named: {sp:,}; value not named and no source named: {no:,}")
    nv = tot - vn - sm; say(f"numbers whose VALUE is not named in the Log (strict reading, small integers excluded): {nv:,} of {tot:,}")
    rd = num[(num.read_by_page == False)]; say(f"patterns whose key name does not occur in viewer/index.html (present in the JSON, not read by name): {len(rd)} patterns, {int(rd.n_numbers.sum()):,} numbers (heuristic string match)")
    say(f"\nGAPS (listed, nothing fixed): {len(gaps)}")
    for g in gaps: say(f"  {g[0]} | {g[1]} | {g[2]} | {g[3]}")
    unreg = [g for g in gaps if g[0] in ("UNREGISTERED PAGE LINE", "STALE REGISTRY ENTRY", "NO SOURCE MAPPING", "AMBIGUOUS REGISTRY")]
    say(f"\nregistry gaps (no source mapping, unregistered or stale page line, ambiguous): {len(unreg)}; patterns with numbers that have no Log entry: {len([g for g in gaps if g[0].startswith('NO LOG')])}")
    # the config-name claims that this script can check
    import config as C; ok = (len(C.M1_FEATURES), len(C.M2_FEATURES)) == (17, 26) and C.NEAREST_NULL_DRAWS == 10000; say(f"checked here: len(M1_FEATURES), len(M2_FEATURES) = {len(C.M1_FEATURES)}, {len(C.M2_FEATURES)} (the typed 17 and 26 of export_json.py): {ok}")
    LOG.parent.mkdir(exist_ok=True); LOG.write_text("\n".join(lines) + "\n")

if __name__ == "__main__":
    main()

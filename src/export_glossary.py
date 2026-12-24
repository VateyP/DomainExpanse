"""Write viewer/data/glossary.json, the text of the viewer that is not in the domain JSON files: the intro, "How to read this", the key, the "Colour by" explanations, the legend and context templates,
the definitions of every term, the interface labels (the colours are not here: they are in the THEME block of viewer/index.html). The viewer (viewer/index.html) holds no such text; it reads this file and the domain JSON files.
What:    every definition is written here from the actual export code, the schema, the plan and the Log, and carries its sources: file and an exact quote. The script FAILS if a quote is not found in its file, so a definition cannot drift
         from the text it cites. Numbers in the text (flag limits, ensemble size, neighbour radius) are read from src/config.py and src/export_json.py, not typed.
Inputs:  src/config.py, src/export_json.py, src/mapping.py, src/features.py, src/flags.py, src/train_m1.py, src/seal_heldout.py, docs/viewer_schema.md, docs/analysis_plan.md, viewer/index.html (one comment), ../PROJECT_BRIEF.md (the brief and its Log).
Outputs: viewer/data/glossary.json, results/logs/export_glossary.txt (the printout).
Usage:   python -I src/export_glossary.py
         python -I src/export_glossary.py --self-test   (a quote that is not in its file must stop the build)"""
import sys, pathlib, json, re, argparse, datetime
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from config import *
import no_sealed; no_sealed.install()

OUT = ROOT / "viewer" / "data" / "glossary.json"
FILES = {"src/config.py": ROOT / "src/config.py", "src/export_json.py": ROOT / "src/export_json.py", "src/mapping.py": ROOT / "src/mapping.py", "src/features.py": ROOT / "src/features.py", "src/flags.py": ROOT / "src/flags.py",
         "src/train_m1.py": ROOT / "src/train_m1.py", "src/seal_heldout.py": ROOT / "src/seal_heldout.py", "docs/viewer_schema.md": ROOT / "docs/viewer_schema.md", "docs/analysis_plan.md": ROOT / "docs/analysis_plan.md",
         "src/check_empty_positions.py": ROOT / "src/check_empty_positions.py", "src/baseline_metrics.py": ROOT / "src/baseline_metrics.py", "src/final_eval.py": ROOT / "src/final_eval.py", "src/eval_m1.py": ROOT / "src/eval_m1.py", "src/report_sealed.py": ROOT / "src/report_sealed.py", "src/nearest_identity.py": ROOT / "src/nearest_identity.py", "src/nearest_identity_null.py": ROOT / "src/nearest_identity_null.py", "src/trim_structures.py": ROOT / "src/trim_structures.py", "viewer/index.html": ROOT / "viewer/index.html", "PROJECT_BRIEF.md": ROOT.parent / "PROJECT_BRIEF.md"}
SCHEMA_V = "1"

def Q(file, quote):
    """a source: the file and an exact quote from it (checked later)"""
    return dict(file=file, quote=quote)

def verify(node, files, path="", errs=None):
    errs = [] if errs is None else errs
    if isinstance(node, dict):
        if set(node) == {"file", "quote"}:
            p = files.get(node["file"])
            if p is None or not pathlib.Path(p).exists(): errs.append(f"{path}: file {node['file']} not found")
            elif node["quote"] not in pathlib.Path(p).read_text(): errs.append(f"{path}: quote not found in {node['file']}: {node['quote'][:90]!r}")
        else:
            for k, v in node.items(): verify(v, files, f"{path}/{k}", errs)
    elif isinstance(node, list):
        for i, v in enumerate(node): verify(v, files, f"{path}[{i}]", errs)
    return errs

def count_sources(node):
    if isinstance(node, dict): return 1 if set(node) == {"file", "quote"} else sum(count_sources(v) for v in node.values())
    if isinstance(node, list): return sum(count_sources(v) for v in node)
    return 0

def build():
    ej = FILES["src/export_json.py"].read_text(); radius = re.search(r"ns\.search\(a\.coord, ([0-9.]+), level=\"R\"\)", ej).group(1)
    N = M1_N_MEMBERS * len(M1_SEEDS); LOW, HIGH = NEAR_LIMIT_LOW, NEAR_LIMIT_HIGH
    num = dict(ensemble_members_per_seed=M1_N_MEMBERS, model_seeds=len(M1_SEEDS), ensemble_members_total=N, near_limit_low=LOW, near_limit_high=HIGH, neighbour_radius_angstrom=float(radius))
    minus = lambda x: str(x).replace("-", "−")
    SCH = "docs/viewer_schema.md"; BR = "PROJECT_BRIEF.md"; EJ = "src/export_json.py"; MP = "src/mapping.py"; TR = "src/train_m1.py"; FL = "src/flags.py"; CF = "src/config.py"; PL = "docs/analysis_plan.md"; IX = "viewer/index.html"
    Qsign = Q(BR, "higher = more stable (positive = stabilising)"); Qddg = Q(BR, "ΔΔG = ΔG(mutant) − ΔG(wild type) with ΔG the unfolding free energy; positive is stabilising")
    Qresid = Q(SCH, "measured minus predicted. A positive residual means the model under-predicted stability.")
    Qpred = Q(TR, "prediction = mean over all members of all seeds; std = population std over those members.")
    Qkind = Q(SCH, "each variant was predicted by a model that never saw its whole bundle (regime C primary, five outer folds)")
    Qflag = Q(FL, "flag variants near the assay limits. implied dG = wild-type dG + DMS_score.")
    QflagCfg = Q(CF, 'flag "near assay limit" if < LOW or > HIGH')
    Qrange = Q(BR, "Assay dynamic range for ΔG is −1 to 5 kcal/mol (ΔG outside it is unreliable and clipped in the paper).")
    Qsite = Q(EJ, '["out_of_dynamic_range"] if nor else []')
    Qwithheld = Q(SCH, "A dev domain also has a few variants in the sealed A and B sets. They are not exported.")
    Qempty = Q(SCH, "A position with no shown variant has `null` means and `n_variants` 0. It is either withheld for the sealed set or not assayed; the viewer cannot tell which.")
    Qsealed = Q(SCH, "whose variants were held back whole (regime C, sealed)")
    terms = [
        dict(id="wild_type", label="Wild type", definition="The amino acid that the natural, unmutated domain has at this position. The assayed sequence is the wild-type sequence; every variant changes one position of it.",
             sources=[Q(SCH, "(the full assayed wild-type sequence, one letter per residue)"), Q(EJ, 'V["wt_aa"] = V.mutant.str[0]')]),
        dict(id="mutant", label="Mutant", definition="The amino acid that replaces the wild type in a variant. A variant is named wild type, position, mutant: A10C is alanine at position 10 changed to cysteine.",
             sources=[Q(SCH, "the variant id, for example `A10C` (wild type, assayed position, mutant)"), Q(EJ, 'V["mut_aa"] = V.mutant.str[-1]')]),
        dict(id="position", label="Position", definition="The place in the assayed sequence, counted from 1. The number under each cell is the PDB residue number, which can differ because it follows the numbering of the structure file.",
             sources=[Q(SCH, "position in the assayed sequence (1-based)")]),
        dict(id="structure3d", label="3D structure panel",
             definition="The experimental structure file of the domain, trimmed to the exported chain and the first model, drawn as a cartoon coloured by the same Colour by setting as the strip (grey: no shown variant, or a PDB residue that is not an assayed position). The selected residue is drawn as sticks and its neighbours within 5 Å as thin sticks; the neighbours are taken from the data file, not recomputed in the page. Residues are matched to strip positions by the chain, residue number and insertion code stored in the data file, never by a fixed chain or an offset. It is the experimental structure only: no claim of a measured structural change for a mutant. An NMR entry shows the first model of an ensemble.",
             sources=[Q(BR, "**No claim of measured structural change for a mutant.**"), Q(EJ, "5 A neighbours (heavy atoms, first model, same chain)"), Q("src/trim_structures.py", "first model only, exported chain only, protein atoms only"), Q(SCH, "chain, residue number and insertion code in the PDB file"),
                      Q(EJ, "NMR entry: first model of an ensemble")]),
        dict(id="pdb_residue", label="PDB residue number", definition="The residue number of that position in the experimental structure file (PDB), with an insertion letter if the file has one. It comes from an alignment of the assayed sequence to the sequence of the structure; no constant offset is assumed.",
             sources=[Q(MP, "map ProteinGym target_seq positions to PDB residues by sequence alignment (never a constant offset)"), Q(SCH, "chain, residue number and insertion code in the PDB file")]),
        dict(id="rsa", label="Relative solvent accessibility (RSA)",
             definition="How exposed the residue is to solvent in the experimental structure: the residue's solvent-accessible surface area (Shrake-Rupley, on the chosen chain only) divided by a reference maximum area for that amino-acid type. Near 0 is buried; near 1 or above is exposed. The Log calls RSA below 0.20 buried and above 0.5 exposed. The saved value can exceed 1. The Biopython version in the data file was recorded at export, not the original burial run. A modified residue stored as HETATM (for example selenomethionine, MSE) has no burial value: the saved map has none for it.",
             sources=[Q(EJ, 'biopython_version_note="recorded at export, not the original burial run"'), Q(EJ, "stored as HETATM (modified amino acid); accepted by the one rule is_residue() in src/export_json.py"), Q(EJ, "rsa = Biopython Shrake-Rupley SASA on the chosen chain divided by the Sander maximum-accessibility table"), Q(MP, "rsa = r.sasa / MAXACC.get(r.get_resname(), np.nan)"), Q(MP, "# solvent accessibility on the chosen chain only (monomer burial)"),
                      Q(SCH, "(can exceed 1; the model features clip it to 0..1)"), Q(BR, "Buried (RSA < 0.20)"), Q(BR, "Exposed control (RSA > 0.5)")]),
        dict(id="neighbours", label="Residues within 5 Å",
             definition=f"Other residues of the same chain, in the first model of the structure, that have at least one heavy (non-hydrogen) atom within {radius} Å of a heavy atom of this residue. Sequence neighbours are included. Counted from the bundled PDB file when the data were exported; PDB residues that are not part of the assayed sequence are counted separately.",
             sources=[Q(SCH, "residues that have at least one heavy atom within 5.0 Å of a heavy atom of this residue, in the same chain and the same first model, protein residues only (standard residues, and modified amino acids stored as HETATM such as MSE), sequence neighbours included"),
                      Q(EJ, f'ns.search(a.coord, {radius}, level="R")'), Q(EJ, 'if a.element == "H": continue'), Q(EJ, "n_neighbours_5A_unmapped")]),
        dict(id="ensemble_spread", label="ensemble_spread",
             definition=f"How much the {N} ensemble members disagree about one variant: the population standard deviation of their predictions ({M1_N_MEMBERS} bootstrap members for each of {len(M1_SEEDS)} model seeds). A small spread means the members agree. It is not an error bar, not a confidence and not a probability, and no calibration or coverage claim is made for it. It exists for development (out-of-fold) predictions only; the sealed run did not save it.",
             sources=[Qpred, Q(CF, "M1_N_MEMBERS = 10"), Q(EJ, "Not an interval, not a confidence."), Q(EJ, "Not available: the sealed run saved predictions only")]),
        dict(id="withheld", label="Withheld",
             definition="A variant, or a whole position, that exists in the data but is not shown here. A development domain also has variants in the sealed A and B sets, and sealed B takes whole positions; they are kept out of the viewer. A hatched cell means: no shown variant: withheld for the sealed set, or not assayed; the viewer cannot tell which. Its value is unknown, not zero. (The project's own counts, results/empty_positions.csv, show that in the 56 development domains every position with no shown variant is withheld; the viewer itself does not know this.)",
             sources=[Qwithheld, Qempty, Q("src/seal_heldout.py", "B = whole (domain, position) groups from non-sealed domains, A = random variants from what remains not at a sealed B position"), Q("src/check_empty_positions.py", "the two numbers should be equal if the empty positions are the sealed B groups")]),
        dict(id="flagged", label="Flagged (near the assay limit)",
             definition=f"A variant is flagged when its implied ΔG (the domain's wild-type ΔG plus the measured score) is below {minus(LOW)} or above {HIGH} kcal/mol. The paper gives a ΔG range of −1 to 5 kcal/mol; outside it a value is unreliable. The margin of 0.5 inside each edge is a margin of 0.5 chosen by the project, not from the paper: the project's Log records no reason for the value 0.5. The rule was fixed on 2026-12-12, before any trained-model score existed. A site is flagged when at least one of its shown variants is flagged; the triangle gives k of n. A site would also be flagged for a PDB numbering mismatch; none exists in these domains.",
             sources=[Qflag, QflagCfg, Qrange, Qsite, Q(EJ, '["numbering_mismatch"] if pm.status[i] != "match" else []'), Q(BR, "variants whose implied ΔG sits within 0.5 of an edge are near the window limit"), Q(PL, "Near-assay-limit rule (owner approved 2026-12-12, FROZEN)"), Q(BR, "Rule frozen (owner approved)"), Q(BR, "near-assay-limit rule frozen; baselines B0 to B2, metric harness, regimes A, B, C; no trained model")]),
        dict(id="held_out_fold", label="Held-out fold k",
             definition="Development domains were grouped into bundles (domains that share a Pfam clan, or a Pfam family where there is no clan, or a CATH topology), and the bundles were spread over five folds. \"Held-out in fold k\" means this domain's bundle is in fold k: each of its predictions comes from models that never saw the whole bundle. Such predictions are called out-of-fold.",
             sources=[Qkind, Q(PL, "shared Pfam clan, or Pfam family where there is no clan, or shared CATH topology"), Q(PL, "C primary (Pfam clan/family OR CATH topology)")]),
        dict(id="sealed", label="Sealed",
             definition="Eight domains, in four bundles, were set aside whole and scored once with the final models. \"Sealed, final model\" means this domain is one of them: its predictions come from the final model, fitted once on all development variants. They are not out-of-fold, and sealed values must not be compared with development values.",
             sources=[Qsealed, Q(SCH, "fitted once on all development variants"), Q(EJ, "Sealed C is a single seeded draw of 8 domains from 4 bundles"), Q(EJ, "Sealed values must not be compared with development values.")]),
        dict(id="measured", label="Measured value",
             definition="The measured stability change of a variant, ΔΔG = ΔG(variant) − ΔG(wild type), from Tsuboyama et al. 2023, Nature 620, 434-444 (cDNA-display proteolysis data, distributed through ProteinGym; column DMS_score). Higher is more stable; negative is destabilising. Unit: kcal/mol, as in the paper. The data files do not state the unit of DMS_score. The project's cross-check supports the scale: the value in the paper's ΔG table equals the wild-type ΔG plus DMS_score (to within 1e-9) in 93.07% of 62,632 rows, within 0.1 in 97.4%. That check itself rests on an inference that the paper's table is in kcal/mol, which the Log lists as unverified.",
             sources=[Qsign, Qddg, Q(BR, "the median ΔΔG is −0.59 kcal/mol"), Q(BR, "is ΔΔG = dG_variant − dG_wild-type with higher = more stable"), Q(EJ, "Data: Tsuboyama et al. 2023, Nature 620, 434-444 (doi 10.1038/s41586-023-06328-6)"), Q(BR, "Fig5 value equals `wt_dg_med + DMS_score` exactly (< 1e-9) in 93.07% of the 62,632 rows, within 0.01 in 93.6%, within 0.1 in 97.4%"), Q(BR, "Unverified:** that Fig5 cells are dG in kcal/mol (inferred from agreement, no dictionary)")]),
        dict(id="predicted", label="Predicted value",
             definition=f"A model's estimate of the same quantity for the same variant: the mean of the predictions of its {N} ensemble members. M1 uses 17 hand-built features; M2 adds 9 features from the ESM-2 protein language model. Development domains show out-of-fold predictions; the sealed domain shows final-model predictions.",
             sources=[Qpred, Qkind, Q(SCH, "`\"out_of_fold\"` (dev) or `\"final_model\"` (sealed)")]),
        dict(id="error", label="Error / residual",
             definition="Residual = measured minus predicted, in the same units. Positive: the measured value is higher than predicted, so the model predicted too low (it under-predicted stability). Negative: the measured value is lower than predicted, so the model predicted too high (it over-predicted stability). The error of a position is the mean residual over its shown variants.",
             sources=[Qresid]),
        dict(id="position_mean", label="Position mean",
             definition="The average of a quantity (measured, predicted or error) over all shown variants at one position. It includes the flagged variants; none is excluded.",
             sources=[Q(EJ, "Position means (measured, predicted and error) are taken over all shown variants at the position, including the variants flagged as near the assay limit; none is excluded.")]),
        dict(id="domain_range", label="Domain range",
             definition="The lowest and highest value among all shown variants of the selected domain, computed in the viewer from the data file for the measured value, for each model's prediction and for each model's residual. A value's place in the range is shown as the percentage of the way from the lowest to the highest.",
             sources=[Q(IX, "// domain range: min and max over all shown variants of this domain")]),
        dict(id="top_k_recall", label="Top-k recall",
             definition="Of the k variants of a domain with the highest predicted value, the share that are also among the k variants with the highest measured value, with k = ceil(0.10 × the number of variants of the domain), so k is about 10% of the domain. 1 means the two sets of k variants are the same. A ranking made at random is expected to give about 0.10 (k divided by n). It is a result saved by the project's evaluation (development domains: out-of-fold predictions; sealed domains: scored once with the final models, using the saved results file). The viewer reads it through viewer/data/ranking.json and does not recompute it. It describes the whole domain, not one row of a list. Ties between equal predictions were broken with a seeded random key in the evaluation.",
             sources=[Q(CF, "top-k recall with k = ceil(0.10 * n variants of the domain)"), Q("src/baseline_metrics.py", "k = math.ceil(TOPK_FRAC * n)"), Q(CF, "seeded random tie-break when ranking predictions that tie"), Q("src/final_eval.py", "k = math.ceil(TOPK_FRAC * n)")]),
        dict(id="regimes", label="Regimes A, B and C",
             definition="Three ways of holding data out, each scored out-of-fold (every prediction comes from a model that did not see that variant, position or bundle) inside a nested cross-validation on the development set. Regime A: variants are assigned to folds at random, so the training data can hold other variants at the same position. Regime B: all variants at one position go to the same fold. Regime C (primary): whole bundles of domains go to the same fold (domains that share a Pfam clan, or a Pfam family where there is no clan, or a CATH topology), so a held-out domain has no annotated relative in training. The score is the Spearman rho between predicted and measured values within each domain, averaged over the domains.",
             sources=[Q(CF, "A = KFold(shuffle) on variants, B = GroupKFold(shuffle) on (domain, position)"), Q(CF, "Primary regime C: link two domains if they share a Pfam clan (Pfam family when the family has no clan) OR a CATH topology"), Q(PL, "nested cross-validation on the rest"), Q("src/eval_m1.py", "per-domain Spearman rho and top-10% recall")]),
        dict(id="baselines", label="Baselines B0, B1, B2",
             definition="B0 predicts a variant by the mean measured value of the same wild-type to mutant amino-acid pair in the training folds (its only fitted numbers). B1 is the BLOSUM62 score of the substitution. B2 is the burial times the change in Kyte-Doolittle hydropathy, (1 - RSA) x (KD[mutant] - KD[wild type]). B1 and B2 have no fitted parameters, so their score does not depend on the regime and their leakage gap is 0 by construction. The baselines were not scored on the sealed set.",
             sources=[Q(PL, "mean `DMS_score` by (wild-type, mutant) amino-acid pair on the training folds"), Q(PL, "BLOSUM62 score of (wild-type, mutant) from Biopython `substitution_matrices`; no fitting."), Q(PL, "`(1 - RSA) * (KD[mutant] - KD[wild-type])`"), Q(PL, "The baselines have no fitted parameters apart from B0's pair means."), Q(PL, "Baselines (RANDOM, B0, B1, B2) are not scored on the sealed set in this run")]),
        dict(id="baseline_caveat", label="Caveat on the baseline scores",
             definition="The first baseline scores (B0, B1, B2, random, same-position mean) on the old 64-domain splits were seen before the sealed-set design was chosen. No trained-model score existed then, and the sealing rules were written before the draw.",
             sources=[Q(PL, "The first baseline scores (B0, B1, B2, random, same-position mean) on the old 64-domain splits were seen before this decision"), Q(PL, "**No trained-model score exists.**")]),
        dict(id="leakage_gap", label="Leakage gap",
             definition="The mean per-domain rho in regime A minus the mean per-domain rho in regime C primary, over the same development domains. A positive gap means the score was higher when variants or positions of the same domains could be in training than when whole bundles of domains were held out. The lower and upper bounds (lo, hi) come from a paired bootstrap over domains (2,000 resamples). It is computed for the development set only: on the sealed set regimes A and C use different domains, so no gap is computed there.",
             sources=[Q("src/eval_m1.py", "leakage gap A minus C with a domain bootstrap"), Q("src/eval_m1.py", "paired bootstrap over domains"), Q(CF, "N_BOOTSTRAP = 2000"), Q("src/report_sealed.py", "No leakage gap is computed on the sealed set (A and C use different domains)")]),
        dict(id="nearest_identity", label="Nearest-training-domain identity",
             definition="The sequence identity of a held-out domain to the most similar domain in its training set. Identity is matches divided by the length of the shorter sequence in a global BLOSUM62 alignment (gap open -10, extend -0.5); matches divided by the alignment length is shown beside it. The training set of a development domain is the development domains in the other folds of regime C primary; for a sealed domain it is all 56 development domains. The nearest identity is a maximum over many pairs, so it is expected to lie above the average pair. In this project the identity of real domain pairs is almost the same as that of shuffled sequences, so identity does not show that two domains are similar, and a low value does not show that a held-out domain is unrelated to the training domains: the bundles were defined by Pfam and CATH labels, not by identity. Pairs with several equally good alignments have an identity uncertain by a few percentage points.",
             sources=[Q(BR, "matches / length of the shorter sequence, global BLOSUM62 alignment (gap open -10, extend -0.5)"), Q("src/nearest_identity.py", "sealed domains = the 56 development domains"), Q(PL, "The real distribution is almost the same as the null"), Q(PL, "Identity near a threshold is therefore uncertain by a few percentage points.")]),
    ]
    colour_by = [
        dict(id="measured", label="measured mean", explanation="The measured value (ΔΔG, kcal/mol; higher = more stable) averaged over the variants shown at each position. Red = less stable, blue = more stable, with magenta and purple between.", sources=[Qsign, Q(EJ, "Position means (measured, predicted and error) are taken over all shown variants")]),
        dict(id="predicted", label="predicted mean", explanation="The chosen model's prediction averaged over the same variants, on the same scale as the measured mean, so the two can be compared by eye.", sources=[Qpred, Qkind]),
        dict(id="error", label="error (measured − predicted)", explanation="The mean of measured minus predicted over the same variants. Purple (positive): measured is above predicted, so the model predicted too low. Blue (negative): measured is below predicted, so the model predicted too high. Near white (light grey): the prediction is close.", sources=[Qresid])]
    how = [
        dict(text="Choose a domain from the list on the left (type in the search box to filter by name, protein or PDB code). Its badge says whether the predictions are out-of-fold (\"held-out in fold k\") or from the final model (\"sealed, final model\"). Sealed values must not be compared with development values.", sources=[Qkind, Q(EJ, "Sealed values must not be compared with development values.")]),
        dict(text="Each column of the strip is one position of the domain. The legend under the strip explains the symbols.", sources=[Q(BR, "one cell per position, coloured by measured mean effect, predicted mean effect, or model error (toggle)")]),
        dict(text="Choose what the cells are coloured by: measured mean, predicted mean, or error. The scale is under the strip; the explanation of each option is in the info mark next to it.", sources=[Q(BR, "one cell per position, coloured by measured mean effect, predicted mean effect, or model error (toggle)")]),
        dict(text="Click a position, then a mutant letter, to see that variant's measured value, both models' predictions and the ensemble_spread. Each value is placed within the range of the whole domain.", sources=[Q(BR, "I pick a protein domain, click a position, and see: the measured effect")]),
        dict(text="Read the limitations (panel at the bottom of the page) before using any number.", sources=[Q(SCH, "## Limitations text (shown with every domain)")])]
    key = dict(title="Key",
               items=[dict(id="wt", sample="K", text="Top letter: the wild-type amino acid at this position.", sources=[Q(SCH, "wild-type amino acid, one letter")]),
                      dict(id="pdb", sample="463", text="Number underneath: the PDB residue number of that position in the structure file.", sources=[Q(SCH, "chain, residue number and insertion code in the PDB file")]),
                      dict(id="mut", sample="A", text="Letter below: the mutant amino acid you chose (empty until you choose one).", sources=[Q(SCH, "wild-type and mutant amino acids")]),
                      dict(id="hatch", sample="", text="Hatched cell, no shown variant: withheld for the sealed set, or not assayed;", sources=[Qempty]),
                      dict(id="flag", sample="▲ 2/17", text="Triangle with k/n: flagged site; k of the n shown variants at this position are near the assay limit.", sources=[Q(SCH, "shown in the viewer as `n_out_of_range` out of `n_variants`")])],
               range_template="Residues in PDB numbering: first {first}, last {last}; {count} positions in total.",
               gap_note="The numbering has gaps or insertion codes, so the count differs from last minus first plus 1.", count_mismatch="DATA ERROR: the number of positions {count} differs from the domain length {length}.")
    ui = dict(title="DomainExpanse", subtitle="Leakage-controlled prediction of mutational stability on unseen protein domains", status="Independent project, not peer reviewed. Code and data: https://github.com/VateyP",
              h_picker="Domain", h_info="This domain", h_strip="Sequence strip", h_detail="Selected position and variant", h_glossary="Glossary: what each term means, with its source", h_limits="Limitations", h_how="How to read this", h_about="About this viewer and how to read it", v3d_heading="3D structure", v3d_reset="Reset view", v3d_only="Experimental structure only: no claim of a measured structural change for a mutant.", v3d_grey="Grey: no shown variant, or a PDB residue that is not an assayed position.",
              v3d_desc="Structure: PDB {pdb}, chain {chain}, {method}{res}.", v3d_sel="Sticks: selected residue {res}. Thin sticks: {n} neighbour(s) within 5 Å, taken from the data file.", v3d_unmapped_nb="{n} more PDB residue(s) within 5 Å are outside the assayed sequence and are not drawn.", v3d_none="Click a residue in the structure, or a cell in the strip.",
              v3d_unmapped="This PDB residue ({res}) is not an assayed position.", v3d_failed="The 3D structure could not be loaded ({reason}).", v3d_nolib="The 3D library (lib/3Dmol-min.js) did not load; the strip and the values still work.", v3d_credit="3D drawing: 3Dmol.js (BSD-3-Clause), lib/3Dmol.LICENSE.txt.", list_note="The number after the name is the domain length in residues.", picker_search="Search domains", picker_placeholder="name, protein or PDB code", group_dev="Development: held-out in a fold", group_sealed="Sealed: final model", picker_count="{n} of {total} domains", fold_word="fold", sealed_word="sealed", no_match="No domain matches.", rsa_modified="modified residue, no burial value",
              colour_by="Colour by", model="Model", choose_mutant="Choose a mutant", variants_shown="variants shown", residues="residues", shown="Shown", withheld_not_in_file="withheld (not in this file)", assay_total="assay total", badge="Badge",
              predictions_are="Predictions", pdb_numbering="PDB numbering", checked="checked against the PDB file", mismatches="mismatch(es)", not_checked="NOT CHECKED", hatched_count="hatched in this domain: {n}",
              out_of_fold_text="out-of-fold (this domain's bundle {bundle} was held out in fold {fold}; the models never saw it)", final_model_text="final-model predictions (sealed; not out-of-fold)",
              click_position="Click a position in the strip (or focus it and press Enter).", greyed="Greyed letters have no shown variant. The chosen mutant appears below the position in the strip.",
              position="Position", pdb="PDB", wild_type="wild type", variant="Variant", measured_mean="Measured mean", predicted_mean="Predicted mean", error="Error", residual="residual", measured="Measured", prediction="prediction",
              rsa="Relative solvent accessibility (RSA)", neighbours="Residues within 5 Å", flagged_site="Flagged site", variants_at_position="Variants shown at this position", flagged_variant="Flagged variant", yes="yes", no="no", inside="no (not near the assay limit)", flagged_word="flagged", residual_line="Residual = measured minus predicted. Positive means the model under-predicted stability.", residual_label="Residual", details_label="Details",
              spread_not_saved="not saved for sealed run", withheld="no shown variant", out_of_fold_pred="out-of-fold prediction", final_model_pred="final-model prediction (sealed)", ensemble_spread="ensemble_spread", units="kcal/mol",
              higher_more_stable="higher = more stable", source="Source", limits_waiting="Waiting for the data: the limitations text is read from the data file.",
              banner_text="These limitations apply to every number on this page; read them before using any value.", banner_link="Limitations (panel at the bottom)", no_variant_assay="no variant in the assay at this position",
              no_variant_dev="no shown variant: withheld for the sealed set, or not assayed; the viewer cannot tell which",
              attribution_tail="", model_label="Model details", info_mark="i", h_table="Substitutions at the selected position", th_mutant="Mutant", th_flag="Flag", table_no_variant="withheld or not assayed", v3d_notes="Structure notes", v3d_quality_flag="This structure has a quality note: open Structure notes below and read it before using atom positions, burial or neighbours.", info_label="What this option shows", h_legend="Legend",
              h_val="Validation: how the models were scored", val_badge_dev="nested, out-of-fold", val_dev_title="Development set (nested, out-of-fold)", val_sealed_title="Sealed set (scored once, final model)",
              val_unc_label="Bars show", val_unc_fold="fold spread", val_unc_domain="spread across domains", val_unc_seed="seed spread",
              val_scoring="Each point is the mean per-domain Spearman rho (rank correlation) between predicted and measured values, scored out-of-fold, so no prediction comes from a model that saw that variant, position or bundle. A: variants held out at random. B: all variants at a position held out together. C (primary): whole bundles of domains held out; domains that share a Pfam clan (or family, when there is no clan) or a CATH topology form one bundle. Bars show one kind of spread at a time, chosen above: fold spread, spread across domains or seed spread. The point is the mean over all variants of each domain, so it can lie outside the fold-spread bars.",
              val_note_domain="Spread across domains: the point plus and minus one standard deviation of the per-domain rho across the domains (saved as rho_sd). It describes how much domains differ; it is not a bound on the mean.",
              val_note_seed="Seed spread: the point plus and minus the standard deviation over the 3 model seeds of the mean per-domain rho (saved seed spread). It exists for M1 and M2 only. The point is the 3-seed ensemble, a slightly different quantity from the seed means.",
              val_na_dev_seed="Seed spread was not saved for B0, B1 and B2 (no seeds).", 
              val_regime_A="A: variants held out at random", val_regime_B="B: whole positions held out", val_regime_C="C: whole domain bundles held out", val_x_dev="mean per-domain Spearman rho, all variants (out-of-fold)", val_x_sealed="mean per-domain Spearman rho, all variants (final model)",
              val_table_summary="Table of the numbers in this figure", val_th_method="Method", val_th_regime="Regime", val_th_rho="mean rho", val_th_rhosd="sd across domains", val_th_fold="fold range (min to max)", val_th_seed="seed sd (3 seeds)", val_th_recall="top-10% recall (mean)", val_th_domains="domains", val_th_variants="variants", val_na="n/a", val_to="to",
              val_gap_text="Gap = rho in A minus rho in C, over the same development domains. A positive gap means the score was higher when the same domains could appear in training. Bars show a paired bootstrap over domains ({n} resamples).", val_baselines="B0: mean measured value of the same wild-type to mutant pair in the training folds. B1: BLOSUM62 score. B2: (1 - RSA) x (KD[mutant] - KD[wild type]), where RSA is relative solvent accessibility and KD the Kyte-Doolittle hydropathy. B1 and B2 have no fitted parameters, so their gap is 0 by construction. No baseline was scored on the sealed set.", val_caveat="The baseline scores on the old 64-domain splits were seen before the sealed set was designed. No trained-model score existed then.", val_id_note="Identity of a held-out domain to its most similar training domain (matches divided by the shorter sequence, global BLOSUM62 alignment). The nearest identity is a maximum over many pairs, so it is compared with the highest of n shuffled-sequence pairs, shown as a grey box (2.5th to 97.5th percentile) with the median as a tick.", val_id_more="The mean for real pairs is over the 2,016 real domain pairs and the mean for shuffled pairs over 100,800 saved shuffled-sequence pairs. The training set of a development domain is the development domains in the other folds of regime C primary; for a sealed domain it is all 56 development domains. For each number n of training domains, {draws} sets of n pairs were drawn from the saved shuffled pairs (seed {seed}) and the highest identity of each set was taken; the thin line runs from the lowest to the highest of these. The saved shuffled pairs have no pair identifiers, so they are treated as exchangeable: the reference does not know the lengths of the real domains, and the pairs of one real domain are not independent. Matches divided by the alignment length (id_aln) is shown beside id_short below the figure. Pairs with several equally good alignments have an identity uncertain by a few percentage points. No test and no threshold is applied.", val_gap_title="Leakage gap: rho in A minus rho in C (development set)", val_gap_zero="0 by construction", val_gap_zero_note="B1 and B2 have no fitted parameters, so their score is the same in every regime and their gap is 0 by construction.",
              val_th_gap="gap (A minus C)", val_th_lo="lo", val_th_hi="hi", val_x_gap="gap in mean per-domain rho (A minus C)",
              
              val_sealed_text="Scored once, with the final model. No fold or seed spread exists; only the spread across domains was saved. A: {a} variants and B: {b} variants of the development domains. C: {c} variants from {d} whole domains. No gap is computed, because A and C use different domains. Do not compare sealed values with development values.",
              val_limits_heading="Limits that apply to this panel", val_limit_prefix_canary="Canary status", 
              val_scatter_h="Measured against predicted, selected domain", val_scatter_caption="{domain}, {model}: {n} shown variants. Saved per-domain Spearman rho {rho} and top-10% recall {recall} (all variants). Dashed line: predicted equals measured. Open circles: flagged variants.",
              val_x_scatter="measured (kcal/mol)", val_y_scatter="{pl}, {model} (kcal/mol)", val_scatter_sealed="Sealed domain: predictions are from the final model, not out-of-fold; the variants withheld for the sealed set are never shown.",
              val_id_h="Nearest-training-domain identity", val_id_x="identity to the nearest training domain, id_short (matches / shorter sequence)", val_id_dev="development domains (56)", val_id_sealed="sealed domains (8)",
              val_id_lim="Real pairs average {rmean} and shuffled pairs {nmean}, so identity does not show that two domains are related, and a low value does not show that one is unrelated. Bundles were defined by Pfam and CATH labels, not identity.",
              
              val_id_nullbar="shuffled highest of n = {n}", val_id_sel_null="Of the {draws} shuffled highest identities over {n} pairs, {count} ({pct}%) are at or above this nearest id_short (median of the shuffled highest identities {med}); for id_aln {idaln}: {countaln} ({pctaln}%), median {medaln}.",
              val_idn_n="n pairs", val_idn_def="definition", val_idn_ndom="domains with this n", val_idn_mean="mean", val_idn_min="lowest", val_idn_q025="2.5th", val_idn_median="median", val_idn_q975="97.5th", val_idn_q99="99th", val_idn_max="highest",
              val_idn_caption="Shuffled highest identity over n pairs (10,000 draws for each n; results/nearest_identity_null_summary.csv):",
              val_id_sel="{domain} ({role}): nearest training domain {nearest}, id_short {id}; id_aln of that pair {idaln}; co-optimal alignments give id_short {tmin} to {tmax} for that pair; median id_short to the {ntrain} training domains {med}; highest id_aln {aln} ({nearest_aln}).", val_id_ties="{n} training domains tie for the highest id_short; the first in alphabetical order is named.",
              val_id_group="group", val_id_def="definition", val_id_n="n", val_id_min="min", val_id_q25="25th", val_id_median="median", val_id_q75="75th", val_id_p999="99.9th", val_id_max="max", val_id_mean="mean",
              val_counts_h="Domains and variants per fold (regime C primary)", val_counts_fold="fold", val_counts_dev="development total", val_counts_sealed="sealed C (whole domains)", val_umap="UMAP map of domains: not built. No saved embedding exists and none was computed; the counts above are shown instead.",
              val_unavailable="The validation file (data/validation.json) could not be read, so no validation is shown.",
              rank_header="Ranked by predicted folding stability only",
              rank_domain_h="Top predicted substitutions in {domain}, {model} (highest predicted value first)", rank_showing="Showing the first {shown} of {n} ranked variants ({subset}).",
              rank_subset_all="flagged variants included", rank_subset_unflagged="flagged variants excluded", rank_filter="Flagged variants", rank_flag_exclude="exclude", rank_flag_include="include",
              rank_rows_label="Rows shown", rank_rows_k="all k", th_rank="Rank", th_domain="Domain", th_spread="ensemble_spread", rank_none="no variant to rank",
              rank_recall_value="{recall} (k = {k} of n = {n} variants; {subset}). Saved result, read from the results files and not recomputed in the viewer.",
              rank_global_h="Global rankings", rank_badge_dev="out-of-fold", rank_badge_sealed="sealed, final model",
              rank_global_note="The {rows} variants with the highest predicted value over the {domains} domains of this set ({variants} shown variants; {subset}).",
              rank_global_recall="Saved mean top-10% recall over the {domains} domains of this set, {model}, {subset}: {mean} (sd {sd} across domains). Each domain has its own k = ceil(0.10 × its variants); this is not the recall of the list shown, and no recall of a pooled list was computed.",
              rank_unavailable="The ranking file (data/ranking.json) could not be read, so no ranking is shown.", rank_open="Show this variant in the position panel",
              position_means_missing="Statement about flagged variants in the position means is MISSING from the data file.")
    legend = dict(value="Scale: {lo} (red) is the lowest plotted position mean and {hi} (blue) the highest; units kcal/mol; higher = more stable.",
                  error="Scale: {lo} (blue) to {hi} (purple), symmetric around 0 (white); units kcal/mol. Blue: measured below predicted, model too high. Purple: measured above predicted, model too low.",
                  domain="All shown variants of this domain: measured {mmin} to {mmax}; M1 predictions {a1} to {b1}; M2 predictions {a2} to {b2} (kcal/mol).")
    context = dict(template="domain range {min} to {max}; {pct}% of the way from lowest to highest", single="domain range is a single value", rsa="scale 0 (buried) to 1 (exposed); {pct}% of the way",
                   residual="domain range of the residual {min} to {max}; {pct}% of the way from lowest to highest")
    AA_NAMES = dict(A="Alanine", C="Cysteine", D="Aspartic acid", E="Glutamic acid", F="Phenylalanine", G="Glycine", H="Histidine", I="Isoleucine", K="Lysine", L="Leucine", M="Methionine", N="Asparagine", P="Proline", Q="Glutamine", R="Arginine", S="Serine", T="Threonine", V="Valine", W="Tryptophan", Y="Tyrosine")   # the 20 standard amino acids; checked by src/check_amino_acid_names.py
    G = dict(schema_version=SCHEMA_V, built_by="src/export_glossary.py", export_date=datetime.datetime.now(datetime.timezone.utc).date().isoformat(), numbers=num, ui=ui,
             intro=dict(sentences=["This viewer shows how well a machine-learning model predicts the change in folding stability caused by one amino-acid substitution in a small protein domain.",
                                   "For each domain it puts the measured effect of every substitution next to the model's prediction, position by position.",
                                   "The models are tested on whole groups of related domains that they never saw in training, and the limitations below apply to every number."],
                        sources=[Q(BR, "predicts how single amino acid substitutions change protein folding stability"), Q(BR, "one cell per position, coloured by measured mean effect, predicted mean effect, or model error (toggle)"), Q(BR, "how well the model works on proteins it has never seen")],
                        status_sources=[Q(BR, 'Label it "independent project, not peer reviewed"')], subtitle_sources=[Q(BR, "Leakage-controlled prediction of mutational stability on unseen protein domains")]),
             how_to_read=how, key=key, colour_by=colour_by, legend=legend, context=context, amino_acids=AA_NAMES, terms=terms)
    return G

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0]); ap.add_argument("--self-test", action="store_true"); a = ap.parse_args(); lines = []
    def say(*x): s = " ".join(str(i) for i in x); print(s); lines.append(s)
    G = build(); errs = verify(G, FILES)
    if a.self_test:
        bad = json.loads(json.dumps(G)); bad["terms"][0]["sources"][0]["quote"] = "a sentence that is not in that file"; e2 = verify(bad, FILES)
        bad2 = json.loads(json.dumps(G)); bad2["terms"][1]["sources"][0]["file"] = "docs/not_a_file.md"; e3 = verify(bad2, FILES)
        ok = (not errs) and len(e2) == 1 and len(e3) == 1
        say(f"self-test: the real glossary has {len(errs)} source errors (expected 0); a false quote is caught: {len(e2) == 1}; a missing file is caught: {len(e3) == 1} -> {'PASS' if ok else 'FAIL'}"); raise SystemExit(0 if ok else 1)
    if errs:
        for e in errs: say("SOURCE ERROR:", e)
        raise SystemExit(f"{len(errs)} source error(s): glossary.json not written")
    for t in G["terms"]: assert t["definition"] and t["sources"], t["id"]
    OUT.write_text(json.dumps(G, ensure_ascii=False, indent=1)); n = count_sources(G)
    say(f"wrote {OUT.relative_to(ROOT)}: {len(G['terms'])} terms, {len(G['how_to_read'])} how-to-read items, {len(G['key']['items'])} key items, {len(G['colour_by'])} colour options, {len(G['ui'])} interface labels; {n} source quotes, every one found in its file")
    say("numbers read from the code: " + json.dumps(G["numbers"]))
    (RESULTS / "logs" / "export_glossary.txt").write_text("\n".join(lines) + "\n")

if __name__ == "__main__":
    main()

"""Write docs/analysis_plan.md from saved outputs: every result number is computed here from a CSV (cluster_summary, fold_preview, pairwise_identity, null_identity, label_*, domain_labels,
domain_groups, splits, inventory, mapping_summary, variant_flags, position_maps, database_releases, sh3_identity); settings come from src/config.py. No model result is written.
Also reads the sealed-set design tables (sealed_summary, sealed_bundles, sealed_per_domain, dev_fold_table, dev_components, baselines_old_vs_new, superseded/MANIFEST.csv). The archived first-draft splits (superseded/day3_splits/) feed section 6c.
Inputs: the CSVs above and src/config.py. Output: docs/analysis_plan.md (status FROZEN; the sha256 values of dev_splits.csv, dev_set.csv and sealed_heldout.csv are config constants verified against the files; the sealed file is only hashed, never parsed)."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, __import__("pathlib").Path(__file__).parent.as_posix())
from config import *
C = pd.read_csv(RESULTS / "cluster_summary.csv"); F = pd.read_csv(RESULTS / "fold_preview.csv"); P = pd.read_csv(PROCESSED / "pairwise_identity.csv"); Nn = pd.read_csv(RESULTS / "null_identity.csv.gz")
def q(s, k): return f"{s.quantile(k):.3f}"
NULL_Q = 0.999; QS = (.5, .95, .99, NULL_Q)
def qrow(s): return " | ".join(q(s, x) for x in QS)
ident = "\n".join(f"| {lab} | {s.mean():.3f} | {s.std():.3f} | {qrow(s)} | {s.max():.3f} |" for lab, s in
    [("real, identity over shorter", P.id_short), ("null, identity over shorter", Nn.id_short), ("real, identity over alignment length", P.id_aln), ("null, identity over alignment length", Nn.id_aln)])
thr = "\n".join(f"| {t:.2f} | {int((P.id_short >= t).sum())} | {(Nn.id_short >= t).mean():.4f} | {(Nn.id_short >= t).mean()*len(P):.1f} |" for t in (ID_THRESHOLD_STRICTER, ID_THRESHOLD_PRIMARY, ID_THRESHOLD_LOOSER))
clu = "\n".join(f"| {r.tag} | {r.identity} >= {r.threshold:.2f} | {r.clusters} | {r.singletons} | {r.largest} | {r.largest_var_frac:.0%} | {r.avg_link_clusters} (largest {r.avg_link_largest}) | {r.within_frac_below_t:.0%} |" for r in C.itertuples())
def foldrow(reg):
    d = F[F.regime == reg]
    if (d.fold == -1).any(): return f"| {reg} | impossible (fewer groups than the {N_FOLDS} folds) | | |"
    v = d.variants.tolist(); return f"| {reg} | {', '.join(f'{x:,}' for x in v)} | {max(v)/(sum(v)/len(v)):.2f} | {', '.join(map(str, d.domains.tolist()))} |"
folds = "\n".join(foldrow(r) for r in F.regime.drop_duplicates())
LG = pd.read_csv(RESULTS / "label_group_summary.csv"); SG = pd.read_csv(RESULTS / "label_shared_groups.csv"); LF = pd.read_csv(RESULTS / "label_fold_preview.csv"); DL = pd.read_csv(PROCESSED / "domain_labels.csv").fillna("")
lab_tab = "\n".join(f"| {r.scheme} | {r.labelled} / {r.unlabelled} | {r.shared_labels} | {r.domains_in_shared} | {eval(r.largest_exact_label)[0]} ({eval(r.largest_exact_label)[1]}) | {r.n_components} | {r.largest_component} ({r.largest_comp_var_frac:.0%}) | {'yes' if r.single_label_covers_largest else 'no'} | {r.pairs_sharing} | {r.pairs_missed_by_identity} |" for r in LG.itertuples())
tn = {k: v.rstrip(".") for k, v in zip(DL.cath_topology_T, DL.cath_topology_names)}
grp_tab = "\n".join(f"| {r.scheme} | {r.label}{(' ' + tn[r.label]) if r.scheme.startswith('CATH topology') and r.label in tn else ''} | {r.n_domains} | {r.domains.replace(' ', ', ')} |" for r in SG.itertuples())
lf_tab = "\n".join(f"| {r.grouping} | {r.groups} | {r.variants_per_fold} | {r.max_over_mean} |" for r in LF.itertuples())
SP = pd.read_csv(SPLITS_FILE); DG = pd.read_csv(DOMAIN_GROUPS_FILE).fillna(""); import hashlib
SPH = SPLITS_V1_SHA256; assert hashlib.sha256(SPLITS_FILE.read_bytes()).hexdigest() == SPH, "archived splits.csv differs from its recorded sha256 in config.py"; DGH = hashlib.sha256(DOMAIN_GROUPS_FILE.read_bytes()).hexdigest()
def _ft(col, dcol=None):
    v = SP[col].value_counts().sort_index(); nd = SP.groupby(col).domain.nunique().sort_index(); m = v.mean()
    return " | ".join(f"{nd[f]} dom, {v[f]:,} var, {v[f]/m:.3f}x" for f in v.index) + f" | {v.max()/m:.3f}"
frozen_tab = "\n".join(f"| {tag} | {_ft(c)} |" for tag, c in [("A random variants", "fold_A"), ("B held-out (domain, position)", "fold_B"), ("**C primary (Pfam clan/family OR CATH topology)**", "fold_C_primary"), ("C-whole (each domain a group)", "fold_C_whole"), ("C-30 (average linkage, 30% identity over shorter)", "fold_C_30")])
_wv = DG.set_index("domain").variants; _tot = _wv.sum()
comp_rows = []
for k, g in DG.groupby("component"):
    if len(g) > 1: comp_rows.append(f"| C{k:02d} | {len(g)} | {g.variants.sum():,} | {g.variants.sum()/_tot:.1%} | {g.fold_C_primary.iloc[0]} | {', '.join(g.domain)} |")
comp_tab = "\n".join(comp_rows); n_single = int((DG.comp_size == 1).sum()); n_comp = DG.component.nunique(); big = DG[DG.component == 0]
single_list = ", ".join(DG[DG.comp_size == 1].domain)

# ---- every number below is computed from a CSV or taken from config.py ----
PCT = f"{NULL_Q*100:g}th"; q999 = Nn.id_aln.quantile(NULL_Q)
INV = pd.read_csv(PROCESSED / "inventory.csv"); MS = pd.read_csv(PROCESSED / "mapping_summary.csv"); FL = pd.read_csv(VARIANT_FLAGS_FILE); PMAP = pd.read_csv(PROCESSED / "position_maps.csv")
REL = pd.read_csv(RESULTS / "database_releases.csv"); SH = pd.read_csv(RESULTS / "sh3_identity.csv")
n_dom = len(INV); n_var = int(INV.n_single.sum()); assert n_var == len(FL) == len(SP); n_mis = int(MS.n_mismatch.sum()); n_unm = int(MS.n_unmapped.sum()); n_pass = int(MS.pass_qa.sum()); n_rsa_na = int(PMAP.rsa.isna().sum())
Cpri = C[C.tag.str.startswith("PRIMARY")].iloc[0]; Cstr = C[C.tag.str.startswith("stricter")].iloc[0]; Clo = C[C.tag.str.startswith("looser")].iloc[0]; n_links_lo = int((P.id_short >= ID_THRESHOLD_LOOSER).sum())
lg = lambda pre: LG[LG.scheme.str.startswith(pre)].iloc[0]; lg_fam, lg_clan, lg_ct, lg_scop = lg("Pfam family"), lg("Pfam clan"), lg("CATH topology"), lg("SCOP")
lf = lambda pre: LF[LF.grouping.str.startswith(pre)].iloc[0]; lf_union, lf_union_id = lf("Pfam clan OR CATH"), lf("union: identity")
sh_n = len(set(SH.a) | set(SH.b)); DLb = DL.assign(sifts_acc_match=DL.sifts_acc_match.astype(bool))
cath_none = DL[DL.cath_topology_T == ""].domain.tolist(); pf_none = DL[DL.pfam_in_construct == ""].domain.tolist(); sifts_diff = DLb[~DLb.sifts_acc_match]; multi = DG[DG.pfam_label.str.contains(";")]
n_clan = int(DG.pfam_label_type.str.contains("clan").sum() - DG.pfam_label_type.str.contains("no clan").sum()); n_famnc = int(DG.pfam_label_type.str.contains("no clan").sum()); n_both_missing = int((DG.no_pfam_label & DG.no_cath_label).sum())
c30_n = int(DG.group_C_30.nunique()); c30_big = int(DG.group_C_30.value_counts().max()); fm = SP.groupby("fold_C_primary").size(); prim_ratio = fm.max() / fm.mean()
fl_low = int(FL.near_limit_low.sum()); fl_high = int(FL.near_limit_high.sum()); fl_tot = int(FL.near_limit.sum()); gfl = FL.groupby("DMS_filename").near_limit.agg(["mean", "size", "sum"])
fold_hdr = " | ".join(f"fold {i}" for i in range(N_FOLDS)); fold_sep = "|".join(["---"] * (N_FOLDS + 2))
ident_head = "| | mean | sd | " + " | ".join("median" if q == .5 else f"{q*100:g}th" for q in QS) + " | max |"
rel = lambda r: REL[REL.resource == r].iloc[0]; r_uni, r_ip, r_pfam, r_cathg = rel("UniProtKB"), rel("InterPro"), rel("Pfam"), REL[REL.resource.str.startswith("CATH-Gene3D")].iloc[0]; r_cathsite = REL[REL.resource.str.startswith("CATH (cathdb")].iloc[0]; rel_date = r_uni.checked_on

# ---- sealed-set design tables (all numbers below come from these CSVs or from config.py) ----
_sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
SEALH_FILE = RESULTS / "sealed_sha256.txt"          # written by seal_heldout.py; this script never opens the sealed file
DEVH, DSETH = _sha(DEV_SPLITS_FILE), _sha(DEV_SET_FILE); SEALH = SEALH_FILE.read_text().strip() if SEALH_FILE.exists() else SEALED_SHA256_FROZEN
assert (DEVH, DSETH, SEALH) == (DEV_SPLITS_SHA256_FROZEN, DEV_SET_SHA256_FROZEN, SEALED_SHA256_FROZEN), "a frozen file differs from its recorded sha256 in config.py"
SSUM = pd.read_csv(RESULTS / "sealed_summary.csv").set_index("regime"); SBUN = pd.read_csv(RESULTS / "sealed_bundles.csv"); SPD = pd.read_csv(RESULTS / "sealed_per_domain.csv")
DFT = pd.read_csv(RESULTS / "dev_fold_table.csv"); DCO = pd.read_csv(RESULTS / "dev_components.csv"); MAN = pd.read_csv(ROOT / "superseded" / "MANIFEST.csv")
OVN_FILE = RESULTS / "baselines_old_vs_new.csv"; OVN = pd.read_csv(OVN_FILE) if OVN_FILE.exists() else None
if OVN is not None and "rho_mean_dev1" not in OVN.columns: OVN = None          # the three-way table exists only after the redraw and src/compare_baselines.py
redrawn = SEALH != SEALED_V1_SHA256                  # False until the stratified redraw has run
FD = ROOT / "superseded" / "first_draw"; fd = lambda name: (FD / name) if (FD / name).exists() else (RESULTS / name)
FSUM = pd.read_csv(fd("sealed_vs_dev_summary.csv")); FBUN = pd.read_csv(fd("sealed_bundles.csv")); BETA = pd.read_csv(RESULTS / "beta_bundles.csv")
def _desc_tab(S):
    a, b = S.iloc[0], S.iloc[1]
    cls = lambda r: ", ".join(f"{c} {int(r['cath_class_' + c])}" for c in ["Mainly Alpha", "Mainly Beta", "Alpha Beta", "Few Secondary Structures", "none"])
    rows = [("domains", f"{int(a.domains)}", f"{int(b.domains)}"), ("variants per domain, median (min to max)", f"{a.variants_median:,.0f} ({a.variants_min:,.0f} to {a.variants_max:,.0f})", f"{b.variants_median:,.0f} ({b.variants_min:,.0f} to {b.variants_max:,.0f})"),
            ("sequence length, median (min to max)", f"{a.seq_len_median:g} ({a.seq_len_min:g} to {a.seq_len_max:g})", f"{b.seq_len_median:g} ({b.seq_len_min:g} to {b.seq_len_max:g})"),
            ("Pfam label: clan / family / none", f"{int(a.pfam_clan)} / {int(a.pfam_family)} / {int(a.pfam_none)}", f"{int(b.pfam_clan)} / {int(b.pfam_family)} / {int(b.pfam_none)}"),
            ("CATH labelled / unlabelled", f"{int(a.cath_labelled)} / {int(a.cath_unlabelled)}", f"{int(b.cath_labelled)} / {int(b.cath_unlabelled)}"), ("CATH class", cls(a), cls(b))]
    return "| | wholly sealed C domains | development domains |\n|---|---|---|\n" + "\n".join(f"| {k} | {x} | {y} |" for k, x, y in rows)
first_desc_tab = _desc_tab(FSUM)
first_bundle_tab = "\n".join(f"| {r.domains} | {r.variants:,} | {r.members.replace(' ', ', ')} | {r.labels.replace(' ', ', ')} |" for r in FBUN.itertuples())
n_beta_all = int(BETA.mainly_beta_domains.sum()); n_beta_excl = int(BETA[~BETA.eligible_for_sealing].mainly_beta_domains.sum()); n_beta_elig = n_beta_all - n_beta_excl
beta_excl_domains = int(BETA[~BETA.eligible_for_sealing].domains.iloc[0]); beta_excl_share = float(BETA[~BETA.eligible_for_sealing].share_of_all.iloc[0])
n_dev = int(SSUM.loc["development", "variants"]); n_dev_dom = int(SSUM.loc["development", "domains"]); n_sealed = int(SSUM.loc["total sealed", "variants"]); n_sealed_C_dom = int(SSUM.loc["C", "domains"])
sealed_tab = "\n".join(f"| {r} | {int(SSUM.loc[r, 'domains'])} | {int(SSUM.loc[r, 'variants']):,} | {SSUM.loc[r, 'share_of_all']:.2%} |" for r in SSUM.index)
bundle_tab = "\n".join(f"| {r.bundle} | {r.domains} | {r.variants:,} | {r.members.replace(' ', ', ')} | {r.labels.replace(' ', ', ')} |" for r in SBUN.itertuples())
def _dev_row(tag, g): return f"| {tag} | " + " | ".join(f"{r.domains} dom, {r.variants:,} var, {r.ratio_to_mean:.3f}x" for r in g.itertuples()) + f" | {g.ratio_to_mean.max():.3f} |"
dev_fold_tab = "\n".join(_dev_row(tag, g) for tag, g in DFT.groupby("regime", sort=False))
dev_comp_tab = "\n".join(f"| C{r.component:02d} | {r.domains} | {r.variants:,} | {r.share_of_dev:.1%} | {r.fold} | {r.members.replace(' ', ', ')} |" for r in DCO[DCO.domains > 1].itertuples())
n_dev_comp = len(DCO); n_dev_single = int((DCO.domains == 1).sum()); dev_big = DCO.iloc[0]; dev_ratio_C = DFT[DFT.regime == "C_primary"].ratio_to_mean.max()
spd_dev = SPD[SPD.dev_variants > 0]; fold_hdr_dev = fold_hdr
man_tab = "\n".join(f"| {r.file} | {r.action} | {r.bytes:,} | `{r.sha256}` |" for r in MAN.itertuples())
ovn_tab = "| (not generated yet: the three-way table is written by src/compare_baselines.py after the redraw) | | | | | | | |" if OVN is None else "\n".join(f"| {r.regime} | {r.method} | {r.rho_mean_old:+.3f} | {r.rho_mean_dev1:+.3f} | {r.rho_mean_new:+.3f} | {r.recall_mean_old:.3f} | {r.recall_mean_dev1:.3f} | {r.recall_mean_new:.3f} |" for r in OVN[OVN.subset == "all"].itertuples())

# ---- section 6f (stratified redraw of sealed C): rule text is static and frozen before the redraw ran; results appear only after it ran ----
banner_redraw = (f" Sealed C was redrawn with a stratified rule (section 6f); the first draw (sha256 `{SEALED_V1_SHA256}`) is archived in `superseded/first_draw/`." if redrawn
                 else " A stratified redraw of sealed C has been decided and frozen (section 6f) and has not run yet; the hashes below are still the first draw's.")
kept_text = ("and the first draw was kept until the owner's stratified redraw of sealed C (section 6f; no score had been seen on the sealed set); the first draw is archived in `superseded/first_draw/`." if redrawn
             else "and the first draw was kept (no redraw to reach a target); a stratified redraw of sealed C is frozen in section 6f and has not run yet.")
c_para = (f"The C draw (section 6f) has {n_sealed_C_dom} domains and {SSUM.loc['C', 'share_of_all']:.2%} of the variants (limits: {SEAL_C_DOMAINS_MIN} to {SEAL_C_DOMAINS_MAX} domains, at most {SEAL_C_MAX_FRAC:.0%}), so the total sealed share is {n_sealed/(n_sealed+n_dev):.2%} against a stated target of about {SEAL_TOTAL_TARGET:.0%}." if redrawn
          else f"The first C draw met its pre-stated limits at its first attempt with {n_sealed_C_dom} domains and {SSUM.loc['C', 'share_of_all']:.2%} of the variants, so the total sealed share is {n_sealed/(n_sealed+n_dev):.2%} against a stated target of about {SEAL_TOTAL_TARGET:.0%}.")
f6_result = ""
if redrawn:
    DSP = pd.read_csv(DEV_SPLITS_FILE, usecols=["domain", "fold_C_primary", "fold_C_whole", "fold_C_30"]).drop_duplicates("domain").set_index("domain")
    big_members = dev_big.members.split(); big_folds = {k: sorted(set(DSP.loc[big_members, k])) for k in ["fold_C_primary", "fold_C_whole", "fold_C_30"]}
    SVD = pd.read_csv(RESULTS / "sealed_vs_dev_per_domain.csv"); sc = SVD[SVD.group == "sealed_C_domains"]; sbeta = sc[sc.cath_class == "Mainly Beta"].domain.tolist()
    SVS = pd.read_csv(RESULTS / "sealed_vs_dev_summary.csv"); new_desc_tab = _desc_tab(SVS)
    f6_result = f"""
**Result of the redraw (one run, seed {SEAL_SEED}, stream [{SEAL_SEED}, 1]).** Sealed C: {n_sealed_C_dom} domains, {int(SSUM.loc['C', 'variants']):,} variants ({SSUM.loc['C', 'share_of_all']:.2%} of all variants); the bundles are in the sealed C table of section 6e (the first row is the forced bundle; `results/sealed_bundles.csv` has the `rule` column). Total sealed {n_sealed:,} variants ({n_sealed/(n_sealed+n_dev):.2%}); development {n_dev:,} variants of {n_dev_dom} domains. Sealed against development, descriptive (`src/sealed_vs_dev_descriptive.py`, `results/sealed_vs_dev_summary.csv`):

{new_desc_tab}

**Sealed C contains {len(sbeta)} Mainly Beta domain ({", ".join(sbeta) or "none"}) and no more**, as the rule forces (it was the only one in an eligible bundle). Any score on sealed C therefore says almost nothing about beta-class domains in general. In the development set the Mainly Beta domains are the other {n_beta_all - len(sbeta)} of the {n_beta_all}; {n_beta_excl} of them are in the {beta_excl_domains}-domain bundle.
"""
f6 = f"""## 6f. Stratified redraw of sealed C (owner decision 2026-12-12, option (a); the rule below was frozen in this plan and in `src/config.py` BEFORE it was run)

**Decision.** The owner decided on 2026-12-12 to redraw the sealed regime C set so that it contains the bundle holding SAV1_MOUSE. **Reason.** The first draw sealed no CATH Mainly Beta domain although {n_beta_all} of the {n_dom} domains are Mainly Beta (`results/beta_bundles.csv`, `src/beta_feasibility.py`); {n_beta_excl} of the {n_beta_all} are in the {beta_excl_domains}-domain bundle, which is excluded from sealing ({beta_excl_share:.1%} of all variants, above the 15% cap), and only {n_beta_elig} Mainly Beta domain (SAV1_MOUSE) is in an eligible bundle. A rule asking for at least 2 sealed Mainly Beta domains was therefore not satisfiable and was not run. **No score of any kind had been seen on the sealed set** when the redraw was decided. The first baseline scores on the first development set were seen (they are archived).

**The first draw (record; archived in `superseded/first_draw/`, which also holds the first development set, development splits, their baseline results and logs, with SHA-256 values in `superseded/first_draw/MANIFEST.csv`).** sealed_heldout.csv sha256 `{SEALED_V1_SHA256}`; dev_set.csv sha256 `{DEV_SET_V1_SHA256}`; dev_splits.csv sha256 `{DEV_SPLITS_V1_SHA256}`. Sealed C bundles of the first draw:

| domains | variants | members | labels |
|---|---|---|---|
{first_bundle_tab}

Descriptive table of the first draw (sealed against development; the {int(FSUM.iloc[0].domains)} wholly sealed C domains versus the {int(FSUM.iloc[1].domains)} development domains):

{first_desc_tab}

**Rule for the redraw (frozen 2026-12-12, before running).**
1. Sealed C is whole bundles only (bundles of the frozen combined-label rule on all {n_dom} domains); the {beta_excl_domains}-domain bundle is excluded.
2. The bundle that contains `{SEAL_C_FORCED_DOMAIN}` is forced in.
3. Then ONE pass of a seeded random order (stream `default_rng([SEAL_SEED, 1])`, `SEAL_SEED` = {SEAL_SEED}) over the other eligible bundles: a bundle is added only if the sealed domain count stays at most {SEAL_C_DOMAINS_MAX} and the sealed variant share stays at most {SEAL_C_MAX_FRAC:.0%} of all variants; the pass stops as soon as the sealed domain count is at least {SEAL_C_DOMAINS_MIN}.
4. One run only: no retries, no seed change. If the pass ends with fewer than {SEAL_C_DOMAINS_MIN} domains the script stops with an error and writes nothing.
5. Sealed B (about {SEAL_B_TARGET:,} variants, whole (domain, position) groups) and sealed A (about {SEAL_A_TARGET:,} variants) follow as in section 6e, in the same order and with the same streams, on the new C.
6. The first draw is archived (hash-verified) by `src/seal_heldout.py` only after the redraw met its constraints. Development splits are rebuilt by `src/dev_splits.py` with the rules of section 6e.

**Reporting rules (added 2026-12-12).** (a) Every result table reports **fold-level results for every regime** (A, B, C primary, C-whole, C-30): each outer fold on its own as well as the mean and sd across folds or domains. (b) Every such table **names the fold that holds the {beta_excl_domains}-domain bundle** (a single C-primary fold contains all {beta_excl_domains} of its domains, so that fold is larger and mostly beta-class; its result must be read next to the others, not averaged away). (c) Every statement about sealed C states that **sealed C contains one Mainly Beta domain only** (SAV1_MOUSE).
{f6_result}
"""

m1_sec = f"""## 6g. M1: gradient boosting with a bootstrap-ensemble uncertainty (FROZEN 2026-12-12, before any M1 score was computed)

**Model.** scikit-learn `HistGradientBoostingRegressor`, `loss="squared_error"`, target `DMS_score`, `max_iter` = {M1_FIXED['max_iter']}, `early_stopping` = {M1_FIXED['early_stopping']} (so the fit is deterministic given the training rows); every other parameter at the scikit-learn default. With the default 100 iterations the smaller learning rate may underfit; this is a stated limit, not tuned. Missing feature values are handled natively by the model.

**Features ({len(M1_FEATURES)}; from sequence and structure only; `src/features.py`).** Wild-type and mutant residue properties: Kyte-Doolittle hydrophobicity, side-chain volume (Zamyatnin), charge (Asp, Glu = -1; Lys, Arg = +1; others 0), proline and glycine flags, and the mutant-minus-wild-type difference for hydrophobicity, volume and charge; BLOSUM62; relative solvent accessibility from the position maps (Shrake-Rupley); contact number = the number of other residues of the mapped chain whose C-beta (C-alpha for glycine) lies within {M1_CONTACT_RADIUS:g} A of the target residue's C-beta (first model); relative sequence position (position / construct length). **Not used:** any target-derived feature, any domain identifier, the B0 pair mean, any score. The feature table is built for every single substitution without reading a score or the sealed file.

**Grid ({int(np.prod([len(v) for v in M1_GRID.values()]))} combinations).** learning_rate {M1_GRID['learning_rate']}, max_leaf_nodes {M1_GRID['max_leaf_nodes']}, min_samples_leaf {M1_GRID['min_samples_leaf']}. Tuned inside each outer training set only, by mean squared error on {INNER_FOLDS} grouped inner folds (`INNER_SEED` = {INNER_SEED}) with the same grouping unit as the regime (A: random variants; B: (domain, position); C primary: whole bundles, balanced assignment), averaging the {INNER_FOLDS} inner-fold errors; ties go to the earlier combination in the order above. Never a rank metric, never an outer fold, never the sealed set. The tuning uses the first model seed only.

**Uncertainty.** {M1_N_MEMBERS} members per seed, each trained on a bootstrap resample (with replacement, same size) of the outer training variants with the chosen hyperparameters; stream `default_rng([seed, regime index, outer fold, member])`. Prediction = mean over members; uncertainty = standard deviation over members (population, ddof = 0). With several seeds the prediction and uncertainty are pooled over all members of all seeds. Seeds (`config.py`): {M1_SEEDS}. **Tune and run with 1 seed first (`{M1_SEEDS[0]}`); 3 seeds only for the final run**; the pipeline, grid and hyperparameter rule are not changed between the two runs.

**Training and evaluation set.** Development set only (`dev_splits.csv`), regimes A, B and C primary, {N_FOLDS} outer folds each; out-of-fold predictions only. The sealed set is not touched. Evaluation as in section 6d (per-domain Spearman rho and top-{TOPK_FRAC:.0%} recall; all variants and unflagged variants; fold-level results with the fold that holds the 13-domain bundle named; leakage gap A minus C with a paired bootstrap over domains, {N_BOOTSTRAP:,} resamples), beside B0, B1, B2, RANDOM and the same-position mean.

**Canary (frozen).** The pipeline is repeated with the target shuffled within each domain (seed `{M1_CANARY_SEED}`), 1 seed, and evaluated against the true scores. It passes only if the absolute mean per-domain rho is at most {M1_CANARY_MAX_ABS_RHO} in every regime; otherwise the work stops and is reported.

**Uncertainty check.** Spearman correlation between the ensemble standard deviation and the absolute error, pooled over out-of-fold variants and as a mean over domains. Interval calibration is a later stretch."""
_cm = RESULTS / "m1_canary_metrics.csv"
if _cm.exists():
    _c = pd.read_csv(_cm).query("subset == 'all'"); _worst = _c.rho_mean.abs().max()
    m1_sec += "\n**Canary outcome (recorded 2026-12-12).** Mean per-domain rho against the true scores with the target shuffled within each domain: " + ", ".join(f"{r.regime} {r.rho_mean:+.3f}" for r in _c.itertuples()) + f". The frozen rule (absolute value at most {M1_CANARY_MAX_ABS_RHO} in every regime) is **{'met' if _worst <= M1_CANARY_MAX_ABS_RHO else 'NOT met (FAIL)'}**; per the rule the work stopped there, the 3-seed final run was not started, and the M1 results of the 1-seed run are provisional until the cause is understood (`results/m1_canary_metrics.csv`, `results/logs/eval_m1_canary.txt`).\n"


m1_diag = f"""## 6h. POST-HOC DIAGNOSTICS of the failed canary (written 2026-12-12 BEFORE they were run)

**Status.** The canary of section 6g failed its frozen rule and stays on record as failed. M1, the grid, the features, the model seeds and the {M1_CANARY_MAX_ABS_RHO} limit are unchanged. These two diagnostics were added after seeing the canary result: they are **post-hoc**, exploratory, have no pass or fail rule, and do not replace or amend the canary. Both use the same pipeline as `src/train_m1.py` (tuning on the inner folds, {M1_N_MEMBERS} bootstrap members, first model seed `{M1_SEEDS[0]}`, same outer folds, regimes A, B and C primary, the same bootstrap streams) and are scored with `src/eval_m1.py` against the **true** scores.
1. **Domain-mean target** (`src/diag_domain_mean.py`). In each outer training set every training target is replaced by the mean target of its own domain, computed from the training rows of that domain only (the inner folds and the final fit then use this replaced target; the true test scores are never used for training). This keeps all between-domain structure of the target and removes all within-domain structure.
2. **Global permutation** (`src/diag_global_permutation.py`). The target is permuted once across all development variants (`default_rng({M1_DIAG_SEED})`), destroying both within-domain and between-domain structure, and the pipeline is run as in the canary.
3. **Report** (`src/diag_report.py`): mean and standard deviation across domains of per-domain Spearman rho (all variants) for each diagnostic, beside the failed canary and the real 1-seed M1 (`results/m1_diagnostics_summary.csv`).

**Reading rules (fixed before running; they describe what a result would support, they do not decide anything).** Explanation 1 = the within-domain shuffle keeps each domain's target distribution, so between-domain structure of the target can still be learned and point the same way inside a domain (the canary design is at fault). Explanation 2 = something in the features or pipeline lets true test information reach the predictions.
- Domain-mean target with mean rho near the failed canary's (about +0.07 to +0.12): supports explanation 1 (domain-level target information alone reproduces the canary result); it does not rule out explanation 2 in addition. Domain-mean target near 0: rules out explanation 1 as the whole cause.
- Global permutation near 0: with all target structure destroyed nothing true reaches the predictions, which rules out a gross train/test or scoring leak of true labels; clearly positive: supports explanation 2.
- "Near 0" is judged by looking at the numbers beside the {M1_CANARY_MAX_ABS_RHO} figure and the sd across domains; it is not a new threshold.

**Second round of POST-HOC diagnostics (written 2026-12-12 BEFORE it was run; the first round gave a global permutation of about +0.03 to +0.04 that was not explained).** Same pipeline as section 6g (1 model seed {M1_SEEDS[0]}, same outer folds, regimes A, B and C primary), scored against the true scores with `src/eval_m1.py`. The original canary stays on record as failed; M1, the grid, the features and the {M1_CANARY_MAX_ABS_RHO} limit are unchanged.
- **(a) Global permutation with 5 seeds** (`src/diag_global_permutation.py --seed S`): seeds {M1_DIAG_PERM_SEEDS}; the first is the run already done in the first round (identical pipeline), so 4 new runs. Each seed permutes the target once across all development variants.
- **(b) Centred canary with 3 seeds** (`src/diag_centred_canary.py --seed S`): in each outer training set, for each domain, subtract the mean target of that domain's training rows from its training targets, then shuffle the centred targets within the domain among its training rows only (test rows never enter training labels). Shuffle seeds {M1_CENTRED_SEEDS}. For this canary the limit is: the absolute value of the **mean across the 3 seeds** of the mean per-domain rho must be at most {M1_CANARY_MAX_ABS_RHO} in each regime. For (a) the same figure is used as a reference reading on the mean across the 5 seeds, not as a new rule.
- **Report** (`src/diag_report2.py`, `results/m1_diagnostics_round2.csv`): for each seed the mean per-domain rho, then the mean and the spread (sd across seeds) per regime, beside the failed canary and real M1, with a plain statement for each regime of whether the limit is met. Time estimate: about 13 minutes per seed-run, so about 52 minutes for (a) and about 39 minutes for (b).
"""

m1_diag_result = ""
_r2 = RESULTS / "m1_diagnostics_round2.csv"
_ds = RESULTS / "m1_diagnostics_summary.csv"
if _ds.exists():
    _d = pd.read_csv(_ds)
    m1_diag_result = "\n**Results of the post-hoc diagnostics (1 model seed, all variants; mean per-domain rho (sd across 56 domains)).**\n\n| run | A | B | C primary |\n|---|---|---|---|\n" + "\n".join(f"| {n} | " + " | ".join(f"{g[g.regime == r].rho_mean.iloc[0]:+.3f} ({g[g.regime == r].rho_sd.iloc[0]:.3f})" for r in M1_REGIMES) + " |" for n, g in _d.groupby("run", sort=False)) + "\n\nSource: `results/m1_diagnostics_summary.csv`; the readings are in the Log entry of the same date.\n"
if _r2.exists():
    _g = pd.read_csv(_r2); _s = _g[_g.kind == "across seeds"]
    m1_diag_result += "\n**Results of the second round (mean per-domain rho over seeds, all variants; spread = sd across seeds).**\n\n| run | seeds | A | B | C primary | limit 0.03 met (mean over seeds) |\n|---|---|---|---|---|---|\n" + "\n".join(f"| {n} | {int(g.seeds.iloc[0])} | " + " | ".join(f"{g[g.regime == r].rho_mean.iloc[0]:+.3f} (sd {g[g.regime == r].rho_sd_across_seeds.iloc[0]:.3f}, se {g[g.regime == r].rho_se_mean.iloc[0]:.3f})" for r in M1_REGIMES) + " | " + ", ".join(f"{r}: {'yes' if g[g.regime == r].limit_met.iloc[0] else 'no'}" for r in M1_REGIMES) + " |" for n, g in _s.groupby("run", sort=False)) + "\n\nSource: `results/m1_diagnostics_round2.csv` (se = sd across seeds / sqrt(number of seeds)).\n\n**Status of the limit and of the canary (added 2026-12-13, after the round-2 results).** (1) The rule that the mean across seeds must be within 0.03 was introduced AFTER the original canary failed. The original canary (single seed, target shuffled within domain, absolute rho at most 0.03 in every regime) was frozen in section 6g and is **still FAILED**; nothing in this section changes that record. (2) Both round-2 diagnostics meet 0.03 on the mean across seeds in all three regimes, but this check cannot detect a leak smaller than about the across-seed standard error of the mean (about 0.02 for the 3-seed centred canary, about 0.03 to 0.04 for the 5-seed permutation); a single seed cannot detect one smaller than about the across-seed sd (about 0.03 to 0.04 for the centred canary, 0.08 to 0.10 for the permutation). A result inside the limit is therefore not evidence that no smaller leak exists. (3) Feature provenance (`src/feature_provenance.py`, `results/feature_provenance.csv`): no feature reads `DMS_score` or a value derived from it, directly or through a join; `rsa`, `contacts10` and `rel_pos` are position-level values that, taken together, are unique to one domain for almost every variant, so they can let a tree model recognise a domain and position; this is not a score read. In regime C the test domains are absent from training; in regimes A and B the test domain is present in training through its other variants (A) or other positions (B).\n"
m2_sec = """## 6i. M2: M1 plus ESM-2 features (FROZEN 2026-12-13, before any M2 score was computed)

**Features (26).** The 17 features of M1 (section 6g, unchanged) plus nine features from the pretrained protein language model ESM-2 35M (Lin et al. 2023; public, not trained here; revision and licence are recorded in `results/esm2_model_record.csv` when it is downloaded). Inference only; the device is chosen explicitly and a silent CPU fallback is disabled.
- `esm_wt_marginal` (1): one forward pass of the unmasked wild-type construct sequence per domain (64 passes in all; the sequence is `target_seq` of the ProteinGym reference file, cross-checked against `position_maps.csv`). At the mutated position the feature is log p(mutant residue) minus log p(wild-type residue), from the log-softmax of the model's output over its full vocabulary.
- `esm_pc1` to `esm_pc8` (8): the wild-type per-residue embedding at the mutated position (final layer, after the model's final layer norm, 480 dimensions; start and end tokens dropped), reduced to 8 principal components by a centred singular value decomposition fitted on every residue of the 56 development domains (no score is used; the 8 domains that are wholly sealed are not in the fit; the sign of each component is fixed so that its largest absolute loading is positive). The fit is unsupervised and uses the unlabelled embeddings of the held-out domains of each outer fold too; this is stated as a limit. The reduction to 8 components is a design choice made for run time (26 instead of about 500 features) and is not tuned.
- The mutant-sequence embedding difference (optional in the brief) is not used.

**Head, grid, ensemble, seeds (unchanged from section 6g).** `HistGradientBoostingRegressor`, `loss="squared_error"`, `max_iter` 100, `early_stopping` False; the same 8-combination grid tuned by mean squared error on the same 4 grouped inner folds (`INNER_SEED`) with the first model seed only; 10 bootstrap members per seed; seeds 20261221, 20261222, 20261223; prediction = mean, uncertainty = population sd. Regimes A, B and C primary, 5 outer folds each, development set only; evaluation, flags and tables as for M1 (`src/eval_m2.py` runs the code of `src/eval_m1.py` with the label M2).

**Canary for M2.** The centred canary of section 6h(b): in each outer training set each domain's training targets are centred by the domain's training-row mean and then shuffled within the domain, with the shuffle seeds 20261240, 20261241 and 20261242 (1 model seed each, `src/diag_centred_canary_m2.py`). Limit: the absolute value of the mean over the 3 seeds of the mean per-domain rho is at most 0.03 in each regime (the limit of 0.03 is unchanged). This mean-across-seeds rule was introduced after the original M1 canary failed; the original M1 canary stays FAILED and is not repeated for M2. The check cannot detect a leak smaller than about the across-seed standard error of the mean. If M2 does not meet the limit its results are reported as failing the canary.

**Comparison.** `src/compare_models.py` writes `results/model_comparison.csv`: one row per model (RANDOM, B0, B1, B2, POS_MEAN, M1, M2), all variants, with the mean per-domain Spearman rho and its sd across the 56 domains for A, B and C primary, the leakage gap A minus C primary, and the range of the fold-level mean rho over the 5 outer folds. POS_MEAN is a diagnostic that uses the training mean at the test positions. No new metric is added and nothing is compared with numbers from other papers. Fold-level tables for the baselines come from `src/baselines_folds.py` (the same metric on the test rows of each outer fold).

**Pretraining-overlap limit (stated before any M2 score).** ESM-2 was pretrained on sequence-clustered UniProt (UniRef50). Natural domains like those of the 64 assays, and their homologs, are likely to be in or close to its pretraining data. The model never saw the stability scores, but it may carry evolutionary information about domains and families that regime C holds out of the supervised head. The grouping rule of regime C controls train-test overlap for the head trained here only, not for the pretrained model. An M2 gain in regime C can therefore not be read as generalisation to protein families the model has never seen. The overlap with these 64 domains has not been measured.

**Time estimate (before running).** Embedding: minutes (64 short sequences, CPU). M2 3-seed run: about 1.5 times the M1 3-seed run (about 21 minutes), so about 30 to 40 minutes; each centred-canary seed: about 20 minutes (about 1 hour for the three); no single run is expected to exceed 60 minutes.
"""
m2_result = ""
_cmp, _cc = RESULTS / "model_comparison.csv", RESULTS / "m2_centred_canary.csv"
if _cmp.exists() and _cc.exists():
    _c = pd.read_csv(_cmp); _k = pd.read_csv(_cc); _a = _k[_k.kind == "across seeds"].set_index("regime")
    _fmt = lambda r, reg: ("-" if pd.isna(r[f"rho_mean_{reg}"]) else f"{r[f'rho_mean_{reg}']:+.3f} ({r[f'rho_sd_across_domains_{reg}']:.3f}) [{r[f'fold_rho_min_{reg}']:+.3f}, {r[f'fold_rho_max_{reg}']:+.3f}]")
    m2_result = ("\n**Results of M2 and the comparison (written 2026-12-13 after the runs; all variants; mean per-domain rho (sd across 56 domains) [range of the fold-level mean over 5 outer folds]).**\n\n| model | A | B | C primary | gap A minus C primary |\n|---|---|---|---|---|\n"
                 + "\n".join(f"| {r['model']}{' (diagnostic)' if r['model'] == 'POS_MEAN' else ''}{' (ESM-2 pretraining-overlap limit)' if r['model'] == 'M2' else ''} | " + " | ".join(_fmt(r, reg) for reg in M1_REGIMES) + " | " + ("-" if pd.isna(r['leakage_gap_A_minus_C_primary']) else f"{r['leakage_gap_A_minus_C_primary']:+.3f}") + " |" for _, r in _c.iterrows())
                 + "\n\nSource: `results/model_comparison.csv`. **Pretraining-overlap limit:** ESM-2 was pretrained on sequence-clustered UniProt, which probably contains these domains or close homologs; regime C does not control that overlap, so an M2 gain in C primary is not evidence of generalisation to unseen families.\n"
                 + "\n**M2 centred canary status (recorded 2026-12-13): M2 FAILS the centred-canary limit in regimes " + ", ".join(reg for reg in M1_REGIMES if not _a.loc[reg].limit_met) + ".** Mean per-domain rho against the true scores with the centred, within-domain-shuffled target (all variants; limit: absolute value of the mean over the 3 seeds at most 0.03 in each regime):\n\n| shuffle seed | A | B | C primary |\n|---|---|---|---|\n"
                 + "\n".join(f"| {int(sd)} | " + " | ".join(f"{_k[(_k.kind == 'per seed') & (_k.seed == sd) & (_k.regime == reg)].rho_mean.iloc[0]:+.3f}" for reg in M1_REGIMES) + " |" for sd in sorted(_k[_k.kind == "per seed"].seed.unique()))
                 + "\n| **mean over 3 seeds** | " + " | ".join(f"**{_a.loc[reg].rho_mean:+.3f}**" for reg in M1_REGIMES) + " |\n| sd across seeds | " + " | ".join(f"{_a.loc[reg].rho_sd_across_seeds:.3f}" for reg in M1_REGIMES) + " |\n| standard error of the mean | " + " | ".join(f"{_a.loc[reg].rho_se_mean:.3f}" for reg in M1_REGIMES) + " |\n| limit 0.03 | " + " | ".join(("met" if _a.loc[reg].limit_met else "NOT MET") for reg in M1_REGIMES) + " |\n"
                 + "\nThe limit was not changed and the old limit applies; the deviations in A and B are negative (below zero); no cause has been established. The check cannot detect a leak smaller than about the across-seed standard error; the original M1 canary stays FAILED. Source: `results/m2_centred_canary.csv`. **Reading the fold ranges in the table above:** the rho outside the brackets is the per-domain rho on all out-of-fold rows of each domain, the bracketed range is of the per-domain rho on the rows of one outer fold; these are different estimators, so the first need not lie inside the second (M2 regime B: +0.692 against [+0.669, +0.688]); `src/check_fold_ranges.py` (`results/fold_range_check.csv`) confirms that every table value equals its source file.\n")
m2j_result = ""
_c5 = RESULTS / "m2_centred_canary_5seed.csv"
if _c5.exists():
    _t5 = pd.read_csv(_c5); _ps = _t5[_t5.kind == "per seed"]; _x5 = _t5[(_t5.kind == "across seeds") & (_t5.seeds_used == "5 seeds (post-hoc)")].set_index("regime"); _x3 = _t5[(_t5.kind == "across seeds") & (_t5.seeds_used == "3 official seeds")].set_index("regime")
    _ok5 = bool(_x5.loc["A", "within_0_03"] and _x5.loc["B", "within_0_03"])
    m2j_result = ("\n**Result of the post-hoc 5-seed read (run 2026-12-13 as declared above; source `results/m2_centred_canary_5seed.csv`).**\n\n| shuffle seed | A | B | C primary |\n|---|---|---|---|\n"
                  + "\n".join(f"| {int(sd)}{'' if g.official.iloc[0] else ' (extra, post-hoc)'} | " + " | ".join(f"{g[g.regime == reg].rho_mean.iloc[0]:+.3f}" for reg in M1_REGIMES) + " |" for sd, g in _ps.groupby("seed", sort=True))
                  + "\n| mean, 3 official seeds | " + " | ".join(f"{_x3.loc[reg].rho_mean:+.3f}" for reg in M1_REGIMES) + " |\n| **mean, 5 seeds** | " + " | ".join(f"**{_x5.loc[reg].rho_mean:+.3f}**" for reg in M1_REGIMES) + " |\n| sd across 5 seeds | " + " | ".join(f"{_x5.loc[reg].rho_sd_across_seeds:.3f}" for reg in M1_REGIMES) + " |\n| standard error, 5 seeds | " + " | ".join(f"{_x5.loc[reg].rho_se_mean:.3f}" for reg in M1_REGIMES) + " |\n"
                  + ("\n**Reading under the rule (i):** within 0.03 on 5 seeds (post-hoc) in A and B. The official 3-seed result is unchanged and still fails in A and B. This is consistent with seed variation in the 3-seed result; a leak smaller than about the standard error is not excluded.\n" if _ok5 else
                     "\n**Reading under the rule (ii):** beyond 0.03 on 5 seeds (post-hoc) in " + ", ".join(r for r in ("A", "B") if not _x5.loc[r, "within_0_03"]) + ". This adds support to the failing status of the official 3-seed result and says nothing about the cause.\n") + "\nNo new limit; no further seeds.\n")
m2j_sec = """## 6j. Pre-declared next checks and wording (dated 2026-12-13; written BEFORE any run it mentions; nothing in this section has been run)

**(a) Two more centred-canary seeds for M2: a post-hoc check, not a replacement.** The official M2 canary result is the 3-seed result of section 6i, which FAILS the limit in regimes A and B; it stays the official result whatever follows. Whether to run the extra seeds is the owner's decision. If they are run, exactly these two shuffle seeds are used, 20261243 and 20261244 (`M2_CENTRED_SEEDS_EXTRA` in `src/config.py`), with the pipeline of section 6i unchanged (`src/diag_centred_canary_m2.py`, one model seed each), giving 5 seeds in all; the report gives the 5 per-seed values and the mean, sd across seeds and standard error of the mean over the 5 seeds, per regime, with the 3-seed values beside them. There is no new limit and no pass or fail rule. **Reading rule (fixed now).** (i) If the absolute 5-seed mean is at most 0.03 in both A and B, the report says "within 0.03 on 5 seeds (post-hoc); the official 3-seed result is unchanged and still fails"; this would be consistent with seed variation in the 3-seed result, and it would not exclude a leak smaller than about the standard error. (ii) If the absolute 5-seed mean exceeds 0.03 in A or in B, the report says "beyond 0.03 on 5 seeds (post-hoc)"; this adds support to the failing status and says nothing about the cause. (iii) The seeds are fixed here, run once, no further seeds are added after seeing a result, and the result is reported whichever way it falls. Time estimate: about 12 minutes per seed (the M2 centred-canary seeds took 11 to 12 minutes), about 25 minutes for both.

**(b) Sealed scoring.** Both M1 and M2 are scored once each on the sealed set (one run of the sealed-scoring script with its run log, as in section 6e). The two results are reported together, each with its canary status: M1 (the original single-seed canary FAILED; the centred canary met the limit in all three regimes over 3 seeds) and M2 (the centred canary fails the limit in regimes A and B over 3 seeds and meets it in C primary), and M2 with the ESM-2 pretraining-overlap limit of section 6i. Both are reported whatever the sealed scores are; neither model is chosen, retuned or refitted after a sealed score. The procedure that fits each model on the whole development set and predicts the sealed variants (frozen settings; hyperparameters by the same tuning rule on the whole development set) is not yet written; it will be written into this plan, before any sealed score is computed, as a new section. Sealed scoring has not been started and no sealed score has been read.

**(c) Wording if M2 scores higher than M1.** It is reported as a score difference with the stated caveats and not as evidence of generalisation. The sentence is: "M2's mean per-domain Spearman rho was [difference] higher than M1's on [set and regime] (M1 [value], M2 [value]). This is a difference in score only. M2 failed its centred-canary limit in regimes A and B, ESM-2 was pretrained on sequence data that probably includes these domains or close homologs (regime C does not control that overlap), and the ESM-2 features identify each domain and position almost uniquely; the difference is therefore not evidence that M2 generalises to unseen protein families." The same caveats are attached to the same difference in every table and figure that shows it.
"""
m2k_sec = """## 6k. Sealed scoring: headline estimator, procedure and report layout (dated 2026-12-13; FROZEN before any sealed score; nothing in it has been run)

**(a) Headline estimator for per-domain rho.** The headline is the **all-domain** estimator: for each domain the Spearman rho between predictions and measured scores over all rows of that domain that were predicted out of fold (development) or are sealed (sealed set), then the mean and sd across domains. This is the definition frozen in section 6d, used in every table so far, and the only one that exists on the sealed set, where each variant is predicted once by a model fitted on the whole development set and there are no folds. The **plain mean of the five outer-fold values** (per-domain rho on the rows of one outer fold, about one fifth of each domain; in regime B a few whole positions) is reported beside it in the development fold-level tables and is not replaced; it is a different estimator and is not compared with sealed values. Both are shown for the development results because they differ in regime B: all-domain minus plain fold mean is +0.011 for M1 and +0.014 for M2, and the M2 regime B all-domain mean (+0.692) lies outside its fold range ([+0.669, +0.688]) (`results/fold_range_check.csv`); the reason for that difference has not been tested. Reasons for the headline: it was fixed before any score, it uses every row of a domain, and it has a sealed counterpart.

**(b) Sealed-scoring procedure (nothing below has been run).** Preconditions: this section frozen and snapshotted, the audit passing, `src/final_eval.py --self-test` and a development-only check of `src/predict_sealed.py` done, and the owner's go for sealed scoring.
1. `src/predict_sealed.py --model M1` and `--model M2`. Each fits the model of section 6g (M1) or 6i (M2) on the **full development set** (54,546 variants, 56 domains) with the frozen settings, once per regime A, B and C primary: the 8-combination grid is tuned by mean squared error on 4 grouped inner folds of the whole development set with the grouping unit of that regime and the first model seed (`INNER_SEED`), then 10 bootstrap members per model seed (seeds 20261221 to 20261223; stream `default_rng([seed, regime index, 5, member])`) are fitted and the prediction is the mean of the 30 members. It predicts every variant that is not in the development set (11,341 variants, checked against `results/sealed_summary.csv`; the sealed identifier file is not opened and no score of a non-development variant is read), and writes `results/sealed_predictions_m1.csv` and `_m2.csv` (columns domain, mutant, prediction_A, prediction_B, prediction_C_primary) and `results/sealed_fit_m1_tuning.csv`, `_m2_tuning.csv` (chosen hyperparameters). Nothing is tuned on a sealed score. Time estimate: about 5 minutes for M1, about 6 for M2.
2. `src/final_eval.py --predictions-m1 results/sealed_predictions_m1.csv --predictions-m2 results/sealed_predictions_m2.csv --confirm`, **one run for both models**. **Reads:** `data/processed/sealed_heldout.csv` (identifiers; its sha256 must equal `SEALED_SHA256_FROZEN`), `data/processed/single_substitutions.csv.gz` (scores), `data/processed/variant_flags.csv` (near-assay-limit flags), the two predictions files. **Writes:** `results/final_eval_sealed.csv` (model, regime, subset, domain, n, rho, recall), `results/final_eval_summary.csv` (per model, regime and subset: domains, variants, undefined rho, mean, sd and median of rho, mean and sd of recall; plus sealed C without SAV1_MOUSE, descriptive), and `results/final_eval_runs.log` (START line with the sealed hash and the hashes of both predictions files, DONE line with the output hashes). A sealed variant is scored with the prediction column of its own regime. The script refuses a second run once a DONE line exists.
3. No model is refitted, retuned, chosen or dropped after a sealed score; both are reported whatever the scores are. If the script stops with an error after START and before DONE, no output exists; the cause is reported and the owner decides.
Baselines (RANDOM, B0, B1, B2) are not scored on the sealed set in this run; the development tables remain their only results.

**(c) Report layout for the three sealed sets (fixed now).** Facts that are stated with every sealed table: 11,341 of the 65,887 variants (17.2%) are sealed; sealed A has 2,000 variants in 56 domains (about 36 per domain, 3.0% of all variants) and sealed B 2,035 variants in 56 domains (whole (domain, position) groups, 3.1%), both in domains that are also in the development set; sealed C has 7,306 variants in 8 domains (11.1%), none of them in the development set, in four whole bundles (the forced bundle PIN1_HUMAN, SAV1_MOUSE, TCRG1_MOUSE; ILF3_HUMAN; SPG2_STRSG with VRPI_BPT7; ISDH_STAAW with RBP1_HUMAN); sealed C is **one seeded draw** (`SEAL_SEED` 20261216, rule of section 6f), so the sampling uncertainty of its mean cannot be estimated and no interval is computed for it; it contains **one Mainly Beta domain (SAV1_MOUSE)** and no more, so it says almost nothing about beta-class domains.
- **Table S1 (headline).** Rows M1 and M2; columns sealed A, sealed B, sealed C; each cell: domains, variants, mean per-domain rho (sd across domains), mean top-10% recall, undefined rho count; all variants, with the unflagged result beside it. Under each model: its canary status (M1: original canary FAILED; centred canary within 0.03 in all regimes over 3 seeds. M2: centred canary beyond 0.03 in A and B over 3 seeds, within in C primary; the 5-seed read is post-hoc) and, for M2, the ESM-2 pretraining-overlap limit. Beside it, as reference only and labelled "development cross-validation, all-domain estimator, different domains", the development numbers of the same model.
- **Table S2 (sealed C per domain).** The 8 domains with bundle, variants, rho and recall for M1 and M2, SAV1_MOUSE marked as the Mainly Beta domain, and the sealed C mean with and without SAV1_MOUSE (the second is descriptive and fixed here in advance).
- **Table S3 (sealed A and B).** Per domain the variants and rho are in `results/final_eval_sealed.csv`; the report gives the minimum, median and maximum of the variants per domain and the median rho, and states that about 36 variants per domain make a per-domain rho noisy.
- No leakage gap is computed on the sealed set (A and C use different domains, so a paired comparison is undefined). The wording for M2 above M1 is that of section 6j(c). No comparison with other papers' numbers and no model choice from sealed scores.

**Clarification added 2026-12-13 after the self-test and the development-only check (no change of design; the text above is not edited).** (1) *Crash mechanism.* `src/final_eval.py` now scores everything in memory, writes both output files under temporary names, renames them into place, and only then appends the DONE line; the one-run guard looks for the DONE line only. A crash before the renames leaves no output file and no DONE line; a crash between the two renames leaves one output file and no DONE line, and a rerun then recomputes and overwrites both (the computation is deterministic). Item 3 of the procedure above ("no output exists") therefore holds for a crash before the renames, and the precise statement is this one. (2) *Tests, all on synthetic or development data.* `src/final_eval.py --self-test` passes 23 checks on synthetic data in a temporary folder (refusal without `--confirm`, refusal on a wrong sealed hash, refusal after a completed run, regime-matched prediction column, rho and recall of two toy cases computed by hand, broken inputs, crash cases); with `--format-file` and `--format-ids` it passes 28 of 28 on the files of `src/predict_sealed.py --dev-check` for M1 and for M2 (`results/logs/final_eval_selftest.txt`). The dev-check fits on the development rows whose `fold_A` is not 4 and predicts the held-back rows with pseudo regime labels; no sealed variant is involved. No layout mismatch was found. The real mode of `predict_sealed.py` (the count of 11,341 non-development variants) and the real `final_eval.py` run have not been run.
"""
doc = f"""# Analysis plan: {PROJECT_NAME}

*{SUBTITLE}.* Independent project, not peer reviewed.

> **STATUS: FROZEN on 2026-12-12, design revised the same day (sealed held-out set).** The owner decided on 2026-12-12 to seal about {n_sealed/(n_sealed+n_dev):.0%} of the variants as a held-out set scored once, and to run nested cross-validation on the rest (section 6e; overrides the brief's line 77).{banner_redraw} The first-draft splits and the first baseline results on them are archived in `superseded/` (SHA-256 values in `superseded/MANIFEST.csv`). Frozen files: `data/processed/dev_splits.csv` sha256 `{DEVH}`; `data/processed/dev_set.csv` sha256 `{DSETH}`; `data/processed/sealed_heldout.csv` sha256 `{SEALH}` (identifiers only, no scores; opened only by `src/seal_heldout.py`, the audit and `src/final_eval.py`). Archived first-draft `splits.csv` sha256 `{SPH}` and `domain_groups.csv` sha256 `{DGH}`. **Disclosure:** no score of any kind has been seen on the sealed set. The first baseline scores on the old 64-domain split were seen before this decision; **no trained-model score exists.** Sections 2 to 6d are kept as the record of earlier decisions; sections 6e, 6f, 6g, 6h, 6i, 6j, 6k and 7 to 9 are current.

## 1. Scope
Pooled prediction of single-substitution folding stability (higher `DMS_score` = more stable; sign confirmed during data inspection) for the {n_dom} Tsuboyama 2023 domains in ProteinGym: {n_var:,} single substitutions (multiple mutants excluded). {n_pass} of {n_dom} domains passed structure-mapping QA ({n_mis} mismatches, {n_unm} unmapped positions). After sealing, the development set holds {n_dev:,} variants of {n_dev_dom} domains and the sealed set {n_sealed:,} variants (section 6e).

## 2. Rules fixed before any identity, cluster or fold result was computed
These were written into `src/config.py` before running `src/identity.py`.
- Identity (primary): matches in the global alignment divided by the length of the **shorter** sequence. Secondary (reported only): matches divided by alignment length (gaps included).
- Alignment: Biopython `PairwiseAligner`, global mode, {ALIGN_MATRIX}, gap open {ALIGN_GAP_OPEN}, extend {ALIGN_GAP_EXTEND}, end gaps penalised like internal gaps; the first optimal alignment is used.
- Clustering rule: link two domains if identity >= threshold; clusters = connected components (single linkage). Primary threshold {ID_THRESHOLD_PRIMARY:.2f}; stricter (lower, links more) {ID_THRESHOLD_STRICTER:.2f}; looser (higher, links fewer) {ID_THRESHOLD_LOOSER:.2f}.
- Cross-validation: {N_FOLDS} folds; fold-assignment seed {SPLIT_SEED}; null seed {NULL_SEED}; `GroupKFold(shuffle=True)` called **once on the full variant array**, never per subset.

## 3. Identity and a shuffled-sequence null
All {len(P):,} domain pairs were aligned. The null shuffles each sequence of every real pair {N_NULL_PER_PAIR} times independently (composition and length kept) and aligns the shuffled pair the same way ({len(Nn):,} null pairs).

{ident_head}
|---|---|---|---|---|---|---|---|
{ident}

Chance identity reaches {Nn.id_short.max():.3f} (over shorter) and {Nn.id_aln.max():.3f} (over alignment length). **The real distribution is almost the same as the null**: only {int((P.id_short > Nn.id_short.max()).sum())} real pair exceeds the null maximum on the primary definition, and {int((P.id_aln > Nn.id_aln.max()).sum())} on the secondary one ({int((P.id_aln > q999).sum())} above its {PCT} percentile). Most of the {n_dom} domains therefore show no pairwise sequence similarity beyond chance.

| threshold (primary definition) | real pairs >= t | null fraction >= t | expected chance links among {len(P):,} pairs |
|---|---|---|---|
{thr}

At the primary threshold of {ID_THRESHOLD_PRIMARY:.2f}, about {(Nn.id_short >= ID_THRESHOLD_PRIMARY).mean()*len(P):.0f} of the {int((P.id_short >= ID_THRESHOLD_PRIMARY).sum())} observed links are expected by chance alone.

Alignment ties: {int((P.n_optimal > 1).sum())} pairs have more than one optimal alignment; for {int(((P.id_short_max_tie - P.id_short_min_tie) > TIE_TOL).sum())} pairs the identity differs by more than {TIE_TOL} between co-optimal alignments (largest spread {(P.id_short_max_tie - P.id_short_min_tie).max():.3f}). Identity near a threshold is therefore uncertain by a few percentage points. The two definitions correlate at r = {P.id_short.corr(P.id_aln):.3f}.

![Real identity against the shuffled null](../results/figures/identity_vs_null.png)

## 4. Clustering and chaining
"Chaining" is checked three ways: the size of the largest single-linkage cluster, the share of that cluster's internal pairs that fall below the threshold, and an average-linkage cut at the same threshold.

| rule | link when | clusters | singletons | largest (domains) | largest (% of variants) | average-linkage at same cut | internal pairs below threshold in largest cluster |
|---|---|---|---|---|---|---|---|
{clu}

- **The pre-stated rule fails.** At {ID_THRESHOLD_STRICTER:.2f} single linkage gives {int(Cstr.clusters)} cluster(s) (largest {int(Cstr.largest)} of {n_dom} domains). At the primary {ID_THRESHOLD_PRIMARY:.2f}, one single-linkage cluster holds {int(Cpri.largest)} of {n_dom} domains and {Cpri.largest_var_frac:.0%} of all variants, and {Cpri.within_frac_below_t:.0%} of its internal pairs are below {ID_THRESHOLD_PRIMARY:.2f}: chaining through chance links. A {N_FOLDS}-fold split by cluster cannot be balanced (section 5). At {ID_THRESHOLD_LOOSER:.2f} only {n_links_lo} pairs link ({int(Clo.clusters)} clusters, {int(Clo.singletons)} singletons), so the clustering is effectively one domain per group.
- Rows labelled `post hoc` were added **after** seeing the null and are not pre-stated.
- Average linkage at the primary threshold (the remedy the brief names) gives {int(Cpri.avg_link_clusters)} clusters, the largest with {int(Cpri.avg_link_largest)} domains.
- Single linkage on identity over alignment length >= {q999:.3f} (the null's {PCT} percentile) is a post hoc candidate ({int((P.id_aln > q999).sum())} pairs lie above the cut); its fold sizes are in section 5.
- Pairwise sequence identity does not capture shared families or folds. This was checked against public Pfam, CATH and SCOP labels in section 6b: it does miss real relationships (for example the {sh_n} SH3 domains: pairwise identity over alignment length {SH.id_aln.min():.2f} to {SH.id_aln.max():.2f}, and only {int(SH.above_null_999_id_aln.sum())} of their {len(SH)} pairs clear the null's {PCT} percentile; `results/sh3_identity.csv`).

## 5. Fold sizes of the earlier identity-only candidates (preview, superseded by section 6e)
Variants per fold, seed {SPLIT_SEED}. Regime A = random variants, B = (domain, position) groups, C = clusters.

| regime / rule | variants per fold | largest / mean | domains per fold |
|---|---|---|---|
{folds}

Regime A and B contain all {n_dom} domains in every fold (they test interpolation and new sites). Regime C is the only regime that holds domains out.

## 6. DECISION (owner, 2026-12-12): the regime C grouping rule
The pre-stated rule (single linkage at {ID_THRESHOLD_PRIMARY:.0%} identity) failed on these data (section 4). The three options offered on 2026-12-11 were average linkage at {ID_THRESHOLD_PRIMARY:.0%}, linking only above the null's {PCT} percentile, or one domain per group. The owner decided instead to **group by shared labels, not by identity**, for these reasons: shared Pfam and CATH labels sit mostly below the shuffled identity null (section 6b: for example {int(lg_clan.pairs_missed_by_identity)} of {int(lg_clan.pairs_sharing)} Pfam-clan pairs and {int(lg_ct.pairs_missed_by_identity)} of {int(lg_ct.pairs_sharing)} CATH-topology pairs have identity over alignment length below {q999:.3f}), so identity-only grouping cannot control fold leakage; the label groups do not chain (no single label lump, section 6b); and no model score has been seen. The identity-based options survive as sensitivity regimes only (C-30 = option 1, C-whole = option 3); option 2 is not used.

## 6b. Sensitivity: shared family and fold labels (NOT a primary grouping)
Question: do any of the {n_dom} domains share a family or fold that sequence identity missed? **Yes.** This section was written as a sensitivity analysis before the owner's decision of 2026-12-12; the same labels now define the primary regime C (section 6c). The numbers below are unchanged.

**Sources (retrieved 2026-12-12; release numbers: see section 6c).**
- UniProt entry name to accession: `https://rest.uniprot.org/uniprotkb/search?query=id:<ENTRY_NAME>` (the first hit was used; {int((DL.n_acc_hits > 1).sum())} names returned extra accessions, all confirmed against the PDB mapping below).
- Construct range in UniProt numbering: PDBe SIFTS, `https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/<pdb>`.
- Pfam families: InterPro, `https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/<accession>`; Pfam clan from `set_info` in `https://www.ebi.ac.uk/interpro/api/entry/pfam/<PFxxxxx>`.
- CATH: PDBe, `https://www.ebi.ac.uk/pdbe/api/mappings/cath/<pdb>`. SCOP: PDBe, `https://www.ebi.ac.uk/pdbe/api/mappings/scop/<pdb>`.
- Rule: a label counts only if it overlaps the construct by at least the minimum overlap `MIN_OVERLAP_RESIDUES` = {MIN_OVERLAP_RESIDUES} residues set in `src/config.py` and applied in `src/label_domains.py` (Pfam hit residues inside the construct; CATH residues mapped in the position maps) (Pfam: hit within the SIFTS range; CATH: segment overlaps the residues we mapped in the position maps, including wrap-around segments).
- "Fold" is taken as the CATH topology (C.A.T) and the SCOP fold; the Pfam clan and CATH homologous superfamily are reported as intermediate levels.

**Coverage and grouping.** Columns: labelled / unlabelled domains; labels shared by two or more domains; domains in a shared group; largest exact-label group; connected components (domains linked by any shared label); largest component (domains, share of variants); whether one single label covers the whole largest component (if not, the group is held together by chaining across labels); domain pairs sharing a label; of those pairs, the number whose identity over alignment length is below the null's {PCT} percentile ({q999:.3f}), i.e. not detectable by sequence identity.

| label | labelled / unlabelled | shared labels | domains in shared groups | largest label (domains) | components | largest component (variant share) | one label covers it | pairs sharing | pairs identity misses |
|---|---|---|---|---|---|---|---|---|---|
{lab_tab}

**No lump:** under every label the largest connected group is at most {int(LG.largest_component.max())} domains (at most {LG.largest_comp_var_frac.max():.0%} of variants), and one single label covers it. The {ID_THRESHOLD_PRIMARY:.0%} identity rule, by contrast, produced a {int(Cpri.largest)}-domain cluster holding {Cpri.largest_var_frac:.0%} of variants. Combining labels does not lump either (union of Pfam clan and CATH topology: {n_comp} components, largest {len(big)} domains, {big.variants.sum()/_tot:.0%} of variants; adding identity at >= {q999:.3f}: {int(lf_union_id.groups)} groups, folds within {lf_union_id.max_over_mean}x of the mean).

**Shared groups** (every group of two or more domains):

| label | group | domains | members |
|---|---|---|---|
{grp_tab}

**Regime C fold sizes if these groups were used as the grouping** (**pre-freeze preview** with `GroupKFold`, seed {SPLIT_SEED}, on all 64 domains; not the frozen figures. The frozen fold sizes are in the development fold table, section 6e, and `results/dev_fold_table.csv`):

| grouping | groups | variants per fold | largest / mean |
|---|---|---|---|
{lf_tab}

**Reading.** Identity does not see most of what these labels link: of the pairs sharing a Pfam family, {int(lg_fam.pairs_missed_by_identity)} of {int(lg_fam.pairs_sharing)} fall below the identity cut; of those sharing a Pfam clan, {int(lg_clan.pairs_missed_by_identity)} of {int(lg_clan.pairs_sharing)}; CATH topology, {int(lg_ct.pairs_missed_by_identity)} of {int(lg_ct.pairs_sharing)}; SCOP, {int(lg_scop.pairs_missed_by_identity)} of {int(lg_scop.pairs_sharing)}. The medians of those pairs' identity over the shorter sequence ({lg_clan.med_id_short_sharing:.2f} for Pfam clan, {lg_ct.med_id_short_sharing:.2f} for CATH topology) are about the same as for all pairs ({P.id_short.median():.3f}). So a shared fold would leak between folds under an identity-only regime C, and {lg_ct.largest_comp_var_frac:.0%} of all variants sit in the largest CATH-topology group. This does not show that leakage inflates a score; it shows that identity-only grouping cannot rule it out.

**Unverified or incomplete.**
- The release of the PDBe CATH and SCOP mappings is not exposed by the service (section 6c); SCOP appears to be an old classification (labels exist for only {int(lg_scop.labelled)} of {n_dom} domains; PDBe returned no SCOP entry for the other {int(lg_scop.unlabelled)}).
- {len(cath_none)} domains have no CATH entry ({', '.join(cath_none)}) and {len(pf_none)} have no Pfam family in the construct ({', '.join(pf_none)}). Missing labels are treated as "no group" (a singleton), which understates sharing.
- {', '.join(sifts_diff.domain)}: SIFTS maps its PDB entry ({', '.join(sifts_diff.pdb)}) to a different accession, so the whole-protein Pfam hit was used; unverified. For SPA_STAAU, SIFTS lists a chain other than the one used for the position map (sequence identical); this is not recorded in a CSV and is unverified.
- SCOP labels were matched by chain only, not checked for overlap with the construct.
- SPTN1_CHICK: the Pfam spectrin-repeat hit also overlaps the construct; it is not shared with any other domain, so groups are unaffected. CATH states that 1TUD is a circular permutant of the spectrin SH3 domain (this explains the numbering jump found when mapping positions).
- The databases disagree on fold boundaries: for example Sso7d (DN7A_SACS2) is CATH 2.40.50 (OB fold) and SCOP "SH3-like barrel", and the Pfam clan puts it with SH3. Any fold label is therefore database-dependent.

**Implication (applied 2026-12-12).** The union of Pfam clan OR CATH topology is feasible ({int(lf_union.groups)} groups, folds within {lf_union.max_over_mean}x of the mean under `GroupKFold`, a **pre-freeze preview on all 64 domains**) and does not lump. It became the primary rule (section 6c). With the greedy balanced assignment on the 64 domains the same groups gave folds within {prim_ratio:.3f}x of the mean (superseded design). **The frozen figure is the development fold table in section 6e: largest/mean {float(DFT[DFT.regime=='C_primary'].ratio_to_mean.max()):.3f} for C primary on the 56 development domains.**

## 6c. First-draft regime C and the other regimes on all {n_dom} domains (SUPERSEDED 2026-12-12 by section 6e; kept as the record)
**Primary regime C (the headline).**
1. Graph of the {n_dom} domains. Two domains are joined if they share a **Pfam clan** (the Pfam family where the family has no clan) OR share a **CATH topology (C.A.T)**. A domain with several Pfam hits inside its construct carries all of them (only {', '.join(multi.domain)}: {'; '.join(multi.pfam_label)}).
2. Sequence identity is not used to link domains in the primary rule.
3. Label used per domain is listed in the archived `superseded/day3_splits/domain_groups.csv` (`pfam_label`, `pfam_label_type`, `cath_topology`). Pfam: {n_clan} domains use a clan, {n_famnc} use a family without a clan, {len(pf_none)} have no Pfam label ({', '.join(pf_none)}). CATH: {n_dom - len(cath_none)} labelled, {len(cath_none)} without ({', '.join(cath_none)}). {n_both_missing} domains lack both. A missing label simply contributes no link, so these domains can only join through the other label; this **understates sharing** (undetected relatives stay apart), and a domain with no link is its own group.
4. Each connected component is one group. All variants of a domain stay together; all domains of a component are on one side of every split.
5. Components are sorted by variant count (largest first; ties by a random key from `numpy.random.default_rng(SPLIT_SEED)`), each is put in the fold with the fewest variants so far (ties by the same generator). `GroupKFold` defaults are not used. SPLIT_SEED = {SPLIT_SEED} (in `src/config.py`).
6. Result: {n_comp} components, {n_single} singletons. The largest component has {len(big)} domains ({big.variants.sum():,} variants, {big.variants.sum()/_tot:.1%} of all variants).

| component | domains | variants | % variants | fold | members |
|---|---|---|---|---|---|
{comp_tab}

Singleton components ({n_single}): {single_list}.

**Sensitivity regimes (reported beside the primary, never replacing it).** C-whole: every domain its own group, same assignment method. C-30: the {ID_THRESHOLD_PRIMARY:.0%} identity rule with average linkage (identity over the shorter sequence; {c30_n} clusters, largest {c30_big}), same assignment method. **Regimes A and B as in the brief:** A = `KFold({N_FOLDS}, shuffle=True)` over variants; B = `GroupKFold({N_FOLDS}, shuffle=True)` with groups = (domain, position); both seeded with SPLIT_SEED.

**Fold table** (per fold: domains, variants, ratio to mean fold size; last number = largest/mean).

| regime | {fold_hdr} | max/mean |
|{fold_sep}|
{frozen_tab}

Regimes A and B hold out variants or positions (all {n_dom} domains in every training set); only the C regimes hold out domains. Assertions ran in `src/splits.py` (now archived and blocked from rerunning; log `superseded/day4_results/splits.txt`): every variant is assigned; for B, C-primary, C-whole and C-30 no held-out group appears in training; for C-primary no held-out domain shares a Pfam clan/family or CATH topology with any training domain.

**Decided before modelling (all frozen 2026-12-12):** the primary regime C rule and its labels; the sensitivity regimes; the fold-assignment method and seed; the identity definition and alignment settings (section 2); the QA rule for structures; regimes A and B; the metrics, baselines and models in section 7. Also frozen on 2026-12-12 (owner approved): the near-assay-limit rule and the baseline protocol (sections 7 and 6d).

**Database releases (checked {rel_date} from public endpoints by `src/database_releases.py`; the labels were fetched 2026-12-12; verified only that these are the versions the services reported at the check).** UniProtKB {r_uni.release} (released {r_uni.release_date}). InterPro {r_ip.release} and Pfam {r_pfam.release}. **Unverified:** the release of the CATH data served by PDBe (InterPro lists CATH-Gene3D {r_cathg.release}, a different resource; `cathdb.info/version`: {r_cathsite.status}), the SCOP version behind PDBe (appears old), and the PDBe/SIFTS release. Table: `results/database_releases.csv`.

## 6d. Baseline protocol (written 2026-12-12 before any baseline score; the rules are unchanged and are now applied to the development set only)
Code: `src/baselines.py` (predictors and the splits.csv hash gate), `src/baseline_metrics.py`, `src/baseline_bootstrap.py`, `src/baseline_figure.py` (run in order by `src/evaluate.py`). Seeds: `SPLIT_SEED`, `TIE_SEED` = {TIE_SEED}. Out-of-fold only: for each regime and fold f, every fitted quantity uses only variants with fold != f; predictions are made for fold f.
- **B0** mean `DMS_score` by (wild-type, mutant) amino-acid pair on the training folds; if the pair is absent in training, the mutant-amino-acid mean, then the global training mean (the number of fallbacks is reported).
- **B1** BLOSUM62 score of (wild-type, mutant) from Biopython `substitution_matrices`; no fitting. Higher = more conservative = predicted more stable.
- **B2** burial x hydrophobicity change, no fitting: `(1 - RSA) * (KD[mutant] - KD[wild-type])`, RSA from the position map clipped to [0, 1] (Shrake-Rupley), Kyte-Doolittle table in `config.py`. The {n_rsa_na} positions with no RSA use the domain's median RSA. Sign is fixed in advance (higher = more stable) and is **not** flipped after seeing results.
- **RANDOM floor:** uniform random predictions, seed `TIE_SEED`; expected Spearman about 0 and top-{TOPK_FRAC:.0%} recall about {TOPK_FRAC:.2f}.
- **POS_MEAN (regime A only; a leakage diagnostic, not a baseline):** mean `DMS_score` of the other training-fold variants at the same (domain, position), falling back to B0. It is undefined for regimes B and C (the position is held out) and is never reported for them.
- **Metrics:** per-domain Spearman rho between predictions and `DMS_score` over that domain's out-of-fold variants (every domain in every regime); headline = mean and standard deviation across the {n_dom} domains. Top-{TOPK_FRAC:.0%} recall: k = ceil({TOPK_FRAC:.2f} n) per domain; overlap of the k highest predictions with the k highest measured values divided by k; prediction ties broken by a seeded random permutation. A domain with a constant prediction has an undefined rho and is excluded and counted. Each metric is reported on all variants and on unflagged variants (section 7).
- **Regimes:** A and B and the primary C as rebuilt on the development set in section 6e; C-whole and C-30 as sensitivity, reported beside them.
- **Leakage gap:** mean rho under A minus mean rho under C primary, per method; uncertainty from a paired bootstrap over the {n_dom} domains ({N_BOOTSTRAP:,} resamples, seed `TIE_SEED`). This describes spread across domains, not statistical significance across independent proteins.
- **Old and new numbers.** Mean per-domain Spearman rho and top-{TOPK_FRAC:.0%} recall, all variants, on the old 64-domain splits (archived), on the first development set (archived, `superseded/first_draw/`) and on the current development set (this section's rules, unchanged); the domains and folds differ, so differences mix both (`results/baselines_old_vs_new.csv`):

| regime | method | rho 64 domains (first baselines) | rho first dev set | rho current dev set | recall 64 | recall first dev | recall current dev |
|---|---|---|---|---|---|---|---|
{ovn_tab}

- **No tuning.** Nothing is fitted to the held-out fold. Results are reported as they come, including if baselines score near zero.

## 6e. Sealed held-out set and development splits (FROZEN 2026-12-12; overrides the brief's line 77)
**Decision (owner, 2026-12-12).** About {n_sealed/(n_sealed+n_dev):.0%} of the variants are sealed as a held-out set that is scored once. Nested cross-validation runs on the other {n_dev/(n_sealed+n_dev):.0%} (the development set). Reason: to follow standard machine-learning practice despite the small dataset.

**What had been seen before the decision.** The first baseline scores (B0, B1, B2, random, same-position mean) on the old 64-domain splits were seen before this decision; they are archived in `superseded/day4_results/`. **No trained-model score exists.** The baselines have no fitted parameters apart from B0's pair means. The sealing rules and the seed (`SEAL_SEED` = {SEAL_SEED}) were written into `src/config.py` before the draw, {kept_text}

**Archive.** The old `splits.csv` and `domain_groups.csv` were moved, and the first baseline results, logs and the previous plan copied, into `superseded/` (nothing deleted). Every file and its SHA-256:

| file | action | bytes | sha256 |
|---|---|---|---|
{man_tab}

**Sealing rules (`src/seal_heldout.py`; fixed order, no overlaps; a separate stream `default_rng([SEAL_SEED, k])` per step).**
1. **C (held-out domains), rule of the FIRST draw (the rule now in force is section 6f):** whole bundles of the frozen combined-label rule (shared Pfam clan, or Pfam family where there is no clan, or shared CATH topology), never the largest bundle. A seeded random order of the remaining bundles is taken; a bundle is added only if the sealed domain count stays at most {SEAL_C_DOMAINS_MAX} and the sealed variant share at most {SEAL_C_FRAC + SEAL_C_FRAC_TOL:.0%}; the draw stops once there are at least {SEAL_C_DOMAINS_MIN} domains and at least {SEAL_C_FRAC - SEAL_C_FRAC_TOL:.0%} of all variants (target about {SEAL_C_FRAC:.0%}).
2. **B (held-out positions):** from the non-sealed domains, whole (domain, position) groups; positions per domain by largest-remainder allocation proportional to the domain's variants; accepted if the total is within {SEAL_TOL:.0%} of {SEAL_B_TARGET:,} variants.
3. **A (held-out variants):** from the remaining non-sealed variants not at a sealed B position, exactly {SEAL_A_TARGET:,} variants, per-domain quota proportional to the remaining variants, drawn uniformly at random.

**Result.**

| regime | domains | variants | share of all variants |
|---|---|---|---|
{sealed_tab}

Sealed C bundles (all whole bundles):

| bundle | domains | variants | members | labels |
|---|---|---|---|---|
{bundle_tab}

{c_para} Per-domain counts (sealed by regime and development) are in `results/sealed_per_domain.csv`; each of the {len(spd_dev)} domains that stay in development has between {int(spd_dev.sealed_total.min())} and {int(spd_dev.sealed_total.max())} variants sealed ({spd_dev.sealed_share.min():.1%} to {spd_dev.sealed_share.max():.1%} of its variants).

**Development splits (`src/dev_splits.py`; {N_FOLDS} folds; `SPLIT_SEED` = {SPLIT_SEED}; same rules as section 6c).** A = `KFold(shuffle)` over development variants; B = `GroupKFold(shuffle)` over (domain, position); C primary = the combined-label bundles of the development domains, assigned largest first to the fold with the fewest variants (seeded ties); sensitivities C-whole and C-30 (average linkage at {ID_THRESHOLD_PRIMARY:.0%} identity over the shorter sequence, recomputed on the development domains). The sealing did not split any bundle. Fold table (domains, variants, ratio to the regime's mean fold; last column = largest/mean):

| regime | {fold_hdr} | max/mean |
|{fold_sep}|
{dev_fold_tab}

Primary bundles of two or more domains ({n_dev_comp} bundles, {n_dev_single} singletons):

| bundle | domains | variants | % of development | fold | members |
|---|---|---|---|---|---|
{dev_comp_tab}

The largest bundle is {int(dev_big.domains)} domains and {dev_big.share_of_dev:.1%} of the development variants, so one C-primary fold is at least {dev_big.share_of_dev*N_FOLDS:.3f}x the mean; the realised largest/mean is {dev_ratio_C:.3f}. Assertions in `src/dev_splits.py` and in the independent audit `src/check_splits_independent.py`: every variant has one fold; no held-out (domain, position), bundle, cluster or domain is in training; no held-out domain shares a Pfam clan, family or CATH topology with a training domain; nothing sealed appears in the development set; no sealed C domain shares a label with a development domain; no sealed B position appears in development; the sha256 values above are checked.

**Inner-fold tuning rule (stated, not run).** Inside each outer training set, hyperparameters are tuned only with {INNER_FOLDS} grouped inner folds built with the same grouping as the regime (C: whole bundles; B: (domain, position); A: random variants), seed `INNER_SEED` = {INNER_SEED}, balanced by the same assignment; the criterion is {TUNING_CRITERION}, never a rank metric, never an outer fold, never the sealed set. **The sealed set is scored once, after every choice is frozen.**

**Guard and sealed-file format (updated 2026-12-12).** The sealed file carries identifiers only (domain, position, mutant, regime); the measured scores are not in it. The earlier with-scores file is archived in `superseded/sealed_with_scores/` (sha256 `{SEALED_WITH_SCORES_SHA256}`). Only `src/final_eval.py` joins the identifiers to the scores (`data/processed/single_substitutions.csv.gz`); it does nothing without `--confirm`, checks the sealed file's sha256 against the frozen value, appends START and DONE lines to the run log `results/final_eval_runs.log`, and refuses a second completed run (the sealed set is scored once). The baseline and evaluation scripts import `src/no_sealed.py`, which makes any read of the sealed file raise an error and blocks `import final_eval`; the sealed path is opened only by `src/seal_heldout.py`, `src/check_splits_independent.py` and `src/final_eval.py`, and the audit checks this (static scans, runtime attempts, a dry run of `final_eval.py`, and corruption self-tests).

{f6}
{m1_sec}
{m1_diag}{m1_diag_result}
{m2_sec}{m2_result}
{m2j_sec}{m2j_result}
{m2k_sec}
## 7. Carried forward from the brief (updated 2026-12-12)
- **Regimes:** A random variants; B held-out (domain, position); C held-out clusters, the honest headline.
- **Nested grouped CV (on the development set):** outer folds for reporting; inner grouped folds for tuning (rule in section 6e); all predictions shown in the viewer are out-of-fold. The sealed set is scored once.
- **Baselines:** B0 mean score by (wild-type, mutant) pair, fitted on training folds only; B1 BLOSUM62; B2 burial x hydrophobicity change. No "position mean" baseline for regimes B and C.
- **Models:** M1 gradient boosting on structure and substitution features; M2 adds ESM-2 wild-type marginal and per-residue embedding; uncertainty from an ensemble.
- **Metrics:** per-domain Spearman rho (mean and sd across held-out domains in regime C); top-{TOPK_FRAC:.0%} recall; leakage gap (A minus C); the same metrics for every baseline.
- **Near-assay-limit rule (owner approved 2026-12-12, FROZEN):** implied variant dG = wild-type dG (`wt_dg_med`, Zenodo `Single_DMS_list.csv`, per domain) + `DMS_score`. Flag a variant if implied dG < {NEAR_LIMIT_LOW} or > {NEAR_LIMIT_HIGH}. Every metric is reported **both** on all variants **and** on unflagged variants only. Predictions and training are never changed by the flag; only the evaluation subset. Flags are in `data/processed/variant_flags.csv` (`src/flags.py`, log `results/logs/flags.txt`): {fl_low:,} low ({fl_low/n_var:.2%}), {fl_high:,} high ({fl_high/n_var:.2%}), {fl_tot:,} total ({fl_tot/n_var:.2%}); at most {gfl['mean'].max():.1%} of any domain; at least {int((gfl['size'] - gfl['sum']).min())} unflagged variants per domain.
- **Ordering rule:** the sealed-set results are produced once, after every choice above is frozen. Never tune on held-out or sealed results.

## 8. Not done / limits
Sealed-set design: the sealed C draw has {n_sealed_C_dom} domains ({SSUM.loc['C', 'share_of_all']:.2%} of variants) and the total sealed share is {n_sealed/(n_sealed+n_dev):.2%}; the largest development bundle ({int(dev_big.domains)} domains, {dev_big.share_of_dev:.1%} of development variants) forces a C-primary fold of {dev_ratio_C:.3f}x the mean; the first baseline numbers on the old split were seen before the design change; the sealed set has {n_sealed_C_dom} held-out domains, so its per-domain spread will be wide. No trained model yet (the first baselines have no fitted parameters apart from B0's pair means). Label coverage gaps ({len(cath_none)} CATH and {len(pf_none)} Pfam domains unlabelled, so sharing is understated; SIFTS and Pfam caveats in section 6b); the primary groups still reflect only what Pfam and CATH annotate, so unannotated structural relatives may remain across folds; the largest primary component ({len(big)} domains, {big.variants.sum()/_tot:.0%} of variants) must be held out together, so the headline regime C has fold sizes within {prim_ratio:.3f}x of the mean but uneven component sizes; database release numbers partly unverified (section 6c); null uses amino-acid shuffles that keep composition but not local structure; identity near thresholds is uncertain by a few points (section 3).

## 9. Reproduction
`src/identity.py` (identity and null, seed {NULL_SEED}), `src/clusters.py` (clusters, fold preview, figure; seed {SPLIT_SEED}), `src/fetch_families.py`, `src/fetch_clans.py`, `src/label_domains.py`, `src/label_groups.py` (family and fold labels, section 6b; raw responses cached in `data/raw/families/`), `src/splits.py` (writes `data/processed/splits.csv` and `domain_groups.csv`; log `results/logs/splits.txt`), `src/features.py`, `src/train_m1.py`, `src/eval_m1.py`, `src/uncertainty_m1.py` (M1, section 6g), `src/diag_domain_mean.py`, `src/diag_global_permutation.py`, `src/embed_wt.py`, `src/features_m2.py`, `src/train_m2.py`, `src/eval_m2.py`, `src/diag_centred_canary_m2.py`, `src/canary_report_m2.py`, `src/baselines_folds.py`, `src/check_fold_ranges.py`, `src/compare_models.py` (M2, sections 6i and 6j; `results/model_comparison.csv`), `src/feature_provenance.py` (feature provenance and domain identification; `results/feature_provenance.csv`), `src/diag_report.py` (post-hoc diagnostics, section 6h), `src/final_eval.py` (sealed scoring only), `src/brief_log_cleanup.py`, `src/apply_brief_trim.py`, `src/list_name_mentions.py`, `src/archive_superseded.py`, `src/pfam_unchecked.py`, `src/beta_feasibility.py`, `src/archive_first_draw.py`, `src/seal_heldout.py` (with `src/split_tools.py`; stratified redraw of C, section 6f), `src/dev_splits.py`, `src/no_sealed.py`, `src/compare_baselines.py`, `src/check_splits_independent.py` (independent audit), `src/sh3_identity.py`, `src/database_releases.py`, `src/zenodo_zip_check.py`, `src/flags.py`, `src/baselines.py`, `src/baseline_metrics.py`, `src/baseline_bootstrap.py`, `src/baseline_figure.py`, `src/evaluate.py` (runs the three baseline scripts), `src/write_plan.py` (this file). Logs: `results/logs/identity.txt`, `results/logs/clusters.txt`. Tables: `data/processed/domain_labels.csv`, `results/label_group_summary.csv`, `results/label_shared_groups.csv`, `results/label_fold_preview.csv`, `data/processed/pairwise_identity.csv`, `results/null_identity.csv.gz`, `results/cluster_summary.csv`, `results/fold_preview.csv`.
"""
(ROOT / "docs" / "analysis_plan.md").write_text(doc); print(len(doc.splitlines()), "lines written")

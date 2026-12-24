"""Single source of truth for project-wide constants. Every script imports from here."""
from pathlib import Path

PROJECT_NAME = "DomainExpanse"
PROJECT_SLUG = PROJECT_NAME.lower()
SUBTITLE = "Leakage-controlled prediction of mutational stability on unseen protein domains"

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"
DMS_DIR = RAW / "DMS_ProteinGym_substitutions"
REFERENCE_CSV = RAW / "DMS_substitutions.csv"   # ProteinGym reference file (NOT yet available, see Log)

ASSAY_TAG = "Tsuboyama_2023"
EXPECTED_N_ASSAYS = 64

# ---- Day 3 analysis settings (DRAFT: written before any identity, cluster or fold result was computed) ----
N_FOLDS = 5
SPLIT_SEED = 20261213          # seed for fold assignment (single value, chosen before any result was seen)
NULL_SEED = 20261214           # seed for the shuffled-sequence null
N_NULL_PER_PAIR = 50           # shuffled sequence pairs per real pair
# Identity definition (primary): matches in the global alignment / length of the SHORTER sequence.
# Secondary (reported only): matches / alignment length (gaps included).
ALIGN_MATRIX = "BLOSUM62"; ALIGN_GAP_OPEN = -10.0; ALIGN_GAP_EXTEND = -0.5   # global mode, end gaps penalised like internal gaps
# Cluster rule: link two domains if identity >= threshold; connected components (single linkage) = clusters.
ID_THRESHOLD_PRIMARY = 0.30
ID_THRESHOLD_STRICTER = 0.25   # lower threshold links more domains = stricter leakage control
ID_THRESHOLD_LOOSER = 0.40     # higher threshold links fewer domains = looser leakage control

# ---- Day 3 FROZEN settings (2026-12-12, before any model score exists) ----
# Primary regime C: link two domains if they share a Pfam clan (Pfam family when the family has no clan) OR a CATH topology (C.A.T).
# Sequence identity is NOT used to link domains in the primary rule. Domains without a usable label are singletons.
# Fold assignment for all regime C variants: components sorted by variant count (largest first), ties by a seeded random key;
# each goes to the fold with the fewest variants so far, ties by seeded random choice. Seed = SPLIT_SEED. No GroupKFold defaults.
# Sensitivity: C_whole (each domain its own group), C_30 (average linkage, identity over shorter sequence >= ID_THRESHOLD_PRIMARY).
# Regimes A and B as in the brief: A = KFold(shuffle) on variants, B = GroupKFold(shuffle) on (domain, position); both seeded with SPLIT_SEED.
SPLITS_FILE = ROOT / "superseded" / "day3_splits" / "splits.csv"                  # ARCHIVED 2026-12-12 (superseded by the sealed-set design); never read by Day 4+ code
DOMAIN_GROUPS_FILE = ROOT / "superseded" / "day3_splits" / "domain_groups.csv"     # ARCHIVED, same reason
FROZEN_DATE = "2026-12-12"

# ---- Day 4 FROZEN settings (2026-12-12; written before any baseline score was computed) ----
NEAR_LIMIT_LOW = -0.5          # implied dG = wt_dg_med (Single_DMS_list.csv) + DMS_score; flag "near assay limit" if < LOW or > HIGH
NEAR_LIMIT_HIGH = 4.5          # every metric is reported on all variants AND on unflagged variants only
TOPK_FRAC = 0.10               # top-k recall with k = ceil(0.10 * n variants of the domain)
TIE_SEED = 20261215            # seeded random tie-break when ranking predictions that tie (used in top-k recall)
VARIANT_FLAGS_FILE = PROCESSED / "variant_flags.csv"
# Kyte-Doolittle hydropathy (fixed table, B2 baseline)
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)

# ---- Integrity gate and reporting settings (added 2026-12-12; no value above was changed) ----
SPLITS_V1_SHA256 = "3f647a62721ba1e9c40932599fcbce7a4bcc9886a5e01d9e9b00b8eab02370ee"   # sha256 of the ARCHIVED Day 3 splits.csv (superseded/day3_splits/); only used to verify the archive
PLAN_FILE = ROOT / "docs" / "analysis_plan.md"
N_BOOTSTRAP = 2000             # paired bootstrap resamples over domains (leakage gap)
TIE_TOL = 0.02                 # reporting only: identity differences between co-optimal alignments larger than this are counted

# ---- Sealed held-out set and development splits (owner decision 2026-12-12; written BEFORE any sealed draw) ----
# About 20% of the variants are sealed and scored once (Day 7); nested CV runs on the other 80% (the development set). Overrides brief line 77.
# Order of draws (src/seal_heldout.py), each with its own stream numpy.random.default_rng([SEAL_SEED, k]), k = 1 (C), 2 (B), 3 (A); no overlaps:
#  C: whole bundles of the frozen combined-label rule (Pfam clan or family, CATH topology), never the largest bundle (13 domains); a seeded random order of bundles is taken, a bundle is added only if
#     the sealed domain count stays <= SEAL_C_DOMAINS_MAX and the sealed variant share stays <= SEAL_C_FRAC + SEAL_C_FRAC_TOL; stop when the count >= SEAL_C_DOMAINS_MIN and the share >= SEAL_C_FRAC - SEAL_C_FRAC_TOL;
#     if a pass ends without success the next attempt (same stream) draws a new order.
#  B: from the non-sealed domains, whole (domain, position) groups; positions per domain by largest-remainder allocation proportional to the domain's variants so the total is about SEAL_B_TARGET variants;
#     accepted if the realised total is within SEAL_TOL of the target, otherwise the next attempt (same stream) redraws.
#  A: from the remaining non-sealed variants (not at a sealed B position), exactly SEAL_A_TARGET variants, quota per domain by largest-remainder allocation proportional to the domain's remaining variants, drawn uniformly at random.
SEAL_SEED = 20261216
SEAL_C_DOMAINS_MIN, SEAL_C_DOMAINS_MAX = 8, 10
SEAL_C_FRAC, SEAL_C_FRAC_TOL = 0.14, 0.02
SEAL_B_TARGET = 2000
SEAL_A_TARGET = 2000
SEAL_TOL = 0.05
SEAL_MAX_ATTEMPTS = 100000
DEV_SET_FILE = PROCESSED / "dev_set.csv"              # the sealed file path is deliberately NOT defined here; only src/seal_heldout.py and src/check_splits_independent.py name it
DEV_SPLITS_FILE = PROCESSED / "dev_splits.csv"
# Development splits (src/dev_splits.py): A, B, C rebuilt on dev_set.csv only, N_FOLDS folds, SPLIT_SEED, same rules as Day 3 (C = combined-label components; C-whole and C-30 sensitivities, C-30 average linkage recomputed on the development domains).
# Inner-fold tuning rule (STATED, NOT RUN; for Day 5 onward): inside each outer training set, tune only with INNER_FOLDS grouped folds built with the same grouping as the regime (C: whole bundles, B: (domain, position), A: random variants),
# seeded with INNER_SEED and balanced by the same assignment; choose hyperparameters by mean squared error on the inner held-out folds (never by the reported rank metric, never on an outer fold, never on the sealed set).
# The sealed set is scored once, after every choice is frozen (Day 7).
INNER_FOLDS = 4
INNER_SEED = 20261217
TUNING_CRITERION = "mean squared error on inner held-out folds"

# ---- Frozen hashes of the CURRENT sealed-set design (stratified redraw of C, 2026-12-12; computed by seal_heldout.py and dev_splits.py; the first draw's are the *_V1_* values below) ----
SEALED_SHA256_FROZEN = "d55d4aade419bb8df950fec003ca7562bf81fb6ec310b2357cb33f8e100d8e71"       # the sealed file (hash only; baseline code cannot read it, see no_sealed.py)
DEV_SET_SHA256_FROZEN = "f84682b33e5304be64ddcd6b98b5efea4e9f464b481c6257a0ad2461955687f6"       # data/processed/dev_set.csv
DEV_SPLITS_SHA256_FROZEN = "6ddea85bf20334ca9eea3b7db34b046b89fdca8ecf96b88a8c10f72f0794ef18"    # data/processed/dev_splits.csv

# First-draw hashes (2026-12-12, superseded by the stratified redraw of sealed C; the files are archived in superseded/first_draw/). Kept for the record and for the archive step.
SEALED_V1_SHA256 = "e794775094dd270b74fe15bf8c0a3339ef372548a0a76680a44a3cecda9f0776"
DEV_SET_V1_SHA256 = "051c33643c79b161fd1dd6e56f387443c4b3165d3aea51024cb1a1a337281b2c"
DEV_SPLITS_V1_SHA256 = "527f7e86ac8b85258a860adb7877f0a8c8ef2aefdb8c0a32fab25c13e9dc6b4f"

# The redrawn sealed file as first written (with a score column); archived when the scores were taken out of it (owner request 2026-12-12; see src/seal_heldout.py --strip-scores)
SEALED_WITH_SCORES_SHA256 = "d18aa3e3bea993c3382a0c2e16992bd4fd3fe0c4a7044dbfc0b563f08e9cea21"

# Owner's stated targets (2026-12-12), recorded for the plan text only; the draw itself uses the SEAL_* limits above
SEAL_C_DOMAINS_TARGET = 9          # "about 9 domains (8 to 10)"
SEAL_TOTAL_TARGET = 0.20           # "about 20% of the dataset"

# ---- Label acceptance (owner rule, applied in src/label_domains.py since Day 3; moved here 2026-12-12 without changing the value) ----
# A Pfam or CATH label counts for a domain only if at least this many residues of the hit lie inside the construct.
MIN_OVERLAP_RESIDUES = 10

# ---- Stratified redraw of sealed C (owner decision 2026-12-12, option (a); written BEFORE the redraw was run) ----
# Reason: the first draw sealed no CATH Mainly Beta domain while 13 of 64 domains are Mainly Beta; 12 of those 13 sit in the excluded 13-domain bundle, and the only eligible one is SAV1_MOUSE.
# Rule (src/seal_heldout.py, one run, no retries, no seed change; stream default_rng([SEAL_SEED, 1]) as before):
#   C = whole bundles only; the 13-domain bundle is excluded; the bundle that contains SEAL_C_FORCED_DOMAIN is forced in; then ONE pass of a seeded random order over the other eligible bundles, adding a bundle only if the
#   sealed domain count stays <= SEAL_C_DOMAINS_MAX and the sealed variant share stays <= SEAL_C_MAX_FRAC, and stopping as soon as the count is >= SEAL_C_DOMAINS_MIN. If the pass ends below SEAL_C_DOMAINS_MIN the script stops with an error.
#   B and A then follow exactly as before (streams [SEAL_SEED, 2] and [SEAL_SEED, 3]) on the new C. SEAL_C_FRAC and SEAL_C_FRAC_TOL above belong to the first draw only and are not used by the redraw.
SEAL_C_FORCED_DOMAIN = "SAV1_MOUSE"
SEAL_C_MAX_FRAC = 0.15

# ---- M1 (gradient boosting on structure and substitution features), frozen 2026-12-12 BEFORE any M1 score; plan section 6g ----
M1_REGIMES = ["A", "B", "C_primary"]
M1_FEATURES = ["wt_hyd", "mt_hyd", "d_hyd", "wt_vol", "mt_vol", "d_vol", "wt_chg", "mt_chg", "d_chg", "wt_pro", "mt_pro", "wt_gly", "mt_gly", "blosum62", "rsa", "contacts10", "rel_pos"]
M1_GRID = {"learning_rate": [0.05, 0.1], "max_leaf_nodes": [15, 31], "min_samples_leaf": [20, 100]}      # 8 combinations, in this order (ties in the inner MSE go to the earlier one)
M1_FIXED = dict(loss="squared_error", max_iter=100, early_stopping=False)                               # every other HistGradientBoostingRegressor parameter stays at the scikit-learn default
M1_N_MEMBERS = 10                  # bootstrap members per seed
M1_SEEDS = [20261221, 20261222, 20261223]      # model seeds; the first is the only seed used in the 1-seed (tuning-stage) run; all three in the final run
M1_CANARY_SEED = 20261224          # seed of the within-domain target shuffle in the canary
M1_CANARY_MAX_ABS_RHO = 0.03       # canary passes only if |mean per-domain rho| <= this in every regime
M1_CONTACT_RADIUS = 10.0           # Angstrom, between C-beta atoms (C-alpha for glycine)

# ---- POST-HOC DIAGNOSTICS after the failed canary (2026-12-12; plan section 6h; written before they were run). M1, the grid, the features and the 0.03 canary limit are NOT changed. ----
M1_DIAG_SEED = 20261225            # seed of the single global permutation of the development targets (diagnostic 2)
# Second round of POST-HOC diagnostics (plan section 6h, written 2026-12-12 before running): 5 global-permutation seeds (the first is the run already done) and a centred canary with 3 shuffle seeds.
M1_DIAG_PERM_SEEDS = [20261225, 20261226, 20261227, 20261228, 20261229]
M1_CENTRED_SEEDS = [20261230, 20261231, 20261232]


# M2 (plan section 6i, frozen 2026-12-13 before any M2 score): M1's 17 features plus ESM-2 wild-type marginal and the wild-type per-residue embedding reduced to N_PCS principal components.
# Head, grid, fixed settings, ensemble size and model seeds are those of M1 (M1_FIXED, M1_GRID, M1_N_MEMBERS, M1_SEEDS). Centred-canary shuffle seeds are new. The limit 0.03 is unchanged.
ESM_MODEL = "esm2_t12_35M_UR50D"                      # name of the model; the hub address to download it is given to src/embed_wt.py with --hub-id
ESM_N_PCS = 8                                       # principal components of the 480-dimensional wild-type embedding (fitted on the 56 development domains' residues; no score used)
ESM_FEATURES = ["esm_wt_marginal"] + [f"esm_pc{i}" for i in range(1, ESM_N_PCS + 1)]
M2_FEATURES = M1_FEATURES + ESM_FEATURES            # 26
M2_CENTRED_SEEDS = [20261240, 20261241, 20261242]   # shuffle seeds of the M2 centred canary (limit M1_CANARY_MAX_ABS_RHO on the mean over the 3 seeds, per regime)
M2_CENTRED_SEEDS_EXTRA = [20261243, 20261244]       # plan section 6j (declared 2026-12-13, NOT run): two more shuffle seeds for a post-hoc 5-seed read of the M2 centred canary; the 3-seed result stays the official one

NEAREST_NULL_SEED = 20261250   # step 11: seed of the 10,000 draws of the null maximum over n training domains (src/nearest_identity_null.py); one stream per n: default_rng([NEAREST_NULL_SEED, n])
NEAREST_NULL_DRAWS = 10000

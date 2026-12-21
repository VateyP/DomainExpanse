## Facts that go with every sealed table
- 11,341 of the 65,887 variants (17.2%) are sealed. Sealed A: 2,000 variants in 56 domains (about 36 per domain; 3.0% of all variants). Sealed B: 2,035 variants in 56 domains, whole (domain, position) groups (3.1%). Both are in domains that are also in the development set.
- Sealed C: 7,306 variants in 8 domains (11.1%), none of them in the development set, in four whole bundles (bundle 15: PIN1_HUMAN SAV1_MOUSE TCRG1_MOUSE; bundle 10: ILF3_HUMAN; bundle 21: SPG2_STRSG VRPI_BPT7; bundle 11: ISDH_STAAW RBP1_HUMAN). It is ONE seeded draw (`SEAL_SEED` 20261216, rule of plan 6f), so the sampling uncertainty of its mean cannot be estimated and no interval is computed. It contains ONE Mainly Beta domain (SAV1_MOUSE), so it says almost nothing about beta-class domains.
- Each sealed variant is scored with the prediction column of its own regime. Both models were fitted once on the full development set and scored once (`results/final_eval_runs.log`); nothing was refitted, retuned, chosen or dropped after a score. Baselines were not scored on the sealed set. The mean is over domains of the per-domain Spearman rho (all-domain estimator, plan 6k(a)); recall is top-10% recall. No leakage gap is computed on the sealed set (A and C use different domains).
- Canary status. **M1:** the original single-seed canary FAILED (A +0.072, B +0.122, C primary +0.119 against 0.03); the centred canary met the limit in all three regimes over 3 seeds (A -0.006, B -0.017, C primary -0.004). **M2:** the centred canary did NOT meet the limit in A (-0.031) and B (-0.040) over 3 seeds and met it in C primary (+0.012); the post-hoc 5-seed read (A -0.009, B -0.028, C primary +0.007) does not replace the official 3-seed result. **M2 ESM-2 pretraining-overlap limit:** ESM-2 was pretrained on sequence-clustered UniProt, which probably contains these domains or close homologs; regime C does not control that overlap, and the overlap was not measured.

## Table S1: headline (mean per-domain Spearman rho (sd across domains) | mean top-10% recall | domains, variants, domains with undefined rho)
The 'development cross-validation' reference columns that plan 6k(c) lists beside S1 are NOT shown here, because the instruction for this report says no comparison with development scores; they remain in `results/model_comparison.csv`.

| model | subset | sealed A | sealed B | sealed C |
|---|---|---|---|---|
| M1 | all variants | +0.691 (0.147) \| 0.263 \| 56 dom., 2,000 var., 0 undef. | +0.522 (0.293) \| 0.231 \| 56 dom., 2,035 var., 0 undef. | +0.608 (0.072) \| 0.189 \| 8 dom., 7,306 var., 0 undef. |
| M1 | unflagged only | +0.681 (0.150) \| 0.254 \| 56 dom., 1,942 var., 0 undef. | +0.509 (0.298) \| 0.225 \| 56 dom., 2,004 var., 0 undef. | +0.596 (0.075) \| 0.190 \| 8 dom., 7,199 var., 0 undef. |
| M2 (ESM-2 pretraining-overlap limit) | all variants | +0.770 (0.119) \| 0.397 \| 56 dom., 2,000 var., 0 undef. | +0.593 (0.313) \| 0.278 \| 56 dom., 2,035 var., 0 undef. | +0.675 (0.080) \| 0.279 \| 8 dom., 7,306 var., 0 undef. |
| M2 (ESM-2 pretraining-overlap limit) | unflagged only | +0.763 (0.120) \| 0.389 \| 56 dom., 1,942 var., 0 undef. | +0.584 (0.314) \| 0.283 \| 56 dom., 2,004 var., 0 undef. | +0.664 (0.085) \| 0.281 \| 8 dom., 7,199 var., 0 undef. |

## Table S2: sealed C per domain (all variants; M1 and M2 each scored once)

| domain | bundle | variants | M1 rho | M1 recall | M2 rho | M2 recall |
|---|---|---|---|---|---|---|
| ILF3_HUMAN | 10 | 1,329 | +0.607 | 0.256 | +0.599 | 0.211 |
| ISDH_STAAW | 11 | 940 | +0.677 | 0.202 | +0.667 | 0.319 |
| RBP1_HUMAN | 11 | 975 | +0.609 | 0.173 | +0.733 | 0.224 |
| PIN1_HUMAN | 15 | 686 | +0.637 | 0.130 | +0.742 | 0.319 |
| SAV1_MOUSE (the Mainly Beta domain) | 15 | 679 | +0.509 | 0.074 | +0.608 | 0.456 |
| TCRG1_MOUSE | 15 | 621 | +0.634 | 0.381 | +0.742 | 0.317 |
| SPG2_STRSG | 21 | 1,029 | +0.495 | 0.165 | +0.553 | 0.175 |
| VRPI_BPT7 | 21 | 1,047 | +0.694 | 0.133 | +0.758 | 0.210 |
| **sealed C mean, all 8 domains** | | 7,306 | +0.608 (sd 0.072) | 0.189 | +0.675 (sd 0.080) | 0.279 |
| **sealed C mean without SAV1_MOUSE (7 domains; descriptive, fixed in advance)** | | 6,627 | +0.622 (sd 0.065) | 0.206 | +0.685 (sd 0.081) | 0.254 |

## Table S3: sealed A and B (per-domain values are in `results/final_eval_sealed.csv`)

| regime | domains | variants per domain: min / median / max | M1 median rho (all; unflagged) | M2 median rho (all; unflagged) |
|---|---|---|---|---|
| A | 56 | 22 / 36.5 / 46 | +0.720; +0.704 | +0.814; +0.795 |
| B | 56 | 18 / 38 / 57 | +0.562; +0.562 | +0.698; +0.677 |

About 36 variants per domain make a per-domain rho noisy (sealed A). In sealed B the per-domain count varies with the whole positions drawn.

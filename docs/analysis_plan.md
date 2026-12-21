# Analysis plan: DomainExpanse

*Leakage-controlled prediction of mutational stability on unseen protein domains.* Independent project, not peer reviewed.

> **STATUS: FROZEN on 2026-12-12, design revised the same day (sealed held-out set).** The owner decided on 2026-12-12 to seal about 17% of the variants as a held-out set scored once, and to run nested cross-validation on the rest (section 6e; overrides the brief's line 77). Sealed C was redrawn with a stratified rule (section 6f); the first draw (sha256 `e794775094dd270b74fe15bf8c0a3339ef372548a0a76680a44a3cecda9f0776`) is archived in `superseded/first_draw/`. The first-draft splits and the first baseline results on them are archived in `superseded/` (SHA-256 values in `superseded/MANIFEST.csv`). Frozen files: `data/processed/dev_splits.csv` sha256 `6ddea85bf20334ca9eea3b7db34b046b89fdca8ecf96b88a8c10f72f0794ef18`; `data/processed/dev_set.csv` sha256 `f84682b33e5304be64ddcd6b98b5efea4e9f464b481c6257a0ad2461955687f6`; `data/processed/sealed_heldout.csv` sha256 `d55d4aade419bb8df950fec003ca7562bf81fb6ec310b2357cb33f8e100d8e71` (identifiers only, no scores; opened only by `src/seal_heldout.py`, the audit and `src/final_eval.py`). Archived first-draft `splits.csv` sha256 `3f647a62721ba1e9c40932599fcbce7a4bcc9886a5e01d9e9b00b8eab02370ee` and `domain_groups.csv` sha256 `2210e7cfe05c970a4a897e8716545ff5eae9024ffffc79e8ea28b1e5e0dd6c8e`. **Disclosure:** no score of any kind has been seen on the sealed set. The first baseline scores on the old 64-domain split were seen before this decision; **no trained-model score exists.** Sections 2 to 6d are kept as the record of earlier decisions; sections 6e, 6f, 6g, 6h, 6i, 6j, 6k and 7 to 9 are current.

## 1. Scope
Pooled prediction of single-substitution folding stability (higher `DMS_score` = more stable; sign confirmed during data inspection) for the 64 Tsuboyama 2023 domains in ProteinGym: 65,887 single substitutions (multiple mutants excluded). 64 of 64 domains passed structure-mapping QA (0 mismatches, 0 unmapped positions). After sealing, the development set holds 54,546 variants of 56 domains and the sealed set 11,341 variants (section 6e).

## 2. Rules fixed before any identity, cluster or fold result was computed
These were written into `src/config.py` before running `src/identity.py`.
- Identity (primary): matches in the global alignment divided by the length of the **shorter** sequence. Secondary (reported only): matches divided by alignment length (gaps included).
- Alignment: Biopython `PairwiseAligner`, global mode, BLOSUM62, gap open -10.0, extend -0.5, end gaps penalised like internal gaps; the first optimal alignment is used.
- Clustering rule: link two domains if identity >= threshold; clusters = connected components (single linkage). Primary threshold 0.30; stricter (lower, links more) 0.25; looser (higher, links fewer) 0.40.
- Cross-validation: 5 folds; fold-assignment seed 20261213; null seed 20261214; `GroupKFold(shuffle=True)` called **once on the full variant array**, never per subset.

## 3. Identity and a shuffled-sequence null
All 2,016 domain pairs were aligned. The null shuffles each sequence of every real pair 50 times independently (composition and length kept) and aligns the shuffled pair the same way (100,800 null pairs).

| | mean | sd | median | 95th | 99th | 99.9th | max |
|---|---|---|---|---|---|---|---|
| real, identity over shorter | 0.208 | 0.050 | 0.206 | 0.293 | 0.333 | 0.386 | 0.458 |
| null, identity over shorter | 0.207 | 0.048 | 0.205 | 0.291 | 0.333 | 0.382 | 0.439 |
| real, identity over alignment length | 0.150 | 0.038 | 0.148 | 0.212 | 0.242 | 0.340 | 0.415 |
| null, identity over alignment length | 0.148 | 0.035 | 0.147 | 0.207 | 0.234 | 0.265 | 0.312 |

Chance identity reaches 0.439 (over shorter) and 0.312 (over alignment length). **The real distribution is almost the same as the null**: only 1 real pair exceeds the null maximum on the primary definition, and 3 on the secondary one (11 above its 99.9th percentile). Most of the 64 domains therefore show no pairwise sequence similarity beyond chance.

| threshold (primary definition) | real pairs >= t | null fraction >= t | expected chance links among 2,016 pairs |
|---|---|---|---|
| 0.25 | 436 | 0.1974 | 398.0 |
| 0.30 | 83 | 0.0347 | 69.9 |
| 0.40 | 2 | 0.0005 | 1.0 |

At the primary threshold of 0.30, about 70 of the 83 observed links are expected by chance alone.

Alignment ties: 1281 pairs have more than one optimal alignment; for 173 pairs the identity differs by more than 0.02 between co-optimal alignments (largest spread 0.130). Identity near a threshold is therefore uncertain by a few percentage points. The two definitions correlate at r = 0.832.

![Real identity against the shuffled null](../results/figures/identity_vs_null.png)

## 4. Clustering and chaining
"Chaining" is checked three ways: the size of the largest single-linkage cluster, the share of that cluster's internal pairs that fall below the threshold, and an average-linkage cut at the same threshold.

| rule | link when | clusters | singletons | largest (domains) | largest (% of variants) | average-linkage at same cut | internal pairs below threshold in largest cluster |
|---|---|---|---|---|---|---|---|
| stricter (pre-stated) | id_short >= 0.25 | 1 | 0 | 64 | 100% | 25 (largest 4) | 78% |
| PRIMARY (pre-stated) | id_short >= 0.30 | 11 | 9 | 51 | 79% | 42 (largest 4) | 94% |
| looser (pre-stated) | id_short >= 0.40 | 62 | 60 | 2 | 3% | 62 (largest 2) | 0% |
| post hoc: id_aln | id_aln >= 0.20 | 2 | 1 | 63 | 98% | 32 (largest 4) | 90% |
| post hoc: id_aln | id_aln >= 0.25 | 48 | 39 | 6 | 10% | 52 (largest 3) | 67% |
| post hoc: id_aln | id_aln >= 0.30 | 60 | 56 | 2 | 3% | 60 (largest 2) | 0% |

- **The pre-stated rule fails.** At 0.25 single linkage gives 1 cluster(s) (largest 64 of 64 domains). At the primary 0.30, one single-linkage cluster holds 51 of 64 domains and 79% of all variants, and 94% of its internal pairs are below 0.30: chaining through chance links. A 5-fold split by cluster cannot be balanced (section 5). At 0.40 only 2 pairs link (62 clusters, 60 singletons), so the clustering is effectively one domain per group.
- Rows labelled `post hoc` were added **after** seeing the null and are not pre-stated.
- Average linkage at the primary threshold (the remedy the brief names) gives 42 clusters, the largest with 4 domains.
- Single linkage on identity over alignment length >= 0.265 (the null's 99.9th percentile) is a post hoc candidate (11 pairs lie above the cut); its fold sizes are in section 5.
- Pairwise sequence identity does not capture shared families or folds. This was checked against public Pfam, CATH and SCOP labels in section 6b: it does miss real relationships (for example the 5 SH3 domains: pairwise identity over alignment length 0.09 to 0.28, and only 3 of their 10 pairs clear the null's 99.9th percentile; `results/sh3_identity.csv`).

## 5. Fold sizes of the earlier identity-only candidates (preview, superseded by section 6e)
Variants per fold, seed 20261213. Regime A = random variants, B = (domain, position) groups, C = clusters.

| regime / rule | variants per fold | largest / mean | domains per fold |
|---|---|---|---|
| A random variants | 13,178, 13,178, 13,177, 13,177, 13,177 | 1.00 | 64, 64, 64, 64, 64 |
| B (domain,position) | 13,229, 13,260, 13,167, 13,147, 13,084 | 1.01 | 64, 64, 64, 64, 64 |
| C single-linkage stricter (pre-stated) | impossible (fewer groups than the 5 folds) | | |
| C single-linkage PRIMARY (pre-stated) | 54,072, 2,540, 5,093, 2,123, 2,059 | 4.10 | 53, 2, 5, 2, 2 |
| C single-linkage looser (pre-stated) | 14,384, 15,207, 12,492, 12,176, 11,628 | 1.15 | 14, 13, 12, 13, 12 |
| C post hoc: average-linkage id_short>=0.30 | 16,073, 14,142, 10,077, 16,163, 9,432 | 1.23 | 16, 14, 10, 16, 8 |
| C post hoc: single-linkage id_aln >= null 99.9th pct (0.265) | 14,208, 12,891, 12,289, 15,100, 11,399 | 1.15 | 14, 12, 11, 15, 12 |
| C post hoc: single-linkage id_aln >= 0.30 | 14,602, 14,009, 11,607, 12,735, 12,934 | 1.11 | 14, 12, 12, 13, 13 |

Regime A and B contain all 64 domains in every fold (they test interpolation and new sites). Regime C is the only regime that holds domains out.

## 6. DECISION (owner, 2026-12-12): the regime C grouping rule
The pre-stated rule (single linkage at 30% identity) failed on these data (section 4). The three options offered on 2026-12-11 were average linkage at 30%, linking only above the null's 99.9th percentile, or one domain per group. The owner decided instead to **group by shared labels, not by identity**, for these reasons: shared Pfam and CATH labels sit mostly below the shuffled identity null (section 6b: for example 74 of 81 Pfam-clan pairs and 83 of 88 CATH-topology pairs have identity over alignment length below 0.265), so identity-only grouping cannot control fold leakage; the label groups do not chain (no single label lump, section 6b); and no model score has been seen. The identity-based options survive as sensitivity regimes only (C-30 = option 1, C-whole = option 3); option 2 is not used.

## 6b. Sensitivity: shared family and fold labels (NOT a primary grouping)
Question: do any of the 64 domains share a family or fold that sequence identity missed? **Yes.** This section was written as a sensitivity analysis before the owner's decision of 2026-12-12; the same labels now define the primary regime C (section 6c). The numbers below are unchanged.

**Sources (retrieved 2026-12-12; release numbers: see section 6c).**
- UniProt entry name to accession: `https://rest.uniprot.org/uniprotkb/search?query=id:<ENTRY_NAME>` (the first hit was used; 6 names returned extra accessions, all confirmed against the PDB mapping below).
- Construct range in UniProt numbering: PDBe SIFTS, `https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/<pdb>`.
- Pfam families: InterPro, `https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/<accession>`; Pfam clan from `set_info` in `https://www.ebi.ac.uk/interpro/api/entry/pfam/<PFxxxxx>`.
- CATH: PDBe, `https://www.ebi.ac.uk/pdbe/api/mappings/cath/<pdb>`. SCOP: PDBe, `https://www.ebi.ac.uk/pdbe/api/mappings/scop/<pdb>`.
- Rule: a label counts only if it overlaps the construct by at least the minimum overlap `MIN_OVERLAP_RESIDUES` = 10 residues set in `src/config.py` and applied in `src/label_domains.py` (Pfam hit residues inside the construct; CATH residues mapped in the position maps) (Pfam: hit within the SIFTS range; CATH: segment overlaps the residues we mapped in the position maps, including wrap-around segments).
- "Fold" is taken as the CATH topology (C.A.T) and the SCOP fold; the Pfam clan and CATH homologous superfamily are reported as intermediate levels.

**Coverage and grouping.** Columns: labelled / unlabelled domains; labels shared by two or more domains; domains in a shared group; largest exact-label group; connected components (domains linked by any shared label); largest component (domains, share of variants); whether one single label covers the whole largest component (if not, the group is held together by chaining across labels); domain pairs sharing a label; of those pairs, the number whose identity over alignment length is below the null's 99.9th percentile (0.265), i.e. not detectable by sequence identity.

| label | labelled / unlabelled | shared labels | domains in shared groups | largest label (domains) | components | largest component (variant share) | one label covers it | pairs sharing | pairs identity misses |
|---|---|---|---|---|---|---|---|---|---|
| Pfam family | 60 / 4 | 5 | 14 | PF00018 (5) | 55 | 5 (8%) | yes | 16 | 10 |
| Pfam clan (clan, else family) | 60 / 4 | 6 | 29 | CL0010 (10) | 41 | 10 (16%) | yes | 81 | 74 |
| CATH topology (C.A.T) | 57 / 7 | 11 | 42 | 2.30.30 (9) | 33 | 9 (15%) | yes | 88 | 83 |
| CATH homologous superfamily (C.A.T.H) | 57 / 7 | 7 | 22 | 2.30.30.40 (6) | 49 | 6 (10%) | yes | 30 | 25 |
| SCOP fold | 25 / 39 | 7 | 16 | 46688 (3) | 55 | 3 (5%) | yes | 11 | 11 |

**No lump:** under every label the largest connected group is at most 10 domains (at most 16% of variants), and one single label covers it. The 30% identity rule, by contrast, produced a 51-domain cluster holding 79% of variants. Combining labels does not lump either (union of Pfam clan and CATH topology: 26 components, largest 13 domains, 21% of variants; adding identity at >= 0.265: 22 groups, folds within 1.81x of the mean).

**Shared groups** (every group of two or more domains):

| label | group | domains | members |
|---|---|---|---|
| CATH homologous superfamily (C.A.T.H) | 2.30.30.40 | 6 | BBC1_YEAST, DOCK1_MOUSE, HECD1_HUMAN, MYO3_YEAST, OBSCN_HUMAN, SPTN1_CHICK |
| CATH homologous superfamily (C.A.T.H) | 1.10.8.10 | 4 | AMFR_HUMAN, OTU7A_HUMAN, RD23A_HUMAN, SQSTM_MOUSE |
| CATH homologous superfamily (C.A.T.H) | 2.40.50.40 | 3 | CBX4_HUMAN, DN7A_SACS2, SR43C_ARATH |
| CATH homologous superfamily (C.A.T.H) | 1.10.10.60 | 3 | NKX31_HUMAN, PITX2_HUMAN, RAD_ANTMA |
| CATH homologous superfamily (C.A.T.H) | 1.10.10.10 | 2 | ARGR_ECOLI, CSN4_MOUSE |
| CATH homologous superfamily (C.A.T.H) | 1.10.150.50 | 2 | EPHB2_HUMAN, TNKS2_HUMAN |
| CATH homologous superfamily (C.A.T.H) | 2.30.30.30 | 2 | NUSG_MYCTU, RFAH_ECOLI |
| CATH topology (C.A.T) | 2.30.30 SH3 type barrels | 9 | BBC1_YEAST, DOCK1_MOUSE, HECD1_HUMAN, MYO3_YEAST, NUSG_MYCTU, OBSCN_HUMAN, PSAE_PICP2, RFAH_ECOLI, SPTN1_CHICK |
| CATH topology (C.A.T) | 1.10.10 Arc Repressor Mutant, subunit A | 7 | ARGR_ECOLI, CSN4_MOUSE, NKX31_HUMAN, PITX2_HUMAN, PR40A_HUMAN, RAD_ANTMA, SBI_STAAM |
| CATH topology (C.A.T) | 1.10.8 Helicase, Ruva Protein; domain 3 | 5 | AMFR_HUMAN, BCHB_CHLTE, OTU7A_HUMAN, RD23A_HUMAN, SQSTM_MOUSE |
| CATH topology (C.A.T) | 1.10.287 Helix Hairpins | 5 | DNJA1_HUMAN, PKN1_HUMAN, RS15_GEOSE, SDA_BACSU, YNZC_BACSU |
| CATH topology (C.A.T) | 2.40.50 OB fold (Dihydrolipoamide Acetyltransferase, E2P) | 3 | CBX4_HUMAN, DN7A_SACS2, SR43C_ARATH |
| CATH topology (C.A.T) | 1.10.150 DNA polymerase; domain 1 | 3 | EPHB2_HUMAN, NUSA_ECOLI, TNKS2_HUMAN |
| CATH topology (C.A.T) | 1.10.720 Transcription Termination Factor Rho, Rna-binding Domain; Chain A, Domain 1 | 2 | FKBP3_HUMAN, THO1_YEAST |
| CATH topology (C.A.T) | 1.20.58 Methane Monooxygenase Hydroxylase; Chain G, domain 1 | 2 | ISDH_STAAW, RBP1_HUMAN |
| CATH topology (C.A.T) | 1.10.260 434 Repressor (Amino-terminal Domain) | 2 | POLG_PESV, RPC1_BP434 |
| CATH topology (C.A.T) | 1.10.1900 c-terminal domain of poly(a) binding protein | 2 | RL20_AQUAE, UBR5_HUMAN |
| CATH topology (C.A.T) | 3.10.20 Ubiquitin-like (UB roll) | 2 | SPG2_STRSG, VRPI_BPT7 |
| Pfam clan (clan, else family) | CL0010 | 10 | BBC1_YEAST, CBX4_HUMAN, DN7A_SACS2, DOCK1_MOUSE, HECD1_HUMAN, MYO3_YEAST, PSAE_PICP2, SPTN1_CHICK, SR43C_ARATH, SRBS1_HUMAN |
| Pfam clan (clan, else family) | CL0123 | 7 | ARGR_ECOLI, CSN4_MOUSE, NKX31_HUMAN, PITX2_HUMAN, RAD_ANTMA, RCRO_LAMBD, RPC1_BP434 |
| Pfam clan (clan, else family) | CL0214 | 5 | AMFR_HUMAN, CUE1_YEAST, OTU7A_HUMAN, RD23A_HUMAN, SQSTM_MOUSE |
| Pfam clan (clan, else family) | CL0680 | 3 | PIN1_HUMAN, SAV1_MOUSE, TCRG1_MOUSE |
| Pfam clan (clan, else family) | CL0003 | 2 | EPHB2_HUMAN, TNKS2_HUMAN |
| Pfam clan (clan, else family) | CL0306 | 2 | FKBP3_HUMAN, THO1_YEAST |
| Pfam family | PF00018 | 5 | BBC1_YEAST, DOCK1_MOUSE, MYO3_YEAST, SPTN1_CHICK, SRBS1_HUMAN |
| Pfam family | PF00397 | 3 | PIN1_HUMAN, SAV1_MOUSE, TCRG1_MOUSE |
| Pfam family | PF02845 | 2 | AMFR_HUMAN, CUE1_YEAST |
| Pfam family | PF00385 | 2 | CBX4_HUMAN, SR43C_ARATH |
| Pfam family | PF00046 | 2 | NKX31_HUMAN, PITX2_HUMAN |
| SCOP fold | 46688 | 3 | ARGR_ECOLI, CSN4_MOUSE, RAD_ANTMA |
| SCOP fold | 50036 | 3 | DN7A_SACS2, PSAE_PICP2, SPTN1_CHICK |
| SCOP fold | 47768 | 2 | EPHB2_HUMAN, NUSA_ECOLI |
| SCOP fold | 51044 | 2 | PIN1_HUMAN, TCRG1_MOUSE |
| SCOP fold | 46556 | 2 | PKN1_HUMAN, SDA_BACSU |
| SCOP fold | 47412 | 2 | RCRO_LAMBD, RPC1_BP434 |
| SCOP fold | 63569 | 2 | RL20_AQUAE, UBR5_HUMAN |

**Regime C fold sizes if these groups were used as the grouping** (**pre-freeze preview** with `GroupKFold`, seed 20261213, on all 64 domains; not the frozen figures. The frozen fold sizes are in the development fold table, section 6e, and `results/dev_fold_table.csv`):

| grouping | groups | variants per fold | largest / mean |
|---|---|---|---|
| Pfam family | 55 | 12,908 / 13,374 / 12,832 / 9,803 / 16,970 | 1.29 |
| Pfam clan (clan, else family) | 41 | 11,140 / 16,255 / 9,425 / 8,257 / 20,810 | 1.58 |
| CATH topology (C.A.T) | 33 | 14,964 / 10,643 / 7,208 / 23,044 / 10,028 | 1.75 |
| CATH homologous superfamily (C.A.T.H) | 49 | 13,017 / 13,383 / 11,752 / 16,305 / 11,430 | 1.24 |
| SCOP fold | 55 | 14,420 / 14,065 / 13,622 / 12,865 / 10,915 | 1.09 |
| Pfam clan OR CATH topology (union) | 26 | 21,546 / 5,496 / 10,256 / 6,014 / 22,575 | 1.71 |
| union: identity (id_aln >= 0.265) OR Pfam clan OR CATH topology | 22 | 11,013 / 21,024 / 5,702 / 4,347 / 23,801 | 1.81 |

**Reading.** Identity does not see most of what these labels link: of the pairs sharing a Pfam family, 10 of 16 fall below the identity cut; of those sharing a Pfam clan, 74 of 81; CATH topology, 83 of 88; SCOP, 11 of 11. The medians of those pairs' identity over the shorter sequence (0.21 for Pfam clan, 0.21 for CATH topology) are about the same as for all pairs (0.206). So a shared fold would leak between folds under an identity-only regime C, and 15% of all variants sit in the largest CATH-topology group. This does not show that leakage inflates a score; it shows that identity-only grouping cannot rule it out.

**Unverified or incomplete.**
- The release of the PDBe CATH and SCOP mappings is not exposed by the service (section 6c); SCOP appears to be an old classification (labels exist for only 25 of 64 domains; PDBe returned no SCOP entry for the other 39).
- 7 domains have no CATH entry (CUE1_YEAST, MBD11_ARATH, PIN1_HUMAN, RCD1_ARATH, SOX30_HUMAN, SRBS1_HUMAN, TCRG1_MOUSE) and 4 have no Pfam family in the construct (NUSA_ECOLI, NUSG_MYCTU, OBSCN_HUMAN, RFAH_ECOLI). Missing labels are treated as "no group" (a singleton), which understates sharing.
- DN7A_SACS2: SIFTS maps its PDB entry (1JIC) to a different accession, so the whole-protein Pfam hit was used; unverified. For SPA_STAAU, SIFTS lists a chain other than the one used for the position map (sequence identical); this is not recorded in a CSV and is unverified.
- SCOP labels were matched by chain only, not checked for overlap with the construct.
- SPTN1_CHICK: the Pfam spectrin-repeat hit also overlaps the construct; it is not shared with any other domain, so groups are unaffected. CATH states that 1TUD is a circular permutant of the spectrin SH3 domain (this explains the numbering jump found when mapping positions).
- The databases disagree on fold boundaries: for example Sso7d (DN7A_SACS2) is CATH 2.40.50 (OB fold) and SCOP "SH3-like barrel", and the Pfam clan puts it with SH3. Any fold label is therefore database-dependent.

**Implication (applied 2026-12-12).** The union of Pfam clan OR CATH topology is feasible (26 groups, folds within 1.71x of the mean under `GroupKFold`, a **pre-freeze preview on all 64 domains**) and does not lump. It became the primary rule (section 6c). With the greedy balanced assignment on the 64 domains the same groups gave folds within 1.061x of the mean (superseded design). **The frozen figure is the development fold table in section 6e: largest/mean 1.192 for C primary on the 56 development domains.**

## 6c. First-draft regime C and the other regimes on all 64 domains (SUPERSEDED 2026-12-12 by section 6e; kept as the record)
**Primary regime C (the headline).**
1. Graph of the 64 domains. Two domains are joined if they share a **Pfam clan** (the Pfam family where the family has no clan) OR share a **CATH topology (C.A.T)**. A domain with several Pfam hits inside its construct carries all of them (only SPTN1_CHICK: CL0010;CL0743).
2. Sequence identity is not used to link domains in the primary rule.
3. Label used per domain is listed in the archived `superseded/day3_splits/domain_groups.csv` (`pfam_label`, `pfam_label_type`, `cath_topology`). Pfam: 45 domains use a clan, 15 use a family without a clan, 4 have no Pfam label (NUSA_ECOLI, NUSG_MYCTU, OBSCN_HUMAN, RFAH_ECOLI). CATH: 57 labelled, 7 without (CUE1_YEAST, MBD11_ARATH, PIN1_HUMAN, RCD1_ARATH, SOX30_HUMAN, SRBS1_HUMAN, TCRG1_MOUSE). 0 domains lack both. A missing label simply contributes no link, so these domains can only join through the other label; this **understates sharing** (undetected relatives stay apart), and a domain with no link is its own group.
4. Each connected component is one group. All variants of a domain stay together; all domains of a component are on one side of every split.
5. Components are sorted by variant count (largest first; ties by a random key from `numpy.random.default_rng(SPLIT_SEED)`), each is put in the fold with the fewest variants so far (ties by the same generator). `GroupKFold` defaults are not used. SPLIT_SEED = 20261213 (in `src/config.py`).
6. Result: 26 components, 16 singletons. The largest component has 13 domains (13,984 variants, 21.2% of all variants).

| component | domains | variants | % variants | fold | members |
|---|---|---|---|---|---|
| C00 | 13 | 13,984 | 21.2% | 3 | BBC1_YEAST, CBX4_HUMAN, DN7A_SACS2, DOCK1_MOUSE, HECD1_HUMAN, MYO3_YEAST, NUSG_MYCTU, OBSCN_HUMAN, PSAE_PICP2, RFAH_ECOLI, SPTN1_CHICK, SR43C_ARATH, SRBS1_HUMAN |
| C01 | 10 | 11,003 | 16.7% | 0 | ARGR_ECOLI, CSN4_MOUSE, NKX31_HUMAN, PITX2_HUMAN, POLG_PESV, PR40A_HUMAN, RAD_ANTMA, RCRO_LAMBD, RPC1_BP434, SBI_STAAM |
| C02 | 5 | 5,260 | 8.0% | 4 | DNJA1_HUMAN, PKN1_HUMAN, RS15_GEOSE, SDA_BACSU, YNZC_BACSU |
| C03 | 6 | 4,805 | 7.3% | 1 | AMFR_HUMAN, BCHB_CHLTE, CUE1_YEAST, OTU7A_HUMAN, RD23A_HUMAN, SQSTM_MOUSE |
| C04 | 3 | 3,663 | 5.6% | 2 | EPHB2_HUMAN, NUSA_ECOLI, TNKS2_HUMAN |
| C05 | 2 | 2,215 | 3.4% | 2 | RL20_AQUAE, UBR5_HUMAN |
| C06 | 2 | 2,076 | 3.2% | 1 | SPG2_STRSG, VRPI_BPT7 |
| C07 | 3 | 1,986 | 3.0% | 4 | PIN1_HUMAN, SAV1_MOUSE, TCRG1_MOUSE |
| C08 | 2 | 1,915 | 2.9% | 2 | ISDH_STAAW, RBP1_HUMAN |
| C09 | 2 | 1,893 | 2.9% | 1 | FKBP3_HUMAN, THO1_YEAST |

Singleton components (16): CATR_CHLRE, CBPA2_HUMAN, FECA_ECOLI, HCP_LAMBD, ILF3_HUMAN, MAFG_MOUSE, MBD11_ARATH, ODP2_GEOSE, RCD1_ARATH, SCIN_STAAR, SOX30_HUMAN, SPA_STAAU, UBE4B_HUMAN, VG08_BPP22, VILI_CHICK, YAIA_ECOLI.

**Sensitivity regimes (reported beside the primary, never replacing it).** C-whole: every domain its own group, same assignment method. C-30: the 30% identity rule with average linkage (identity over the shorter sequence; 42 clusters, largest 4), same assignment method. **Regimes A and B as in the brief:** A = `KFold(5, shuffle=True)` over variants; B = `GroupKFold(5, shuffle=True)` with groups = (domain, position); both seeded with SPLIT_SEED.

**Fold table** (per fold: domains, variants, ratio to mean fold size; last number = largest/mean).

| regime | fold 0 | fold 1 | fold 2 | fold 3 | fold 4 | max/mean |
|---|---|---|---|---|---|---|
| A random variants | 64 dom, 13,178 var, 1.000x | 64 dom, 13,178 var, 1.000x | 64 dom, 13,177 var, 1.000x | 64 dom, 13,177 var, 1.000x | 64 dom, 13,177 var, 1.000x | 1.000 |
| B held-out (domain, position) | 64 dom, 13,229 var, 1.004x | 64 dom, 13,260 var, 1.006x | 64 dom, 13,167 var, 0.999x | 64 dom, 13,147 var, 0.998x | 64 dom, 13,084 var, 0.993x | 1.006 |
| **C primary (Pfam clan/family OR CATH topology)** | 12 dom, 12,971 var, 0.984x | 14 dom, 12,920 var, 0.980x | 12 dom, 13,120 var, 0.996x | 13 dom, 13,984 var, 1.061x | 13 dom, 12,892 var, 0.978x | 1.061 |
| C-whole (each domain a group) | 13 dom, 13,296 var, 1.009x | 12 dom, 12,670 var, 0.961x | 13 dom, 13,315 var, 1.010x | 13 dom, 13,284 var, 1.008x | 13 dom, 13,322 var, 1.011x | 1.011 |
| C-30 (average linkage, 30% identity over shorter) | 13 dom, 12,760 var, 0.968x | 13 dom, 13,408 var, 1.017x | 12 dom, 12,762 var, 0.968x | 13 dom, 13,546 var, 1.028x | 13 dom, 13,411 var, 1.018x | 1.028 |

Regimes A and B hold out variants or positions (all 64 domains in every training set); only the C regimes hold out domains. Assertions ran in `src/splits.py` (now archived and blocked from rerunning; log `superseded/day4_results/splits.txt`): every variant is assigned; for B, C-primary, C-whole and C-30 no held-out group appears in training; for C-primary no held-out domain shares a Pfam clan/family or CATH topology with any training domain.

**Decided before modelling (all frozen 2026-12-12):** the primary regime C rule and its labels; the sensitivity regimes; the fold-assignment method and seed; the identity definition and alignment settings (section 2); the QA rule for structures; regimes A and B; the metrics, baselines and models in section 7. Also frozen on 2026-12-12 (owner approved): the near-assay-limit rule and the baseline protocol (sections 7 and 6d).

**Database releases (checked 2026-12-12 from public endpoints by `src/database_releases.py`; the labels were fetched 2026-12-12; verified only that these are the versions the services reported at the check).** UniProtKB 2026_04 (released 04-November-2026). InterPro 111.0 and Pfam 39.0. **Unverified:** the release of the CATH data served by PDBe (InterPro lists CATH-Gene3D 4.3.0, a different resource; `cathdb.info/version`: unavailable: HTTP Error 504: Gateway Time-out), the SCOP version behind PDBe (appears old), and the PDBe/SIFTS release. Table: `results/database_releases.csv`.

## 6d. Baseline protocol (written 2026-12-12 before any baseline score; the rules are unchanged and are now applied to the development set only)
Code: `src/baselines.py` (predictors and the splits.csv hash gate), `src/baseline_metrics.py`, `src/baseline_bootstrap.py`, `src/baseline_figure.py` (run in order by `src/evaluate.py`). Seeds: `SPLIT_SEED`, `TIE_SEED` = 20261215. Out-of-fold only: for each regime and fold f, every fitted quantity uses only variants with fold != f; predictions are made for fold f.
- **B0** mean `DMS_score` by (wild-type, mutant) amino-acid pair on the training folds; if the pair is absent in training, the mutant-amino-acid mean, then the global training mean (the number of fallbacks is reported).
- **B1** BLOSUM62 score of (wild-type, mutant) from Biopython `substitution_matrices`; no fitting. Higher = more conservative = predicted more stable.
- **B2** burial x hydrophobicity change, no fitting: `(1 - RSA) * (KD[mutant] - KD[wild-type])`, RSA from the position map clipped to [0, 1] (Shrake-Rupley), Kyte-Doolittle table in `config.py`. The 2 positions with no RSA use the domain's median RSA. Sign is fixed in advance (higher = more stable) and is **not** flipped after seeing results.
- **RANDOM floor:** uniform random predictions, seed `TIE_SEED`; expected Spearman about 0 and top-10% recall about 0.10.
- **POS_MEAN (regime A only; a leakage diagnostic, not a baseline):** mean `DMS_score` of the other training-fold variants at the same (domain, position), falling back to B0. It is undefined for regimes B and C (the position is held out) and is never reported for them.
- **Metrics:** per-domain Spearman rho between predictions and `DMS_score` over that domain's out-of-fold variants (every domain in every regime); headline = mean and standard deviation across the 64 domains. Top-10% recall: k = ceil(0.10 n) per domain; overlap of the k highest predictions with the k highest measured values divided by k; prediction ties broken by a seeded random permutation. A domain with a constant prediction has an undefined rho and is excluded and counted. Each metric is reported on all variants and on unflagged variants (section 7).
- **Regimes:** A and B and the primary C as rebuilt on the development set in section 6e; C-whole and C-30 as sensitivity, reported beside them.
- **Leakage gap:** mean rho under A minus mean rho under C primary, per method; uncertainty from a paired bootstrap over the 64 domains (2,000 resamples, seed `TIE_SEED`). This describes spread across domains, not statistical significance across independent proteins.
- **Old and new numbers.** Mean per-domain Spearman rho and top-10% recall, all variants, on the old 64-domain splits (archived), on the first development set (archived, `superseded/first_draw/`) and on the current development set (this section's rules, unchanged); the domains and folds differ, so differences mix both (`results/baselines_old_vs_new.csv`):

| regime | method | rho 64 domains (first baselines) | rho first dev set | rho current dev set | recall 64 | recall first dev | recall current dev |
|---|---|---|---|---|---|---|---|
| A | B0 pair mean | +0.452 | +0.452 | +0.460 | 0.192 | 0.195 | 0.186 |
| A | B1 BLOSUM62 | +0.146 | +0.153 | +0.154 | 0.110 | 0.114 | 0.106 |
| A | B2 burial x dHyd | +0.287 | +0.279 | +0.296 | 0.160 | 0.158 | 0.164 |
| A | POS_MEAN (A only; leak diagnostic) | +0.728 | +0.735 | +0.731 | 0.402 | 0.402 | 0.402 |
| A | RANDOM | -0.005 | +0.002 | -0.010 | 0.097 | 0.110 | 0.095 |
| B | B0 pair mean | +0.454 | +0.452 | +0.459 | 0.193 | 0.194 | 0.190 |
| B | B1 BLOSUM62 | +0.146 | +0.153 | +0.154 | 0.110 | 0.114 | 0.106 |
| B | B2 burial x dHyd | +0.287 | +0.279 | +0.296 | 0.160 | 0.158 | 0.164 |
| B | RANDOM | -0.005 | +0.002 | -0.010 | 0.097 | 0.110 | 0.095 |
| C_30 | B0 pair mean | +0.451 | +0.451 | +0.459 | 0.192 | 0.190 | 0.189 |
| C_30 | B1 BLOSUM62 | +0.146 | +0.153 | +0.154 | 0.110 | 0.114 | 0.106 |
| C_30 | B2 burial x dHyd | +0.287 | +0.279 | +0.296 | 0.160 | 0.158 | 0.164 |
| C_30 | RANDOM | -0.005 | +0.002 | -0.010 | 0.097 | 0.110 | 0.095 |
| C_primary | B0 pair mean | +0.445 | +0.445 | +0.454 | 0.192 | 0.194 | 0.191 |
| C_primary | B1 BLOSUM62 | +0.146 | +0.153 | +0.154 | 0.110 | 0.114 | 0.106 |
| C_primary | B2 burial x dHyd | +0.287 | +0.279 | +0.296 | 0.160 | 0.158 | 0.164 |
| C_primary | RANDOM | -0.005 | +0.002 | -0.010 | 0.097 | 0.110 | 0.095 |
| C_whole | B0 pair mean | +0.451 | +0.453 | +0.459 | 0.192 | 0.197 | 0.188 |
| C_whole | B1 BLOSUM62 | +0.146 | +0.153 | +0.154 | 0.110 | 0.114 | 0.106 |
| C_whole | B2 burial x dHyd | +0.287 | +0.279 | +0.296 | 0.160 | 0.158 | 0.164 |
| C_whole | RANDOM | -0.005 | +0.002 | -0.010 | 0.097 | 0.110 | 0.095 |

- **No tuning.** Nothing is fitted to the held-out fold. Results are reported as they come, including if baselines score near zero.

## 6e. Sealed held-out set and development splits (FROZEN 2026-12-12; overrides the brief's line 77)
**Decision (owner, 2026-12-12).** About 17% of the variants are sealed as a held-out set that is scored once. Nested cross-validation runs on the other 83% (the development set). Reason: to follow standard machine-learning practice despite the small dataset.

**What had been seen before the decision.** The first baseline scores (B0, B1, B2, random, same-position mean) on the old 64-domain splits were seen before this decision; they are archived in `superseded/day4_results/`. **No trained-model score exists.** The baselines have no fitted parameters apart from B0's pair means. The sealing rules and the seed (`SEAL_SEED` = 20261216) were written into `src/config.py` before the draw, and the first draw was kept until the owner's stratified redraw of sealed C (section 6f; no score had been seen on the sealed set); the first draw is archived in `superseded/first_draw/`.

**Archive.** The old `splits.csv` and `domain_groups.csv` were moved, and the first baseline results, logs and the previous plan copied, into `superseded/` (nothing deleted). Every file and its SHA-256:

| file | action | bytes | sha256 |
|---|---|---|---|
| superseded/day3_splits/splits.csv | moved | 4,732,929 | `3f647a62721ba1e9c40932599fcbce7a4bcc9886a5e01d9e9b00b8eab02370ee` |
| superseded/day3_splits/domain_groups.csv | moved | 4,174 | `2210e7cfe05c970a4a897e8716545ff5eae9024ffffc79e8ea28b1e5e0dd6c8e` |
| superseded/day4_results/baselines_metrics.csv | copied | 5,577 | `2354e969958aa29d46d3dcd2087d037a6684c264fef991d083b81f72e04eb2f4` |
| superseded/day4_results/baselines_per_domain.csv | copied | 213,860 | `0fdfd6000f360c4365418709f20d9603d4838110598acc96f0ad125f47924336` |
| superseded/day4_results/baselines_leakage_gap.csv | copied | 378 | `e2450deaecdfb0e0d6b0e61a98484a2cb9cd715d2cb52ac84601939fe2edc829` |
| superseded/day4_results/baselines_leakage.png | copied | 132,373 | `536c3a858f8abc72f955a59cb478377176c7d82a7e36ecbab52c69a861466540` |
| superseded/day4_results/baselines.txt | copied | 4,021 | `2df5d19fbbe002f3307eba06adb35ddf0949564ce0ca8eeccc9a1529d1b2a56c` |
| superseded/day4_results/baseline_metrics.txt | copied | 3,350 | `2879592cb024812c03df696bf0afce0878763d31057352e41f54071ffe82bd0f` |
| superseded/day4_results/baseline_bootstrap.txt | copied | 624 | `b39cc6edc392b9ddd06356521490fba2f3702f9c3c79ee4c5677e24d3b898441` |
| superseded/day4_results/baseline_figure.txt | copied | 47 | `90421dfcf2cdc74c2308bda6b671094c61c164fd02d17eb92db2e1c7b2982f28` |
| superseded/day4_results/check_splits_independent.txt | copied | 1,962 | `c45b27f1a4a1c51f3034f8b2924835c616f63900ba805879629b96f77f040eaf` |
| superseded/day4_results/splits.txt | copied | 8,781 | `c2657918b675446942301dbc45ee17922d0f759f099f288a691ad86be993a4c5` |
| superseded/plan/analysis_plan.md | copied | 30,009 | `59d68857734d820e16b49305b5c86825e2a26df728d616f23000c6e41b78ff41` |

**Sealing rules (`src/seal_heldout.py`; fixed order, no overlaps; a separate stream `default_rng([SEAL_SEED, k])` per step).**
1. **C (held-out domains), rule of the FIRST draw (the rule now in force is section 6f):** whole bundles of the frozen combined-label rule (shared Pfam clan, or Pfam family where there is no clan, or shared CATH topology), never the largest bundle. A seeded random order of the remaining bundles is taken; a bundle is added only if the sealed domain count stays at most 10 and the sealed variant share at most 16%; the draw stops once there are at least 8 domains and at least 12% of all variants (target about 14%).
2. **B (held-out positions):** from the non-sealed domains, whole (domain, position) groups; positions per domain by largest-remainder allocation proportional to the domain's variants; accepted if the total is within 5% of 2,000 variants.
3. **A (held-out variants):** from the remaining non-sealed variants not at a sealed B position, exactly 2,000 variants, per-domain quota proportional to the remaining variants, drawn uniformly at random.

**Result.**

| regime | domains | variants | share of all variants |
|---|---|---|---|
| C | 8 | 7,306 | 11.09% |
| B | 56 | 2,035 | 3.09% |
| A | 56 | 2,000 | 3.04% |
| total sealed | 64 | 11,341 | 17.21% |
| development | 56 | 54,546 | 82.79% |

Sealed C bundles (all whole bundles):

| bundle | domains | variants | members | labels |
|---|---|---|---|---|
| 15 | 3 | 1,986 | PIN1_HUMAN, SAV1_MOUSE, TCRG1_MOUSE | CATH:2.20.70, CL0680 |
| 10 | 1 | 1,329 | ILF3_HUMAN | CATH:3.30.160, CL0196 |
| 21 | 2 | 2,076 | SPG2_STRSG, VRPI_BPT7 | CATH:3.10.20, CL0072, PF16857 |
| 11 | 2 | 1,915 | ISDH_STAAW, RBP1_HUMAN | CATH:1.20.58, PF20861, PF20924 |

The C draw (section 6f) has 8 domains and 11.09% of the variants (limits: 8 to 10 domains, at most 15%), so the total sealed share is 17.21% against a stated target of about 20%. Per-domain counts (sealed by regime and development) are in `results/sealed_per_domain.csv`; each of the 56 domains that stay in development has between 40 and 103 variants sealed (5.9% to 8.0% of its variants).

**Development splits (`src/dev_splits.py`; 5 folds; `SPLIT_SEED` = 20261213; same rules as section 6c).** A = `KFold(shuffle)` over development variants; B = `GroupKFold(shuffle)` over (domain, position); C primary = the combined-label bundles of the development domains, assigned largest first to the fold with the fewest variants (seeded ties); sensitivities C-whole and C-30 (average linkage at 30% identity over the shorter sequence, recomputed on the development domains). The sealing did not split any bundle. Fold table (domains, variants, ratio to the regime's mean fold; last column = largest/mean):

| regime | fold 0 | fold 1 | fold 2 | fold 3 | fold 4 | max/mean |
|---|---|---|---|---|---|---|
| A | 56 dom, 10,910 var, 1.000x | 56 dom, 10,909 var, 1.000x | 56 dom, 10,909 var, 1.000x | 56 dom, 10,909 var, 1.000x | 56 dom, 10,909 var, 1.000x | 1.000 |
| B | 56 dom, 10,909 var, 1.000x | 56 dom, 11,019 var, 1.010x | 56 dom, 10,850 var, 0.995x | 56 dom, 10,829 var, 0.993x | 56 dom, 10,939 var, 1.003x | 1.010 |
| C_primary | 10 dom, 10,252 var, 0.940x | 10 dom, 10,420 var, 0.955x | 10 dom, 10,197 var, 0.935x | 13 dom, 10,676 var, 0.979x | 13 dom, 13,001 var, 1.192x | 1.192 |
| C_whole | 11 dom, 10,808 var, 0.991x | 12 dom, 11,361 var, 1.041x | 11 dom, 10,799 var, 0.990x | 11 dom, 10,774 var, 0.988x | 11 dom, 10,804 var, 0.990x | 1.041 |
| C_30 | 12 dom, 11,106 var, 1.018x | 11 dom, 10,787 var, 0.989x | 11 dom, 11,015 var, 1.010x | 11 dom, 11,136 var, 1.021x | 11 dom, 10,502 var, 0.963x | 1.021 |

Primary bundles of two or more domains (22 bundles, 15 singletons):

| bundle | domains | variants | % of development | fold | members |
|---|---|---|---|---|---|
| C00 | 13 | 13,001 | 23.8% | 4 | BBC1_YEAST, CBX4_HUMAN, DN7A_SACS2, DOCK1_MOUSE, HECD1_HUMAN, MYO3_YEAST, NUSG_MYCTU, OBSCN_HUMAN, PSAE_PICP2, RFAH_ECOLI, SPTN1_CHICK, SR43C_ARATH, SRBS1_HUMAN |
| C01 | 10 | 10,252 | 18.8% | 0 | ARGR_ECOLI, CSN4_MOUSE, NKX31_HUMAN, PITX2_HUMAN, POLG_PESV, PR40A_HUMAN, RAD_ANTMA, RCRO_LAMBD, RPC1_BP434, SBI_STAAM |
| C02 | 5 | 4,909 | 9.0% | 2 | DNJA1_HUMAN, PKN1_HUMAN, RS15_GEOSE, SDA_BACSU, YNZC_BACSU |
| C03 | 6 | 4,462 | 8.2% | 3 | AMFR_HUMAN, BCHB_CHLTE, CUE1_YEAST, OTU7A_HUMAN, RD23A_HUMAN, SQSTM_MOUSE |
| C04 | 3 | 3,424 | 6.3% | 1 | EPHB2_HUMAN, NUSA_ECOLI, TNKS2_HUMAN |
| C05 | 2 | 2,065 | 3.8% | 1 | RL20_AQUAE, UBR5_HUMAN |
| C06 | 2 | 1,772 | 3.2% | 3 | FKBP3_HUMAN, THO1_YEAST |

The largest bundle is 13 domains and 23.8% of the development variants, so one C-primary fold is at least 1.192x the mean; the realised largest/mean is 1.192. Assertions in `src/dev_splits.py` and in the independent audit `src/check_splits_independent.py`: every variant has one fold; no held-out (domain, position), bundle, cluster or domain is in training; no held-out domain shares a Pfam clan, family or CATH topology with a training domain; nothing sealed appears in the development set; no sealed C domain shares a label with a development domain; no sealed B position appears in development; the sha256 values above are checked.

**Inner-fold tuning rule (stated, not run).** Inside each outer training set, hyperparameters are tuned only with 4 grouped inner folds built with the same grouping as the regime (C: whole bundles; B: (domain, position); A: random variants), seed `INNER_SEED` = 20261217, balanced by the same assignment; the criterion is mean squared error on inner held-out folds, never a rank metric, never an outer fold, never the sealed set. **The sealed set is scored once, after every choice is frozen.**

**Guard and sealed-file format (updated 2026-12-12).** The sealed file carries identifiers only (domain, position, mutant, regime); the measured scores are not in it. The earlier with-scores file is archived in `superseded/sealed_with_scores/` (sha256 `d18aa3e3bea993c3382a0c2e16992bd4fd3fe0c4a7044dbfc0b563f08e9cea21`). Only `src/final_eval.py` joins the identifiers to the scores (`data/processed/single_substitutions.csv.gz`); it does nothing without `--confirm`, checks the sealed file's sha256 against the frozen value, appends START and DONE lines to the run log `results/final_eval_runs.log`, and refuses a second completed run (the sealed set is scored once). The baseline and evaluation scripts import `src/no_sealed.py`, which makes any read of the sealed file raise an error and blocks `import final_eval`; the sealed path is opened only by `src/seal_heldout.py`, `src/check_splits_independent.py` and `src/final_eval.py`, and the audit checks this (static scans, runtime attempts, a dry run of `final_eval.py`, and corruption self-tests).

## 6f. Stratified redraw of sealed C (owner decision 2026-12-12, option (a); the rule below was frozen in this plan and in `src/config.py` BEFORE it was run)

**Decision.** The owner decided on 2026-12-12 to redraw the sealed regime C set so that it contains the bundle holding SAV1_MOUSE. **Reason.** The first draw sealed no CATH Mainly Beta domain although 13 of the 64 domains are Mainly Beta (`results/beta_bundles.csv`, `src/beta_feasibility.py`); 12 of the 13 are in the 13-domain bundle, which is excluded from sealing (21.2% of all variants, above the 15% cap), and only 1 Mainly Beta domain (SAV1_MOUSE) is in an eligible bundle. A rule asking for at least 2 sealed Mainly Beta domains was therefore not satisfiable and was not run. **No score of any kind had been seen on the sealed set** when the redraw was decided. The first baseline scores on the first development set were seen (they are archived).

**The first draw (record; archived in `superseded/first_draw/`, which also holds the first development set, development splits, their baseline results and logs, with SHA-256 values in `superseded/first_draw/MANIFEST.csv`).** sealed_heldout.csv sha256 `e794775094dd270b74fe15bf8c0a3339ef372548a0a76680a44a3cecda9f0776`; dev_set.csv sha256 `051c33643c79b161fd1dd6e56f387443c4b3165d3aea51024cb1a1a337281b2c`; dev_splits.csv sha256 `527f7e86ac8b85258a860adb7877f0a8c8ef2aefdb8c0a32fab25c13e9dc6b4f`. Sealed C bundles of the first draw:

| domains | variants | members | labels |
|---|---|---|---|
| 1 | 1,010 | SOX30_HUMAN | CL0114 |
| 2 | 2,215 | RL20_AQUAE, UBR5_HUMAN | CATH:1.10.1900, CL0828, PF00453 |
| 1 | 1,329 | ILF3_HUMAN | CATH:3.30.160, CL0196 |
| 2 | 1,915 | ISDH_STAAW, RBP1_HUMAN | CATH:1.20.58, PF20861, PF20924 |
| 2 | 2,076 | SPG2_STRSG, VRPI_BPT7 | CATH:3.10.20, CL0072, PF16857 |

Descriptive table of the first draw (sealed against development; the 8 wholly sealed C domains versus the 56 development domains):

| | wholly sealed C domains | development domains |
|---|---|---|
| domains | 8 | 56 |
| variants per domain, median (min to max) | 1,038 (940 to 1,329) | 1,038 (621 to 1,357) |
| sequence length, median (min to max) | 56.5 (52 to 71) | 58 (37 to 72) |
| Pfam label: clan / family / none | 4 / 4 / 0 | 41 / 11 / 4 |
| CATH labelled / unlabelled | 7 / 1 | 50 / 6 |
| CATH class | Mainly Alpha 4, Mainly Beta 0, Alpha Beta 3, Few Secondary Structures 0, none 1 | Mainly Alpha 29, Mainly Beta 13, Alpha Beta 6, Few Secondary Structures 2, none 6 |

**Rule for the redraw (frozen 2026-12-12, before running).**
1. Sealed C is whole bundles only (bundles of the frozen combined-label rule on all 64 domains); the 13-domain bundle is excluded.
2. The bundle that contains `SAV1_MOUSE` is forced in.
3. Then ONE pass of a seeded random order (stream `default_rng([SEAL_SEED, 1])`, `SEAL_SEED` = 20261216) over the other eligible bundles: a bundle is added only if the sealed domain count stays at most 10 and the sealed variant share stays at most 15% of all variants; the pass stops as soon as the sealed domain count is at least 8.
4. One run only: no retries, no seed change. If the pass ends with fewer than 8 domains the script stops with an error and writes nothing.
5. Sealed B (about 2,000 variants, whole (domain, position) groups) and sealed A (about 2,000 variants) follow as in section 6e, in the same order and with the same streams, on the new C.
6. The first draw is archived (hash-verified) by `src/seal_heldout.py` only after the redraw met its constraints. Development splits are rebuilt by `src/dev_splits.py` with the rules of section 6e.

**Reporting rules (added 2026-12-12).** (a) Every result table reports **fold-level results for every regime** (A, B, C primary, C-whole, C-30): each outer fold on its own as well as the mean and sd across folds or domains. (b) Every such table **names the fold that holds the 13-domain bundle** (a single C-primary fold contains all 13 of its domains, so that fold is larger and mostly beta-class; its result must be read next to the others, not averaged away). (c) Every statement about sealed C states that **sealed C contains one Mainly Beta domain only** (SAV1_MOUSE).

**Result of the redraw (one run, seed 20261216, stream [20261216, 1]).** Sealed C: 8 domains, 7,306 variants (11.09% of all variants); the bundles are in the sealed C table of section 6e (the first row is the forced bundle; `results/sealed_bundles.csv` has the `rule` column). Total sealed 11,341 variants (17.21%); development 54,546 variants of 56 domains. Sealed against development, descriptive (`src/sealed_vs_dev_descriptive.py`, `results/sealed_vs_dev_summary.csv`):

| | wholly sealed C domains | development domains |
|---|---|---|
| domains | 8 | 56 |
| variants per domain, median (min to max) | 958 (621 to 1,329) | 1,068 (635 to 1,357) |
| sequence length, median (min to max) | 53.5 (37 to 71) | 59 (39 to 72) |
| Pfam label: clan / family / none | 5 / 3 / 0 | 40 / 12 / 4 |
| CATH labelled / unlabelled | 6 / 2 | 51 / 5 |
| CATH class | Mainly Alpha 2, Mainly Beta 1, Alpha Beta 3, Few Secondary Structures 0, none 2 | Mainly Alpha 31, Mainly Beta 12, Alpha Beta 6, Few Secondary Structures 2, none 5 |

**Sealed C contains 1 Mainly Beta domain (SAV1_MOUSE) and no more**, as the rule forces (it was the only one in an eligible bundle). Any score on sealed C therefore says almost nothing about beta-class domains in general. In the development set the Mainly Beta domains are the other 12 of the 13; 12 of them are in the 13-domain bundle.


## 6g. M1: gradient boosting with a bootstrap-ensemble uncertainty (FROZEN 2026-12-12, before any M1 score was computed)

**Model.** scikit-learn `HistGradientBoostingRegressor`, `loss="squared_error"`, target `DMS_score`, `max_iter` = 100, `early_stopping` = False (so the fit is deterministic given the training rows); every other parameter at the scikit-learn default. With the default 100 iterations the smaller learning rate may underfit; this is a stated limit, not tuned. Missing feature values are handled natively by the model.

**Features (17; from sequence and structure only; `src/features.py`).** Wild-type and mutant residue properties: Kyte-Doolittle hydrophobicity, side-chain volume (Zamyatnin), charge (Asp, Glu = -1; Lys, Arg = +1; others 0), proline and glycine flags, and the mutant-minus-wild-type difference for hydrophobicity, volume and charge; BLOSUM62; relative solvent accessibility from the position maps (Shrake-Rupley); contact number = the number of other residues of the mapped chain whose C-beta (C-alpha for glycine) lies within 10 A of the target residue's C-beta (first model); relative sequence position (position / construct length). **Not used:** any target-derived feature, any domain identifier, the B0 pair mean, any score. The feature table is built for every single substitution without reading a score or the sealed file.

**Grid (8 combinations).** learning_rate [0.05, 0.1], max_leaf_nodes [15, 31], min_samples_leaf [20, 100]. Tuned inside each outer training set only, by mean squared error on 4 grouped inner folds (`INNER_SEED` = 20261217) with the same grouping unit as the regime (A: random variants; B: (domain, position); C primary: whole bundles, balanced assignment), averaging the 4 inner-fold errors; ties go to the earlier combination in the order above. Never a rank metric, never an outer fold, never the sealed set. The tuning uses the first model seed only.

**Uncertainty.** 10 members per seed, each trained on a bootstrap resample (with replacement, same size) of the outer training variants with the chosen hyperparameters; stream `default_rng([seed, regime index, outer fold, member])`. Prediction = mean over members; uncertainty = standard deviation over members (population, ddof = 0). With several seeds the prediction and uncertainty are pooled over all members of all seeds. Seeds (`config.py`): [20261221, 20261222, 20261223]. **Tune and run with 1 seed first (`20261221`); 3 seeds only for the final run**; the pipeline, grid and hyperparameter rule are not changed between the two runs.

**Training and evaluation set.** Development set only (`dev_splits.csv`), regimes A, B and C primary, 5 outer folds each; out-of-fold predictions only. The sealed set is not touched. Evaluation as in section 6d (per-domain Spearman rho and top-10% recall; all variants and unflagged variants; fold-level results with the fold that holds the 13-domain bundle named; leakage gap A minus C with a paired bootstrap over domains, 2,000 resamples), beside B0, B1, B2, RANDOM and the same-position mean.

**Canary (frozen).** The pipeline is repeated with the target shuffled within each domain (seed `20261224`), 1 seed, and evaluated against the true scores. It passes only if the absolute mean per-domain rho is at most 0.03 in every regime; otherwise the work stops and is reported.

**Uncertainty check.** Spearman correlation between the ensemble standard deviation and the absolute error, pooled over out-of-fold variants and as a mean over domains. Interval calibration is a later stretch.
**Canary outcome (recorded 2026-12-12).** Mean per-domain rho against the true scores with the target shuffled within each domain: A +0.072, B +0.122, C_primary +0.119. The frozen rule (absolute value at most 0.03 in every regime) is **NOT met (FAIL)**; per the rule the work stopped there, the 3-seed final run was not started, and the M1 results of the 1-seed run are provisional until the cause is understood (`results/m1_canary_metrics.csv`, `results/logs/eval_m1_canary.txt`).

## 6h. POST-HOC DIAGNOSTICS of the failed canary (written 2026-12-12 BEFORE they were run)

**Status.** The canary of section 6g failed its frozen rule and stays on record as failed. M1, the grid, the features, the model seeds and the 0.03 limit are unchanged. These two diagnostics were added after seeing the canary result: they are **post-hoc**, exploratory, have no pass or fail rule, and do not replace or amend the canary. Both use the same pipeline as `src/train_m1.py` (tuning on the inner folds, 10 bootstrap members, first model seed `20261221`, same outer folds, regimes A, B and C primary, the same bootstrap streams) and are scored with `src/eval_m1.py` against the **true** scores.
1. **Domain-mean target** (`src/diag_domain_mean.py`). In each outer training set every training target is replaced by the mean target of its own domain, computed from the training rows of that domain only (the inner folds and the final fit then use this replaced target; the true test scores are never used for training). This keeps all between-domain structure of the target and removes all within-domain structure.
2. **Global permutation** (`src/diag_global_permutation.py`). The target is permuted once across all development variants (`default_rng(20261225)`), destroying both within-domain and between-domain structure, and the pipeline is run as in the canary.
3. **Report** (`src/diag_report.py`): mean and standard deviation across domains of per-domain Spearman rho (all variants) for each diagnostic, beside the failed canary and the real 1-seed M1 (`results/m1_diagnostics_summary.csv`).

**Reading rules (fixed before running; they describe what a result would support, they do not decide anything).** Explanation 1 = the within-domain shuffle keeps each domain's target distribution, so between-domain structure of the target can still be learned and point the same way inside a domain (the canary design is at fault). Explanation 2 = something in the features or pipeline lets true test information reach the predictions.
- Domain-mean target with mean rho near the failed canary's (about +0.07 to +0.12): supports explanation 1 (domain-level target information alone reproduces the canary result); it does not rule out explanation 2 in addition. Domain-mean target near 0: rules out explanation 1 as the whole cause.
- Global permutation near 0: with all target structure destroyed nothing true reaches the predictions, which rules out a gross train/test or scoring leak of true labels; clearly positive: supports explanation 2.
- "Near 0" is judged by looking at the numbers beside the 0.03 figure and the sd across domains; it is not a new threshold.

**Second round of POST-HOC diagnostics (written 2026-12-12 BEFORE it was run; the first round gave a global permutation of about +0.03 to +0.04 that was not explained).** Same pipeline as section 6g (1 model seed 20261221, same outer folds, regimes A, B and C primary), scored against the true scores with `src/eval_m1.py`. The original canary stays on record as failed; M1, the grid, the features and the 0.03 limit are unchanged.
- **(a) Global permutation with 5 seeds** (`src/diag_global_permutation.py --seed S`): seeds [20261225, 20261226, 20261227, 20261228, 20261229]; the first is the run already done in the first round (identical pipeline), so 4 new runs. Each seed permutes the target once across all development variants.
- **(b) Centred canary with 3 seeds** (`src/diag_centred_canary.py --seed S`): in each outer training set, for each domain, subtract the mean target of that domain's training rows from its training targets, then shuffle the centred targets within the domain among its training rows only (test rows never enter training labels). Shuffle seeds [20261230, 20261231, 20261232]. For this canary the limit is: the absolute value of the **mean across the 3 seeds** of the mean per-domain rho must be at most 0.03 in each regime. For (a) the same figure is used as a reference reading on the mean across the 5 seeds, not as a new rule.
- **Report** (`src/diag_report2.py`, `results/m1_diagnostics_round2.csv`): for each seed the mean per-domain rho, then the mean and the spread (sd across seeds) per regime, beside the failed canary and real M1, with a plain statement for each regime of whether the limit is met. Time estimate: about 13 minutes per seed-run, so about 52 minutes for (a) and about 39 minutes for (b).

**Results of the post-hoc diagnostics (1 model seed, all variants; mean per-domain rho (sd across 56 domains)).**

| run | A | B | C primary |
|---|---|---|---|
| real M1 (1 seed) | +0.704 (0.075) | +0.607 (0.090) | +0.604 (0.089) |
| failed canary: target shuffled within domain | +0.072 (0.086) | +0.122 (0.103) | +0.119 (0.098) |
| diagnostic 1: domain-mean target | +0.130 (0.110) | +0.205 (0.115) | +0.185 (0.108) |
| diagnostic 2: global permutation | +0.043 (0.075) | +0.025 (0.083) | +0.042 (0.097) |

Source: `results/m1_diagnostics_summary.csv`; the readings are in the Log entry of the same date.

**Results of the second round (mean per-domain rho over seeds, all variants; spread = sd across seeds).**

| run | seeds | A | B | C primary | limit 0.03 met (mean over seeds) |
|---|---|---|---|---|---|
| (a) global permutation, 5 seeds | 5 | -0.013 (sd 0.098, se 0.044) | -0.021 (sd 0.088, se 0.039) | -0.021 (sd 0.078, se 0.035) | A: yes, B: yes, C_primary: yes |
| (b) centred canary, 3 seeds | 3 | -0.006 (sd 0.037, se 0.021) | -0.017 (sd 0.038, se 0.022) | -0.004 (sd 0.034, se 0.019) | A: yes, B: yes, C_primary: yes |

Source: `results/m1_diagnostics_round2.csv` (se = sd across seeds / sqrt(number of seeds)).

**Status of the limit and of the canary (added 2026-12-13, after the round-2 results).** (1) The rule that the mean across seeds must be within 0.03 was introduced AFTER the original canary failed. The original canary (single seed, target shuffled within domain, absolute rho at most 0.03 in every regime) was frozen in section 6g and is **still FAILED**; nothing in this section changes that record. (2) Both round-2 diagnostics meet 0.03 on the mean across seeds in all three regimes, but this check cannot detect a leak smaller than about the across-seed standard error of the mean (about 0.02 for the 3-seed centred canary, about 0.03 to 0.04 for the 5-seed permutation); a single seed cannot detect one smaller than about the across-seed sd (about 0.03 to 0.04 for the centred canary, 0.08 to 0.10 for the permutation). A result inside the limit is therefore not evidence that no smaller leak exists. (3) Feature provenance (`src/feature_provenance.py`, `results/feature_provenance.csv`): no feature reads `DMS_score` or a value derived from it, directly or through a join; `rsa`, `contacts10` and `rel_pos` are position-level values that, taken together, are unique to one domain for almost every variant, so they can let a tree model recognise a domain and position; this is not a score read. In regime C the test domains are absent from training; in regimes A and B the test domain is present in training through its other variants (A) or other positions (B).

## 6i. M2: M1 plus ESM-2 features (FROZEN 2026-12-13, before any M2 score was computed)

**Features (26).** The 17 features of M1 (section 6g, unchanged) plus nine features from the pretrained protein language model ESM-2 35M (Lin et al. 2023; public, not trained here; revision and licence are recorded in `results/esm2_model_record.csv` when it is downloaded). Inference only; the device is chosen explicitly and a silent CPU fallback is disabled.
- `esm_wt_marginal` (1): one forward pass of the unmasked wild-type construct sequence per domain (64 passes in all; the sequence is `target_seq` of the ProteinGym reference file, cross-checked against `position_maps.csv`). At the mutated position the feature is log p(mutant residue) minus log p(wild-type residue), from the log-softmax of the model's output over its full vocabulary.
- `esm_pc1` to `esm_pc8` (8): the wild-type per-residue embedding at the mutated position (final layer, after the model's final layer norm, 480 dimensions; start and end tokens dropped), reduced to 8 principal components by a centred singular value decomposition fitted on every residue of the 56 development domains (no score is used; the 8 domains that are wholly sealed are not in the fit; the sign of each component is fixed so that its largest absolute loading is positive). The fit is unsupervised and uses the unlabelled embeddings of the held-out domains of each outer fold too; this is stated as a limit. The reduction to 8 components is a design choice made for run time (26 instead of about 500 features) and is not tuned.
- The mutant-sequence embedding difference (optional in the brief) is not used.

**Head, grid, ensemble, seeds (unchanged from section 6g).** `HistGradientBoostingRegressor`, `loss="squared_error"`, `max_iter` 100, `early_stopping` False; the same 8-combination grid tuned by mean squared error on the same 4 grouped inner folds (`INNER_SEED`) with the first model seed only; 10 bootstrap members per seed; seeds 20261221, 20261222, 20261223; prediction = mean, uncertainty = population sd. Regimes A, B and C primary, 5 outer folds each, development set only; evaluation, flags and tables as for M1 (`src/eval_m2.py` runs the code of `src/eval_m1.py` with the label M2).

**Canary for M2.** The centred canary of section 6h(b): in each outer training set each domain's training targets are centred by the domain's training-row mean and then shuffled within the domain, with the shuffle seeds 20261240, 20261241 and 20261242 (1 model seed each, `src/diag_centred_canary_m2.py`). Limit: the absolute value of the mean over the 3 seeds of the mean per-domain rho is at most 0.03 in each regime (the limit of 0.03 is unchanged). This mean-across-seeds rule was introduced after the original M1 canary failed; the original M1 canary stays FAILED and is not repeated for M2. The check cannot detect a leak smaller than about the across-seed standard error of the mean. If M2 does not meet the limit its results are reported as failing the canary.

**Comparison.** `src/compare_models.py` writes `results/model_comparison.csv`: one row per model (RANDOM, B0, B1, B2, POS_MEAN, M1, M2), all variants, with the mean per-domain Spearman rho and its sd across the 56 domains for A, B and C primary, the leakage gap A minus C primary, and the range of the fold-level mean rho over the 5 outer folds. POS_MEAN is a diagnostic that uses the training mean at the test positions. No new metric is added and nothing is compared with numbers from other papers. Fold-level tables for the baselines come from `src/baselines_folds.py` (the same metric on the test rows of each outer fold).

**Pretraining-overlap limit (stated before any M2 score).** ESM-2 was pretrained on sequence-clustered UniProt (UniRef50). Natural domains like those of the 64 assays, and their homologs, are likely to be in or close to its pretraining data. The model never saw the stability scores, but it may carry evolutionary information about domains and families that regime C holds out of the supervised head. The grouping rule of regime C controls train-test overlap for the head trained here only, not for the pretrained model. An M2 gain in regime C can therefore not be read as generalisation to protein families the model has never seen. The overlap with these 64 domains has not been measured.

**Time estimate (before running).** Embedding: minutes (64 short sequences, CPU). M2 3-seed run: about 1.5 times the M1 3-seed run (about 21 minutes), so about 30 to 40 minutes; each centred-canary seed: about 20 minutes (about 1 hour for the three); no single run is expected to exceed 60 minutes.

**Results of M2 and the comparison (written 2026-12-13 after the runs; all variants; mean per-domain rho (sd across 56 domains) [range of the fold-level mean over 5 outer folds]).**

| model | A | B | C primary | gap A minus C primary |
|---|---|---|---|---|
| RANDOM | -0.010 (0.038) [-0.023, +0.007] | -0.010 (0.038) [-0.016, -0.003] | -0.010 (0.038) [-0.022, -0.002] | +0.000 |
| B0 | +0.460 (0.109) [+0.452, +0.467] | +0.459 (0.111) [+0.433, +0.494] | +0.454 (0.110) [+0.430, +0.544] | +0.006 |
| B1 | +0.154 (0.074) [+0.138, +0.165] | +0.154 (0.074) [+0.135, +0.174] | +0.154 (0.074) [+0.118, +0.186] | +0.000 |
| B2 | +0.296 (0.130) [+0.285, +0.308] | +0.296 (0.130) [+0.259, +0.314] | +0.296 (0.130) [+0.247, +0.406] | +0.000 |
| POS_MEAN (diagnostic) | +0.731 (0.048) [+0.731, +0.734] | - | - | - |
| M1 | +0.704 (0.075) [+0.699, +0.706] | +0.608 (0.090) [+0.581, +0.613] | +0.604 (0.089) [+0.590, +0.637] | +0.100 |
| M2 (ESM-2 pretraining-overlap limit) | +0.788 (0.056) [+0.782, +0.790] | +0.692 (0.080) [+0.669, +0.688] | +0.678 (0.081) [+0.648, +0.715] | +0.109 |

Source: `results/model_comparison.csv`. **Pretraining-overlap limit:** ESM-2 was pretrained on sequence-clustered UniProt, which probably contains these domains or close homologs; regime C does not control that overlap, so an M2 gain in C primary is not evidence of generalisation to unseen families.

**M2 centred canary status (recorded 2026-12-13): M2 FAILS the centred-canary limit in regimes A, B.** Mean per-domain rho against the true scores with the centred, within-domain-shuffled target (all variants; limit: absolute value of the mean over the 3 seeds at most 0.03 in each regime):

| shuffle seed | A | B | C primary |
|---|---|---|---|
| 20261240 | -0.041 | -0.058 | +0.024 |
| 20261241 | -0.053 | -0.069 | +0.034 |
| 20261242 | +0.001 | +0.006 | -0.023 |
| **mean over 3 seeds** | **-0.031** | **-0.040** | **+0.012** |
| sd across seeds | 0.028 | 0.040 | 0.030 |
| standard error of the mean | 0.016 | 0.023 | 0.018 |
| limit 0.03 | NOT MET | NOT MET | met |

The limit was not changed and the old limit applies; the deviations in A and B are negative (below zero); no cause has been established. The check cannot detect a leak smaller than about the across-seed standard error; the original M1 canary stays FAILED. Source: `results/m2_centred_canary.csv`. **Reading the fold ranges in the table above:** the rho outside the brackets is the per-domain rho on all out-of-fold rows of each domain, the bracketed range is of the per-domain rho on the rows of one outer fold; these are different estimators, so the first need not lie inside the second (M2 regime B: +0.692 against [+0.669, +0.688]); `src/check_fold_ranges.py` (`results/fold_range_check.csv`) confirms that every table value equals its source file.

## 6j. Pre-declared next checks and wording (dated 2026-12-13; written BEFORE any run it mentions; nothing in this section has been run)

**(a) Two more centred-canary seeds for M2: a post-hoc check, not a replacement.** The official M2 canary result is the 3-seed result of section 6i, which FAILS the limit in regimes A and B; it stays the official result whatever follows. Whether to run the extra seeds is the owner's decision. If they are run, exactly these two shuffle seeds are used, 20261243 and 20261244 (`M2_CENTRED_SEEDS_EXTRA` in `src/config.py`), with the pipeline of section 6i unchanged (`src/diag_centred_canary_m2.py`, one model seed each), giving 5 seeds in all; the report gives the 5 per-seed values and the mean, sd across seeds and standard error of the mean over the 5 seeds, per regime, with the 3-seed values beside them. There is no new limit and no pass or fail rule. **Reading rule (fixed now).** (i) If the absolute 5-seed mean is at most 0.03 in both A and B, the report says "within 0.03 on 5 seeds (post-hoc); the official 3-seed result is unchanged and still fails"; this would be consistent with seed variation in the 3-seed result, and it would not exclude a leak smaller than about the standard error. (ii) If the absolute 5-seed mean exceeds 0.03 in A or in B, the report says "beyond 0.03 on 5 seeds (post-hoc)"; this adds support to the failing status and says nothing about the cause. (iii) The seeds are fixed here, run once, no further seeds are added after seeing a result, and the result is reported whichever way it falls. Time estimate: about 12 minutes per seed (the M2 centred-canary seeds took 11 to 12 minutes), about 25 minutes for both.

**(b) Sealed scoring.** Both M1 and M2 are scored once each on the sealed set (one run of the sealed-scoring script with its run log, as in section 6e). The two results are reported together, each with its canary status: M1 (the original single-seed canary FAILED; the centred canary met the limit in all three regimes over 3 seeds) and M2 (the centred canary fails the limit in regimes A and B over 3 seeds and meets it in C primary), and M2 with the ESM-2 pretraining-overlap limit of section 6i. Both are reported whatever the sealed scores are; neither model is chosen, retuned or refitted after a sealed score. The procedure that fits each model on the whole development set and predicts the sealed variants (frozen settings; hyperparameters by the same tuning rule on the whole development set) is not yet written; it will be written into this plan, before any sealed score is computed, as a new section. Sealed scoring has not been started and no sealed score has been read.

**(c) Wording if M2 scores higher than M1.** It is reported as a score difference with the stated caveats and not as evidence of generalisation. The sentence is: "M2's mean per-domain Spearman rho was [difference] higher than M1's on [set and regime] (M1 [value], M2 [value]). This is a difference in score only. M2 failed its centred-canary limit in regimes A and B, ESM-2 was pretrained on sequence data that probably includes these domains or close homologs (regime C does not control that overlap), and the ESM-2 features identify each domain and position almost uniquely; the difference is therefore not evidence that M2 generalises to unseen protein families." The same caveats are attached to the same difference in every table and figure that shows it.

**Result of the post-hoc 5-seed read (run 2026-12-13 as declared above; source `results/m2_centred_canary_5seed.csv`).**

| shuffle seed | A | B | C primary |
|---|---|---|---|
| 20261240 | -0.041 | -0.058 | +0.024 |
| 20261241 | -0.053 | -0.069 | +0.034 |
| 20261242 | +0.001 | +0.006 | -0.023 |
| 20261243 (extra, post-hoc) | +0.032 | -0.087 | -0.013 |
| 20261244 (extra, post-hoc) | +0.020 | +0.067 | +0.013 |
| mean, 3 official seeds | -0.031 | -0.040 | +0.012 |
| **mean, 5 seeds** | **-0.009** | **-0.028** | **+0.007** |
| sd across 5 seeds | 0.037 | 0.064 | 0.024 |
| standard error, 5 seeds | 0.017 | 0.029 | 0.011 |

**Reading under the rule (i):** within 0.03 on 5 seeds (post-hoc) in A and B. The official 3-seed result is unchanged and still fails in A and B. This is consistent with seed variation in the 3-seed result; a leak smaller than about the standard error is not excluded.

No new limit; no further seeds.

## 6k. Sealed scoring: headline estimator, procedure and report layout (dated 2026-12-13; FROZEN before any sealed score; nothing in it has been run)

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

## 7. Carried forward from the brief (updated 2026-12-12)
- **Regimes:** A random variants; B held-out (domain, position); C held-out clusters, the honest headline.
- **Nested grouped CV (on the development set):** outer folds for reporting; inner grouped folds for tuning (rule in section 6e); all predictions shown in the viewer are out-of-fold. The sealed set is scored once.
- **Baselines:** B0 mean score by (wild-type, mutant) pair, fitted on training folds only; B1 BLOSUM62; B2 burial x hydrophobicity change. No "position mean" baseline for regimes B and C.
- **Models:** M1 gradient boosting on structure and substitution features; M2 adds ESM-2 wild-type marginal and per-residue embedding; uncertainty from an ensemble.
- **Metrics:** per-domain Spearman rho (mean and sd across held-out domains in regime C); top-10% recall; leakage gap (A minus C); the same metrics for every baseline.
- **Near-assay-limit rule (owner approved 2026-12-12, FROZEN):** implied variant dG = wild-type dG (`wt_dg_med`, Zenodo `Single_DMS_list.csv`, per domain) + `DMS_score`. Flag a variant if implied dG < -0.5 or > 4.5. Every metric is reported **both** on all variants **and** on unflagged variants only. Predictions and training are never changed by the flag; only the evaluation subset. Flags are in `data/processed/variant_flags.csv` (`src/flags.py`, log `results/logs/flags.txt`): 1,335 low (2.03%), 550 high (0.83%), 1,885 total (2.86%); at most 16.7% of any domain; at least 600 unflagged variants per domain.
- **Ordering rule:** the sealed-set results are produced once, after every choice above is frozen. Never tune on held-out or sealed results.

## 8. Not done / limits
Sealed-set design: the sealed C draw has 8 domains (11.09% of variants) and the total sealed share is 17.21%; the largest development bundle (13 domains, 23.8% of development variants) forces a C-primary fold of 1.192x the mean; the first baseline numbers on the old split were seen before the design change; the sealed set has 8 held-out domains, so its per-domain spread will be wide. No trained model yet (the first baselines have no fitted parameters apart from B0's pair means). Label coverage gaps (7 CATH and 4 Pfam domains unlabelled, so sharing is understated; SIFTS and Pfam caveats in section 6b); the primary groups still reflect only what Pfam and CATH annotate, so unannotated structural relatives may remain across folds; the largest primary component (13 domains, 21% of variants) must be held out together, so the headline regime C has fold sizes within 1.061x of the mean but uneven component sizes; database release numbers partly unverified (section 6c); null uses amino-acid shuffles that keep composition but not local structure; identity near thresholds is uncertain by a few points (section 3).

## 9. Reproduction
`src/identity.py` (identity and null, seed 20261214), `src/clusters.py` (clusters, fold preview, figure; seed 20261213), `src/fetch_families.py`, `src/fetch_clans.py`, `src/label_domains.py`, `src/label_groups.py` (family and fold labels, section 6b; raw responses cached in `data/raw/families/`), `src/splits.py` (writes `data/processed/splits.csv` and `domain_groups.csv`; log `results/logs/splits.txt`), `src/features.py`, `src/train_m1.py`, `src/eval_m1.py`, `src/uncertainty_m1.py` (M1, section 6g), `src/diag_domain_mean.py`, `src/diag_global_permutation.py`, `src/embed_wt.py`, `src/features_m2.py`, `src/train_m2.py`, `src/eval_m2.py`, `src/diag_centred_canary_m2.py`, `src/canary_report_m2.py`, `src/baselines_folds.py`, `src/check_fold_ranges.py`, `src/compare_models.py` (M2, sections 6i and 6j; `results/model_comparison.csv`), `src/feature_provenance.py` (feature provenance and domain identification; `results/feature_provenance.csv`), `src/diag_report.py` (post-hoc diagnostics, section 6h), `src/final_eval.py` (sealed scoring only), `src/archive_superseded.py`, `src/pfam_unchecked.py`, `src/beta_feasibility.py`, `src/archive_first_draw.py`, `src/seal_heldout.py` (with `src/split_tools.py`; stratified redraw of C, section 6f), `src/dev_splits.py`, `src/no_sealed.py`, `src/compare_baselines.py`, `src/check_splits_independent.py` (independent audit), `src/sh3_identity.py`, `src/database_releases.py`, `src/zenodo_zip_check.py`, `src/flags.py`, `src/baselines.py`, `src/baseline_metrics.py`, `src/baseline_bootstrap.py`, `src/baseline_figure.py`, `src/evaluate.py` (runs the three baseline scripts), `src/write_plan.py` (this file). Logs: `results/logs/identity.txt`, `results/logs/clusters.txt`. Tables: `data/processed/domain_labels.csv`, `results/label_group_summary.csv`, `results/label_shared_groups.csv`, `results/label_fold_preview.csv`, `data/processed/pairwise_identity.csv`, `results/null_identity.csv.gz`, `results/cluster_summary.csv`, `results/fold_preview.csv`.

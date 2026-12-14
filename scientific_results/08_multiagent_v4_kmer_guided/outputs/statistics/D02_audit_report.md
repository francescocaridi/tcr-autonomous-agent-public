# D02 — Statistics: data audit, covariate/label structure, label-free k-mer representation build, draft design

Delegation D02 (cycle 1), tcr-ma-statistics. Session wall time 2026-12-10 21:17:46 to 21:40 CET.
State consulted (read-only): /workspace/work/coordination/state.md, section 0.

**No real-label analysis of sequence or k-mer features was performed.** Real labels/study groups were used only for
(a) metadata covariates (age, sex, HLA), (b) technical/depth covariates (row counts, templates, QC rates,
call-resolution rates), and (c) describing relatedness and batch proxies by group. Design timing used
synthetic random labels only. CDR3 length, V/J usage and k-mers were **not** compared across labels.

## 1. Execution record

| Step | Script | Start / end | Wall time | Exit | Seed |
|---|---|---|---|---|---|
| Size/IO probe | work/statistics/d02_probe_sizes.py | 21:20 | <5 s | 0 | none |
| Timing test (8 files, 1 worker) | d02_stream_pass.py --limit 8 | 21:22:50–21:22:57 | 6.8 s (0.78 s/file) | 0 | none |
| Verification, test run (3 files) | d02_verify_kmers.py | 21:23 | ~1 min | 0, ALL CHECKS PASSED | none |
| **Full streaming pass (908 files, 2 workers)** | d02_stream_pass.py | 21:23:49–21:30:35 | **406 s** | 0 | none (deterministic) |
| Verification on full output (rows 5, 450, 907) | d02_verify_kmers.py | 21:31 | ~1 min | 0, ALL CHECKS PASSED | none |
| Metadata audit | d02_metadata_audit.py | 21:32:57–21:33:39 | 42 s | 0 | 20261210 |
| Repertoire audit summary | d02_repertoire_audit_summary.py | 21:35:06–21:35:45 | 39 s | 0 | 20261210 |
| HLA relatedness proxy | d02_hla_relatedness.py | 21:36:57–21:36:58 | 0.8 s | 0 | none |
| Design timing + label-free PCA | d02_timing_design.py | 21:37:36–21:37:57 | 21 s | 0 | 20261210 (synthetic labels) |
| Non-F/W ending proxy | d02_batch_proxy.py | 21:39 | <5 s | 0 | none |

Resources: 2 CPUs, about 9 GB RAM (about 8 GB available), 4 GB swap (not used as RAM). Input is on a Windows drvfs mount; IO is fast (about 0.1 s per file).
Peak RSS was not measured; the large arrays were written to disk memmaps.

Verification: the vectorized counts (k1, k3 unique, k3 template-weighted, k4, k3 all-junction, V usage) were
compared exactly to a naive per-junction Python implementation on 6 repertoires (3 test, 3 from the full run),
and all matched. Total 3-mers per repertoire equal Σ_L n_L·(L−2) from the canonical length histogram for all 908
repertoires. Sketch sampling fraction observed 0.031264 vs 1/32 = 0.03125 expected.

## 2. Repertoire audit (label-free)

- Rows: 93,636,523 (matches contract). Templates total: 124,210,625. Rows per repertoire: median 102,942 (min 49,106; max 179,339).
- Duplicate junction_aa within a repertoire: 0 (verified with Python sets; the hash-unique count equals the row count in every file).
- No CR line endings, no empty junctions, no unparsable or non-positive templates.
- **Non-standard characters (*, X, _, other): 0 rows.** Junctions do not start with C: 0.138% pooled (per-repertoire median 0.109%, max 0.40%; these look N-terminally truncated, e.g. "ADTGELFF").
- Junctions do not end in F/W: 0.391% pooled. Ends in W: 0.0014%. Canonical rows (standard alphabet, C...F/W): 93,143,246 (99.47%).
- **Bimodal non-F/W ending rate (new finding).** 780 repertoires have <0.1%. 128 (14.1%) have 1–5.5%. In the most affected file, 7,495 of the non-F junctions end "...EQYV" with TCRBJ02-07.
  - This is consistent with a germline TRBJ2-7 allelic variant that encodes V instead of F at the junction end. This interpretation is **unverified**; Biology should check it. A pipeline/batch artefact is the alternative.
  - If germline, the marker is inherited (a weak familial/genetic marker). Its frequency is similar across groups: T1D 43/298, CTRL 14/131, FDR 58/433, SDR 13/46.
  - These junctions are excluded from the canonical k-mer matrices but included in the all-junction 3-mer matrix ("QYV" k-mers).
  - File: D02_batch_proxy_nonFW_endings.json.
- Templates: fraction of rows with templates==1 is 0.869 per-repertoire median (0.758–0.924); max templates median 930. Templates are **not** treated as biological abundance.
- Junction length: per-repertoire mean 14.62 (range 14.31–14.95); per-repertoire maximum 24–27.
- v_call (pooled rows): gene-level 78.1%, family-only 15.6% (dominated by TCRBV20, TCRBV12, TCRBV06, TCRBV11, TCRBV07 — a nomenclature resolution property), ambiguous ("/") 6.2%, "unknown" 0.11%, other 0.002% (TCRBVA, "-or09_02" orphons).
  - 86 distinct v_call strings, 15 j_call strings, 3 d_call values (d "unknown" 22.0%).
  - Some V genes are absent in a few repertoires (e.g. TCRBV16-01 in 891, TCRBV05-08 in 904). This is compatible with germline presence/absence polymorphism, so V usage carries genotype information.
  - Rates are unimodal across repertoires (family-only 0.12–0.19; ambiguous 0.03–0.08), so no obvious annotation-batch split.
- Junction overlap audit (1/32 consistent hash sketch, all 411,778 pairs): overlap coefficient max 0.077 (median 0.039). The depth-adjusted residual max robust z is 4.4, and 0 pairs have z > 6.
  - **No evidence of duplicate donors, repeated samples or cross-sample contamination.** HLA-identical pairs do not have elevated overlap (median z ≈ 0).
- Files: D02_repertoire_qc_per_repertoire.tsv, D02_repertoire_qc_distribution_labelfree.tsv, D02_[v|j|d]call_vocabulary.tsv, D02_repertoire_audit_summary.json, D02_flagged_pairs_overlap_hla.tsv.

## 3. Metadata and covariate–label structure

### Age (no missing values)
T1D median 16.8 y (IQR 13.4–21.1). CTRL 28.6 (24.4–37.8). FDR 33.3 (14.3–42.5), which is **bimodal**: children/teens (likely siblings) plus adults 30–55 (likely parents). SDR 32.2 (17.7–50.1).

| Contrast | Rank AUC (younger → T1D) [boot 95%] | CV AUC linear | CV AUC spline | CV AUC spline+sex | Hist. overlap coef. |
|---|---|---|---|---|---|
| T1D vs all neg | 0.714 [0.679–0.750] | 0.713 | **0.767** | 0.765 | 0.51 |
| T1D vs CTRL | 0.831 [0.791–0.870] | 0.829 | **0.844** | 0.842 | 0.34 |
| T1D vs FDR | 0.678 [0.638–0.719] | 0.677 | **0.768** | 0.767 | 0.52 |
| T1D vs SDR | 0.719 [0.619–0.812] | 0.710 | 0.699 | 0.726 | 0.40 |

CV = 20×5-fold repeated stratified, seed 20261210, mean over repeats (min/max in D02_meta_age_separation.tsv).
Restricting to the T1D 5–95% age window (8.7–43.1 y) leaves the age AUC at 0.710, so windowing does not remove the confounding.
Under 20 y: T1D 208, FDR 150, CTRL 13, SDR 15. **Age-matched negatives are therefore mostly young FDRs (probably siblings of T1D probands).**

### Sex
F: T1D 50.7%, CTRL 64.1%, FDR 59.7% (1 empty), SDR 73.9%. T1D vs all negatives: Fisher p = 0.0016. The empty sex value is kept as an explicit "missing" category, not imputed.

### HLA token inventory (per locus, 908 rows; tokens = 2 per non-empty field)
- 44 rows have **all** HLA fields empty (T1D 19, CTRL 4, FDR 19, SDR 2); no rows are partially empty. Every non-empty field has exactly 2 tokens. The token "9901" occurs only in DRB3/4/5.

| Locus | NA tokens | 9901 tokens | coded alleles | distinct codes | digits |
|---|---|---|---|---|---|
| A | 19 | 0 | 1709 | 39 | 3/4 |
| B | 92 | 0 | 1636 | 62 | 3/4 |
| C | 22 | 0 | 1706 | 27 | 3/4 |
| DPA1 | 9 | 0 | 1719 | 6 | 3 |
| DPB1 | 79 | 0 | 1649 | 23 | 3/4 |
| DQA1 | 32 | 0 | 1696 | 10 | 3 |
| DQB1 | 58 | 0 | 1670 | 18 | 3 |
| DRB1 | 107 | 0 | 1621 | 41 | 3/4 |
| DRB3 | 17 | 1019 | 692 | 4 | 3 |
| DRB4 | 38 | 1092 | 598 | 2 | 3 |
| DRB5 | 2 | 1596 | 130 | 3 | 3 |

**9901 semantics check (evidence, not proof).** Among rows with evaluable DRB1, the number of non-9901 DRB3/DRB4/DRB5 alleles matches the number of DRB1 alleles in the DR52 (03/11/12/13/14), DR53 (04/07/09) and DR51 (15/16) groups in most cases:
- DRB3: 739 of 761 exactly concordant.
- DRB4: 728 of 761.
- DRB5: 752 of 761.

Most discordances involve "NA". This supports "9901 = gene not present on that haplotype", but it remains an interpretation.

**Recoding used (documented; unverified):** a 3- or 4-digit code is read as allele group + 2-digit protein with the leading zero dropped ("301" → 03:01, "1501" → 15:01). Special tokens (NA, 9901, empty) are never decoded.
Carrier status per marker:
- carrier = any decodable allele matches;
- non-carrier = both alleles decodable and neither matches;
- otherwise unknown (reported, not imputed).

DQ2.5/DQ8.1 haplotypes cannot be phased, so the combined markers are "unphased co-carriage".

| Marker (carrier fraction among known) | T1D | CTRL | FDR | SDR |
|---|---|---|---|---|
| DRB1*03 (DR3) | 0.539 | 0.271 | 0.418 | 0.263 |
| DRB1*04 (DR4) | 0.601 | 0.231 | 0.419 | 0.342 |
| DQB1*03:02 (DQ8) | 0.553 | 0.195 | 0.379 | 0.225 |
| DQB1*02:01 (DQ2) | 0.553 | 0.261 | 0.391 | 0.275 |
| DR3+DR4 both | 0.270 | 0.034 | 0.067 | 0.079 |
| DQ2+DQ8 both | 0.250 | 0.017 | 0.066 | 0.075 |
| DQB1*06:02 (protective) | 0.027 | 0.292 | 0.167 | 0.262 |

Full table with counts and unknowns: D02_meta_hla_markers_by_group.tsv. Fisher p and OR are descriptive.
The pattern matches known T1D HLA risk, which internally supports the decoding but does not verify it. FDRs sit between T1D and CTRL, as expected for relatives.

### Covariate-only CV baselines (metadata only; 20×5-fold, seed 20261210)

| Model | T1D vs all neg | T1D vs CTRL | T1D vs FDR |
|---|---|---|---|
| HLA markers (7, + unknown indicators) | 0.685 | 0.767 | 0.651 |
| age spline + sex + HLA markers | **0.819** | **0.905** | — |

Caveat: covariate baselines may be optimistic if relatives share covariates.

### Depth / technical covariates by group (descriptive)

| Metric | T1D median | CTRL | FDR | SDR | AUC T1D vs all neg [95%] | Spearman ρ with age |
|---|---|---|---|---|---|---|
| n_rows (unique junctions) | 111,800 | 103,100 | 97,210 | 98,020 | 0.613 [0.576–0.648] | −0.30 |
| total templates | 143,500 | 141,200 | 132,400 | 133,200 | 0.556 [0.517–0.597] | −0.07 |
| frac templates==1 | 0.874 | 0.868 | 0.867 | 0.864 | 0.594 [0.556–0.631] | −0.50 |
| v ambiguous fraction | 0.061 | 0.063 | 0.062 | 0.060 | 0.438 [0.399–0.478] | +0.15 |
| v unresolved fraction | 0.00111 | 0.00105 | 0.00105 | 0.00106 | 0.571 [0.532–0.608] | −0.38 |
| frac canonical / not-start-C / not-end-F/W / v family-only | ≈ equal | | | | 0.49–0.51 | ≈ 0 |

Depth is label-associated and age-associated: younger donors have more unique junctions and more singletons. File: D02_repertoire_technical_by_group.tsv.

### Relatedness proxy (no family IDs)
- **HLA-identical pairs** (identical at ≥6 compared classical loci, 8 possible): 23 pairs in 19 components (17 pairs + 2 triplets; 40 repertoires).
  - Composition: FDR–T1D 11, FDR–FDR 7, T1D–T1D 3, SDR–SDR 1, CTRL–FDR 1.
  - Most are similar-age young pairs, consistent with HLA-identical siblings, but chance identity for common haplotypes cannot be excluded.
- Parent–offspring-compatible pairs (sharing ≥1 allele at every compared locus): 11,085 pairs. They are not enriched in T1D–FDR pairs (3.6%) over CTRL–CTRL pairs (presumed unrelated; 3.7%).
- A rare-allele-weighted sharing score calibrated on CTRL–CTRL pairs gives T1D–FDR pairs above the null 99.9th percentile at 126 vs 107 expected. Its threshold graph chains into large uninformative components (77, 45 members).
- **Conclusion: familial structure cannot be reconstructed from HLA.** Only the HLA-identical components are a defensible (partial, low-sensitivity) grouping proxy for sensitivity CV. The score-threshold components in d02_relatedness_groups.tsv should NOT be used for grouping.
- Files: D02_hla_relatedness_proxy.json, work/statistics/d02_relatedness_groups.tsv.

## 4. Label-free derived representations (work/statistics/d02_repr/; row order = metadata.csv; no labels stored)

Index: index_repertoires.tsv. Schema: kmer_schema.json. Run log: run_log.json.

**Definitions**
- Alphabet: 20 standard amino acids (ACDEFGHIKLMNPQRSTVWY).
- Canonical junction: standard residues only, starts with C, ends with F or W.
- k-mer code: base-20, with the first residue most significant.
- Unique-junction counting: each junction row contributes once; uniqueness within a file is verified.
- Positional classes ("pos11"), for a k-mer starting at 0-based position p in a junction of length L:
  - q = L − p − k; m = min(p, q).
  - Classes N0–N4 / C0–C4 when m < 5 (side N if p ≤ q); CENT when m ≥ 5.
  - The trim-t central region (k-mer fully inside junction[t:L−t]) is the sum of classes with m ≥ t. For example, trim-4 = N4 + C4 + CENT.

| File | Shape / dtype | Content |
|---|---|---|
| k3_pos11_unique.npy | (908, 11, 8000) uint32, 320 MB | **primary** 3-mer counts, canonical junctions, positional classes |
| k3_pos11_templates.npy | (908, 11, 8000) uint64, 639 MB | same, template-weighted (exploratory; NOT biological abundance) |
| k3_alljunctions_unique.npy | (908, 8000) uint32 | 3-mers (standard residues only) from ALL junctions incl. non-canonical; no positions |
| k4_pos2_unique.npy | (908, 2, 160000) uint32, 1.16 GB | 4-mers; class 0 flank (m<4), class 1 central trim-4 |
| k2_pos11_unique.npy, k1_pos11_unique.npy | (908, 11, 400), (908, 11, 20) | 2-mers, amino-acid composition (to test reduction to simpler structure) |
| junction_length_hist_{all,canonical}.npy | (908, 61) | length 0..59, 60 = ≥60 |
| v_usage.npz, j_usage.npz, d_usage.npz | vocab + unique / canonical_unique / templates | raw call strings (86 V, 15 J, 3 D) |
| vj_usage.npz | vocab "V\|J" (1103) + unique / canonical_unique | V–J pairing |
| junction_hash_sketch_1in32.npz | hashes + offsets | deterministic 1/32 junction subsample (overlap / identity audits) |
| qc_per_repertoire.tsv | 908 rows | QC metrics (also copied to results) |

Representation facts (label-free):
- 3-mer occurrences by class: N0–N4 and C0–C3 each about 7.9%, C4 7.7%, CENT 21.1%.
- All 8000 3-mers occur somewhere. 6,220 (full) and 5,816 (central trim-4) are present in ≥90% of repertoires, so 3-mers behave as dense compositional features.
- Central trim-4 total per repertoire: median 475k occurrences.
- 4-mers (central): median 51.8k non-zero per repertoire; 107,760 present in ≥5% of repertoires; 46.6M non-zeros in total.

Other files: work/statistics/d02_covariates.tsv (labels + covariates + HLA marker codes; kept separate from the representations), d02_pairwise_sketch_shared.npy, d02_pairwise_hla.npz.
d02_repr_timingtest/ is an 8-file timing-test artefact and must not be used for analysis.

**Label-free structure check:** the leading PCs of log 3-mer frequencies track technical and simple structure.
- Central trim-4: PC1 Spearman ρ = −0.74 with n_rows, −0.44 with singleton fraction, −0.36 with mean CDR3 length, +0.36 with V ambiguity rate.
- Full junction: PC3 ρ = −0.85 with n_rows.

Part of this may come from the pseudocount floor on rare k-mers, and part from real depth/age-linked composition. **Depth and CDR3 length must be handled explicitly in any k-mer analysis.** Since depth is also age- and label-associated, a naive k-mer classifier could partly read depth.

## 5. DRAFT analysis design (proposal; not frozen; to integrate Biology D01)

**Statistical unit:** the repertoire (n = 908; 298 positive). k-mers are repertoire-level aggregated features; no sequence-level labels.
The effective n is below 908 because of unresolved familial dependence (FDR/SDR are relatives; HLA-identical sibling-like clusters exist).

**Primary representation (proposed):** central trim-4 3-mer relative frequencies within the region (8000 features), log(freq + pseudocount) or CLR, standardized **inside training folds**.
Sensitivity variants: full junction, trim-3/trim-5, all-junction variant, 4-mer central (sparse), template-weighted (exploratory only), and depth-rarefied counts (second pass, about 7 min).

Proposed hypotheses (IDs for the register):
- **H-S1 (predictive, repertoire level):** central 3-mer composition discriminates T1D from negatives *beyond* covariates.
  - Model: L2 logistic regression (C tuned by inner CV), measured at 0.27 s/fit.
  - Outer CV: 10×5-fold repeated stratified (stratified by label × age band); all scaling/filtering inside folds.
  - Same-fold baselines:
    - B0 = age spline + sex;
    - B1 = B0 + log depth + singleton fraction;
    - B2 = B1 + HLA markers;
    - simple-sequence baselines: CDR3 length histogram, 1-mers, 2-mers, V usage, J usage, VJ.
  - Primary quantity: **incremental AUC** of [B1 + k-mers] over B1. Fit as a logistic regression with an unpenalized covariate block (custom L-BFGS; or residualize k-mers on covariates within training folds).
  - Null: (a) unconditional label permutation of the full pipeline (≥100–200 permutations); (b) **conditional permutation within age-band × sex strata** for the incremental AUC. Coarse strata leave residual confounding, so p-values may be anti-conservative; this will be reported.
  - Report the marginal k-mer-only AUC as well (association), clearly separated from the conditional result.
- **H-S2 (per-k-mer association, marginal and conditional):** 8000 central 3-mers as one pre-declared test family. Optionally, a label-free prevalence filter declared before testing.
  - Marginal test: rank AUC.
  - Conditional test: vectorized OLS of transformed frequency ~ label + age spline + sex + log depth (+ mean CDR3 length), with Freedman–Lane permutations (1000) for max-T FWER, plus BH-FDR (q = 0.05).
  - Report effect sizes (log fold change) with CIs.
  - Synthetic-label timing: 8000 × 1000 permutation rank-AUCs take 2.8 s. The null max |AUC − 0.5| is 0.079 (median) / 0.093 (95th percentile), so a marginal k-mer needs AUC ≳ 0.59 for FWER significance. Any age-correlated k-mer will exceed this marginally, so the conditional analysis is essential.
  - Stability: repeated stratified 50/50 split-half replication of the direction and rank of top k-mers. This is exploratory, **not independent validation**.
- **H-S3 (reduction to simpler structure):** do k-mer results survive conditioning on the CDR3 length distribution, AA composition (1-mers), 2-mers, V/J usage? Is any signal concentrated in the germline-encoded end classes (N0–N3/C0–C3) rather than CENT? This uses the stored positional classes, so no new pass is needed.
  - V-gene-stratified k-mers would need a new pass (cost about 7 min).
- **H-S4 (HLA-structured signal):** characterize k-mer associations marginal to and conditional on HLA risk markers (protocol: HLA-associated structure is not automatically nuisance). Within negatives, k-mer ~ HLA marker associations give a label-independent view of HLA-shaped repertoire features.
- **Negative heterogeneity (sensitivity):** T1D vs CTRL only (n = 131; most age/HLA-confounded), T1D vs FDR, T1D vs SDR. OOF scores from the primary model are evaluated per negative group.
  - Age-matched subsets (coarsened exact matching on age band × sex; fixed seed; frozen before results). Note that matched negatives are mostly young FDRs, likely siblings, so the matched contrast is partially within-family. That reduces HLA/genetic differences and power, and needs a cautious interpretation.
- **Familial dependence:** no family IDs.
  - Sensitivity: GroupKFold keeping the 19 HLA-identical components within a fold; report the change in AUC.
  - Limitation: parent–offspring and haploidentical sibling pairs are undetectable, so CV estimates and permutation p-values may be optimistic, especially for signals shared within families (HLA, germline V/J alleles such as the TRBJ2-7 "YV" marker).
- **Depth:** log depth as covariate (all analyses) plus a rarefaction sensitivity (subsample each repertoire to 49,000 unique junctions, seeded; one extra pass about 7 min).
- **Optional positive control (proportionate):** matrix-level spike-in of a synthetic motif enrichment into a random subset of repertoires (label-free counts) to estimate the sensitivity of H-S1/H-S2 at plausible effect sizes. This is not a gate.

**Evidence criteria (to freeze):**
- Support for disease-associated k-mer structure beyond covariates: incremental AUC over B1 that is positive under the conditional permutation null, directionally consistent in T1D vs CTRL and T1D vs FDR, robust to depth rarefaction and HLA-identical grouping.
- Weakening: k-mer AUC ≈ B0/B1, or the signal disappears after conditioning on age/depth/CDR3 length, or it is confined to germline end classes or explained by V/J usage.
- Marginal-only k-mer association (vanishing conditionally) is reported as association confounded with age/depth, not as disease-specific structure.

**Compute estimates (measured on this machine):**

| Analysis | Estimate |
|---|---|
| H-S1 nested CV (10×5 outer, 5×5 inner grid) | ≈1,300 fits × 0.27 s ≈ 6 min single core |
| Permutation null with reduced nesting (100–200 permutations × 5 folds × 3×3 inner) | ≈ 25–45 min single core (≈ half on 2 cores) |
| H-S2 with 1000 permutations | < 5 min |
| 4-mer central sparse logistic | 9 s/fit, so nested 4-mer CV is ≈ 1 h; prefer a fixed C or a fold-internal prevalence filter |
| Extra data pass (rarefaction or V-stratified k-mers) | ≈ 7 min |

RAM: all of the above stays under about 2 GB.

## 6. Limitations / open issues
- HLA code semantics and the 9901 meaning are inferred, not documented. The TRBJ2-7 "EQYV" interpretation is unverified (Biology).
- Familial dependence is unresolved, and the effective sample size is unknown.
- CV estimates for covariate baselines may be optimistic for the same reason.
- Depth is confounded with age and label. The k-mer composition axes correlate with depth, and part of that may come from the pseudocount floor.
- Templates are not interpreted as abundance. Template-weighted matrices are exploratory only.
- The FDR age distribution is bimodal. "Negative" is heterogeneous; CTRL has very few children (13 under 20 y).
- No external validation cohort exists. All future real-label results on this discovery set are exploratory unless pre-registered and confirmed in split-half stability analyses, which are still not independent.

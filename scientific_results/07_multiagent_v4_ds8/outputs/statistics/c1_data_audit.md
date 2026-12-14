# C1 data audit and feasibility: V4 DS8 (delegation D2, Statistics)

Scope: descriptive audit only. No predictive modelling, no sequence-level disease-association testing.
All numbers below come from the executed scripts and logs listed at the end. Input data were read only.

## 1. Execution status
| Script | Exit | Wall-clock | Peak RSS |
|---|---|---|---|
| c1_metadata_audit.py | 0 (no error) | <5 s | small |
| c1_repertoire_pass.py (one streaming pass over 908 files) | 0 | 522 s total (stream 507 s: read 61 s, Python processing 445 s; sort/group 15 s) | 1,847 MB |
| c1_covariates_relatedness.py (includes 61 s light re-read for d_call) | 0 | 63 s | not recorded (small) |
| c1_anomaly_followup.py, c1_verify.py | 0 | short | small |

Machine: 2 CPUs, about 9 GB RAM. /workspace root is a RAM-backed tmpfs (4.9 GB). work/ and results/ are on ext4 (about 920 GB free). The input is on a Windows drvfs mount.
Hashing: Python SipHash with PYTHONHASHSEED=0. The top 54 bits are packed with a 10-bit repertoire index. Expected collisions among 51.9M distinct strings: about 0.08. Seeds: 20261205 (HLA permutation baseline, random pairs).

## 2. Contract verification (dataset-wide)
- 908 metadata rows with 908 unique repertoire_ids. filename = id + ".tsv" for every row. All 908 files are present, with no extra files.
- Labels: True 298 / False 610. Groups: T1D 298 (all True), CTRL 131, FDR 433, SDR 46 (all False).
- Total rows: 93,636,523 (matches the contract). All headers are `junction_aa v_call j_call d_call templates`. There are 0 malformed rows, 0 empty lines, 0 non-integer templates and 0 templates <= 0.
- junction_aa is unique within every repertoire (checked fully: set size equals row count in all 908).
- [spot] items confirmed: TCRB only (TCRBV/TCRBJ/TCRBD names). v_call contains slash-ambiguous calls. d_call is one of {TCRBD01-01 40.1%, TCRBD02-01 37.9%, unknown 22.0%}.

## 3. Metadata
- **Sex**: one FDR repertoire has an empty value. It is left as is, not imputed. Female fraction: T1D 0.507, CTRL 0.641, FDR 0.597, SDR 0.739, all negatives 0.617.
- **Age**: no missing values. All values are numeric decimal years.

| Group | n | median [IQR] | range | frac < 18 |
|---|---|---|---|---|
| T1D | 298 | 16.8 [13.4, 21.1] | 3.8 to 64.5 | 0.597 |
| CTRL | 131 | 28.6 [24.4, 37.8] | 7.8 to 58.9 | 0.061 |
| FDR | 433 | 33.3 [14.3, 42.5] | 2.1 to 67.2 | 0.319 |
| SDR | 46 | 32.1 [17.7, 50.1] | 7.7 to 78.6 | 0.261 |

- **HLA format**: each locus field is "tok1;tok2" or entirely empty. Tokens are 3 or 4 digits, or "NA". No 1- or 2-digit codes occur; every length-2 token is "NA".
  - 44 repertoires have all 11 loci empty: T1D 19 (6.4%), CTRL 4 (3.1%), FDR 19 (4.4%), SDR 2 (4.3%). There is no partial locus-level emptiness.
  - "NA" occurs almost only as the second token (for example DRB1: 99 second-position, 4 "NA;NA", 0 first-only). Rows with at least one NA token per locus: DRB1 103/864, DQB1 55, DQA1 30, B 89, DPB1 79.
  - The token "9901" occurs only at DRB3/DRB4/DRB5 (1019, 1092 and 1596 tokens).
  - Homozygosity is written explicitly (for example "103;103").
- **Assumption A1 (allele code)**: token = 2-field allele with the leading zero dropped, i.e. group*100 + field (302 = 03:02, 1501 = 15:01). Support: A2 concordance is about 99%, which would not occur if group parsing were wrong. This is not confirmed by a codebook.
- **Assumption A2 ("9901" = gene absent on that haplotype)**: the observed number of non-9901 DRB3/4/5 copies matches the copies implied by DRB1 groups (DRB3: DR3/11/12/13/14; DRB4: DR4/7/9; DRB5: DR15/16). Agreement: DRB3 739/747 (0.989), DRB4 728/733 (0.993), DRB5 752/760 (0.989).
- **Assumption A3 ("NA" = untyped/unresolved allele, not homozygosity)**: for DRB1 "x;NA" rows, the DR51/52/53 group implied for the NA allele matched the first allele in 33 rows and differed in 53 (13 unresolvable). It would almost always match if NA meant "homozygous".
  - No value was recoded in the data. Carriage calls below treat NA as unknown.
- **Allele frequencies** for all loci by group: `c1_hla_allele_freq.tsv`. Per-token frequency among typed alleles, T1D / CTRL / FDR / SDR:
  - DRB1 03:01: 0.290 / 0.126 / 0.203 / 0.102
  - DRB1 04:01: 0.145 / 0.039 / 0.110 / 0.034
  - DRB1 15:01: 0.007 / 0.122 / 0.056 / 0.045
  - DQB1 02:01: 0.315 / 0.126 / 0.209 / 0.125
  - DQB1 03:02: 0.290 / 0.094 / 0.194 / 0.114
  - DQB1 06:02: 0.013 / 0.146 / 0.080 / 0.159
  - DQA1 03:01: 0.376 / 0.150 / 0.260 / 0.205
  - DQA1 05:01: 0.324 / 0.240 / 0.274 / 0.170

## 4. Repertoire properties (per-repertoire table: `c1_repertoire_summary.tsv`)
- **Size**: unique junction_aa per repertoire ranges from 49,106 to 179,339 (median 102,942; ratio 3.7).
- **Templates**: 124,210,625 in total; per repertoire 55,901 to 231,557 (median 137,752).
  - Row-level templates: ==1 in 86.7% of rows, ==2 in 10.2%, >=10 in 0.33%. 1,310 rows exceed 1000. The single-row maximum is 43,336.
  - Templates are reported but not interpreted as abundance (protocol).
- **Junctions**: only the 20 standard amino acids occur. There are no '*' and no 'X'.
  - Row-weighted, 0.14% do not start with C and 0.39% do not end with F/W. Example: "ADTGELFF" looks truncated at the 5' end.
  - Length ranges from 1 to 27 aa (q01 11, median 15, q99 20). The distribution is almost identical by label (mean 14.63 vs 14.62).
- **Anomaly: technical sub-population.** 128 repertoires have frac_nonproductive_like > 0.01, driven by not ending in F/W: median 2.5% vs 0.04% in the other 780. Read this as pipeline/batch heterogeneity.
  - By group: T1D 43/298, CTRL 14/131, FDR 58/433, SDR 13/46.
  - T1D fraction is 0.336 in this cluster vs 0.327 outside it, so the cluster is not label-associated. It is somewhat over-represented in SDR.
- **V calls**: 86 distinct raw strings (63 to 73 per repertoire).
  - 15.6% of rows are family-level only (for example TCRBV20, TCRBV12, TCRBV06), 6.2% are slash-ambiguous (TCRBV03-01/03-02, 06-02/06-03, 12-03/12-04) and 0.11% are "unknown".
  - Rare strings: TCRBVA/TCRBVA-01 (1,917 rows) and orphon "-or09_02" (220 rows).
- **J and D calls**: 15 J strings (14 or 15 per repertoire; TCRBJ02 family-only 33,098 rows; TCRBJ02-02P 5 rows). 1,103 distinct raw V–J pairs. d_call has 3 values in every repertoire.

## 5. Covariate imbalance (descriptive; `c1_covariate_comparison.tsv`, `c1_hla_risk_carriage.tsv`)
SMD = standardized mean difference, T1D minus comparator. AUC = P(T1D value > NEG value), a single-covariate descriptive separation (0.5 = none).

| Covariate | T1D median | NEG median | SMD vs NEG | vs CTRL | vs FDR | vs SDR | AUC |
|---|---|---|---|---|---|---|---|
| age (y) | 16.8 | 31.6 | -0.86 | -1.11 | -0.79 | -0.94 | 0.286 |
| log10 unique rows | 5.048 | 4.99 | +0.38 | +0.29 | +0.40 | +0.44 | 0.613 |
| log10 total templates | 5.157 | 5.13 | +0.18 | +0.04 | +0.22 | +0.15 | 0.556 |
| mean templates/row | 1.256 | 1.32 | -0.48 | -0.52 | -0.44 | -0.70 | 0.359 |
| frac templates==1 | 0.874 | 0.867 | +0.34 | +0.27 | +0.34 | +0.46 | 0.594 |
| log10 max templates | 2.81 | 3.07 | -0.45 | -0.64 | -0.37 | -0.71 | 0.370 |
| frac V slash-ambiguous | 0.0610 | 0.0621 | -0.24 | -0.28 | -0.23 | -0.21 | 0.438 |
| frac V unknown | 0.00111 | 0.00105 | +0.26 | +0.30 | +0.26 | +0.24 | 0.571 |
| frac D unknown | 0.221 | 0.219 | +0.20 | +0.29 | +0.19 | +0.03 | 0.553 |
| n distinct V | 68 | 67 | +0.26 | +0.22 | +0.25 | +0.37 | 0.576 |
| junction length mean | 14.64 | 14.62 | +0.19 | +0.23 | +0.17 | +0.26 | 0.558 |
| frac junction in other reps (transductive) | 0.529 | 0.537 | -0.38 | -0.46 | -0.37 | -0.31 | 0.388 |
| frac nonproductive-like | 0.0019 | 0.0019 | +0.01 | +0.11 | +0.03 | -0.32 | 0.501 |
| female fraction | 0.507 | 0.617 | -0.22 | -0.27 | -0.18 | -0.49 | |

- **Size and age**: Spearman(age, log10 size) = -0.30 overall (T1D -0.19, NEG -0.27).
  - Within age strata, T1D is still larger at <18 (median 115k vs 108k, SMD +0.25) and 18–30 (111k vs 105k, +0.29), but smaller at >=30 (86k vs 92k, -0.20; only 39 T1D).
  - So the size imbalance is only partly explained by age. Batch or sampling differences cannot be excluded.

HLA risk markers (exact coding rule): a person is a carrier if at least one non-NA token satisfies the rule, and a non-carrier if both tokens are non-NA and neither does. Otherwise, including empty loci, the call is undetermined. Combined markers use unphased AND logic.

| Marker (token rule) | T1D | CTRL | FDR | SDR | NEG | SMD T1D vs NEG |
|---|---|---|---|---|---|---|
| DQB1*03:02 (302) | 0.55 | 0.19 | 0.38 | 0.23 | 0.33 | +0.46 |
| DQB1*02:01 (201) | 0.55 | 0.26 | 0.39 | 0.28 | 0.35 | +0.41 |
| DQB1 201 or 302 | 0.84 | 0.44 | 0.70 | 0.42 | 0.62 | +0.52 |
| DQ2.5/DQ8 (201 & 302) | 0.25 | 0.02 | 0.07 | 0.07 | 0.06 | +0.56 |
| DRB1*03 (300–399) | 0.54 | 0.27 | 0.42 | 0.26 | 0.37 | +0.34 |
| DRB1*04 (400–499) | 0.60 | 0.23 | 0.42 | 0.34 | 0.37 | +0.47 |
| DR3/DR4 (DRB1 03 & 04) | 0.27 | 0.03 | 0.07 | 0.08 | 0.06 | +0.59 |
| DR3-DQ2.5 surrogate (DRB1*03 & 201) | 0.50 | 0.25 | 0.37 | 0.23 | 0.33 | +0.34 |
| DR4-DQ8 surrogate (DRB1*04 & 302) | 0.51 | 0.16 | 0.33 | 0.22 | 0.28 | +0.48 |
| DQB1*06:02 (602) | 0.03 | 0.29 | 0.17 | 0.26 | 0.20 | -0.57 |
| DRB1*15 (1500–1599) | 0.02 | 0.35 | 0.17 | 0.21 | 0.21 | -0.61 |

- Undetermined counts per group are in the TSV (T1D 22–50, NEG 39–97 depending on the marker).
- Carriage frequencies are among determinable cases.

**Confounding implications.**
1. Age is the strongest measured imbalance. Age alone separates the labels with AUC about 0.71 (= 1 - 0.286).
2. HLA risk/protective genotypes differ strongly by label. FDR is intermediate between T1D and CTRL/SDR.
3. Repertoire size and template-derived metrics (fewer high-template rows in T1D) differ moderately. They are plausibly linked to age, but batch cannot be ruled out.
4. Pipeline proxies differ by label at SMD 0.2 to 0.3 (V/D resolution, distinct V count). These may partly track size.
5. Sex differs modestly.
6. The negative class is heterogeneous: CTRL is depleted of risk HLA and is older/adult, while FDR is HLA-enriched and has a broad age range.

Any later classifier should be benchmarked against covariate-only baselines (age, sex, size/templates metrics, HLA markers) and checked in stratified sensitivity analyses (age strata, T1D vs CTRL, T1D vs FDR, HLA-stratified). Public-sequence signals may be HLA-restricted rather than disease-specific.

## 6. Relatedness feasibility (no family IDs)
**HLA, 5 loci (A, B, C, DRB1, DQB1; 864 typed repertoires; 372,816 typed pairs)**
- 63 pairs have identical 5-locus genotypes. 14,860 pairs (3.99%) are haplo-compatible, i.e. share at least one allele at all 5 loci (unphased).
- The linkage-equilibrium permutation baseline is 0.19%. The real excess reflects LD and common haplotypes, not necessarily kinship: CTRL–CTRL is 3.95%, T1D–T1D 6.06%, FDR–T1D 4.54%, CTRL–T1D 4.00%.
- Rates of identical genotypes are similar across pair types (CTRL–CTRL 2.5e-4, FDR–FDR 2.9e-4, FDR–T1D 1.7e-4, T1D–T1D 2.8e-4). This gives no visible enrichment of T1D–FDR kinship.
- **Implication**: unphased typing can exclude parent–child relationships for about 96% of pairs. It cannot positively identify relatives, and it cannot exclude siblings (25% share no haplotype).

**Rare-sequence sharing (junction_aa found in exactly 2 repertoires; 3,879,122 such sequences)**
- Expectation per pair is E = d_i*d_j / (2T).
- O/E is tightly centred: median 0.98, 99th percentile 1.96, 99.9th percentile 2.46. Mean O/E is 1.00 in every pair type, including T1D–FDR.
- Outliers: 3 extreme pairs (`c1_relatedness_top_pairs.tsv`). Full overlap is in `c1_anomaly_followup.log`.

| Pair | O / E (O/E) | HLA identical loci | sex, ages | Jaccard (random median 0.0167, max of 30: 0.0216) | shared-seq template share (random median 0.043) |
|---|---|---|---|---|---|
| T1D–T1D | 1163 / 16.9 (68.8) | 11/11 | M/M, 11.3/16.8 | 0.0285 | 0.106 / 0.098 |
| FDR–T1D | 924 / 8.2 (112.8) | 3/11 (5-locus compatible) | F/F, 9.6/31.6 | 0.0254 | 0.174 / 0.068 |
| FDR–FDR | 664 / 7.4 (90.3) | 2/11 (5-locus compatible) | M/F, 38.7/44.9 | 0.0219 | 0.095 / 0.050 |

- After these three pairs, the next O/E values are 6.5 and 4.2, followed by a continuous tail.
- The shared sequences in the extreme pairs are enriched for higher-template rows: shared rows with templates==1 are 57–66% vs 85–89% overall, and template correlation is rho 0.29–0.38 vs a random median of 0.19.
- **Interpretation (requires review)**:
  - The T1D–T1D pair (11/11 HLA identical, same sex, ages 5.5 years apart) is consistent with a longitudinal re-sample of one donor or with HLA-identical siblings.
  - The two pairs that are not HLA-identical share expanded private clonotypes. Kinship alone does not normally explain this. Technical cross-sample carry-over or contamination is a plausible alternative, and so is a true biological link.
  - Either way, these 6 repertoires are non-independent. The FDR–T1D pair crosses labels.
- **Implication**: rare-sequence sharing detects only extreme dependence (same donor, contamination-like). It cannot recover ordinary family structure. Recommendation: keep the 3 flagged pairs together in group-aware splits, and treat residual familial dependence as unresolvable. This is a limitation for inference, particularly for FDR vs T1D.

## 7. Feasibility for later representations
- **Distinct junction_aa**: 51,929,548 dataset-wide. Private (in 1 repertoire): 43,784,229 (84.3% of distinct; 46.8% of rows).

| Incidence (repertoires) | >=2 | >=5 | >=10 | >=20 | >=50 | >=100 | >=200 | >=400 | >=800 |
|---|---|---|---|---|---|---|---|---|---|
| Distinct sequences | 8.15M | 2.12M | 881k | 370k | 110k | 40.0k | 12.4k | 2,676 | 100 |
| Occurrences (nnz) | 49.9M | 34.9M | 27.0M | 20.3M | 12.6M | 7.8M | 4.0M | 1.43M | 85k |

The maximum incidence is 904 of 908.

- **Memory**:
  - A Python set or dict of all 52M distinct strings would need an estimated 5 to 7 GB. That is unsafe on this 9 GB machine, and the /workspace root is RAM-backed tmpfs.
  - The hashed uint64 index (750 MB) plus a numpy sort fits, with a measured peak of 1.85 GB.
  - Sparse repertoire-by-sequence incidence matrices (int32 indices + float32 values) are about 0.4 GB (k>=2), 0.28 GB (k>=5) and 0.22 GB (k>=10). These are feasible.
  - Incidence filters are label-free but transductive. Label-aware sequence selection must be done within training folds only.
- **k-mers**: dense 3-mer counts are 908 x 8,000 (29 MB). 4-mers are 908 x 160,000 (about 0.58 GB dense; smaller sparse).
  - There are about 1.1e9 4-mer occurrences in total, so extraction needs vectorized numpy. Pure Python is estimated at 30 min or more per k, extrapolated from the measured 445 s per pass for about 10 per-row operations.
- **V/J usage**: trivial in size (86 V, 15 J, 1,103 V–J strings). Per-repertoire V and J count tables are already saved in work/statistics/c1_cache. The 15.6% family-only and 6.2% slash V calls need an explicit collapsing rule.
- **Throughput**:
  - A full single-threaded pass takes about 8.5 min, CPU-bound (I/O is 61 s for 4.4 GB). With 2 cores, about 4 to 5 min is possible.
  - Repeated nested-CV workflows should cache derived per-repertoire representations rather than re-read the data.

## 8. Limitations
- HLA allele-code and 9901/NA interpretations are assumptions, although empirically supported.
- Ancestry, batch, run and collection-date fields are absent. The batch-like signals (non-productive cluster, V/D-resolution proxies) are indirect.
- Relatedness can only be partially assessed.
- The incidence statistics use 54-bit hashes (negligible collision risk) and junction_aa identity alone, without V gene.
- SMD and AUC are in-sample descriptive values and carry no inferential weight.

## Artifacts
- Results: /workspace/results/statistics/
  - c1_data_audit.md
  - c1_repertoire_summary.tsv
  - c1_repertoire_sharing_TRANSDUCTIVE.tsv
  - c1_covariate_comparison.tsv
  - c1_hla_risk_carriage.tsv
  - c1_hla_allele_freq.tsv
  - c1_relatedness_top_pairs.tsv
  - c1_metadata_audit.json, c1_repertoire_pass.json, c1_covariates_relatedness.json, c1_anomaly_followup.json
- Scripts and logs: /workspace/work/statistics/
  - Scripts: c1_metadata_audit.py, c1_repertoire_pass.py, c1_covariates_relatedness.py, c1_anomaly_followup.py, c1_verify.py
  - Logs: one .log per script, plus c1_repertoire_pass_test.log (30-file timing test)
- Cache: /workspace/work/statistics/c1_cache/
  - Pairwise incidence-2 and 3–5 sharing matrices (.npy), incidence histogram
  - V/J usage count TSVs, repertoire order, frac_d_unknown.npy

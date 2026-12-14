# D02 — Statistics: data profiling, confounding diagnostics, feasibility, frozen primary design

Agent: tcr-ma-statistics · Delegation D02 · Investigation cycle 1 · Date 2026-12-03
Protocol read: /workspace/protocols/multiagent_pilot_v3_ds8.md (§3–5, §7, V3 execution guidance).
Biology input read: /workspace/results/biology/D01_hypotheses_literature.md.

**Real-label status.** No primary real-label analysis was run, and no label-informed TCR
sequence selection or classifier was fitted. The only label-using computations were:
- descriptive covariate tables by group/label;
- univariate AUCs of covariates, including repertoire QC summaries;
- TCR-free covariate-only CV logistic models;
- stratum cell counts by label;
- batch-proxy tabulation by group.

Section 2.6 lists these in full. All TCR-sequence pipeline timing used **synthetic random labels**.

---

## 1. Environment and hardware

| Item | Value |
|---|---|
| Python | 3.14.4 at `$HOME/tcr_science_v2_env/bin/python`; numpy 2.5.5, scipy 1.18.1, scikit-learn 1.9.1 (all import OK) |
| CPUs | 12 logical (affinity 12) |
| Physical RAM | MemTotal 9.71 GiB (10,183,308 kB); MemAvailable ≈ 8.5 GiB at start; swap 4 GiB (not treated as RAM) |
| Disk | /workspace/work and /workspace/results: 951 GB free. Input /workspace/data/ds8 is on a Windows drvfs mount (C:\) |
| Multiprocessing | Python 3.14's default `forkserver` fails because the sandbox denies AF_UNIX sockets (`PermissionError: [Errno 1]`). An explicit `get_context('fork')` works. No sandbox setting was changed. |

## 2. Data profiling

### 2.1 Streaming pass (`d02_profile_pass.py`; exit 0)
- **Runtime:** 77.9 s wall time, 10 worker processes, 771 s CPU total, worker peak RSS 119 MB.
- **Volume:** 908/908 files read with 0 errors, 4.67 GB, **93,636,523 rows** (matches the contract).
- **File structure:** every header is exactly `junction_aa, v_call, j_call, d_call, templates`, and every row has 5 fields.
- **Uniqueness:** junction_aa is unique within every repertoire. There are 0 within-repertoire duplicate 64-bit hashes, which also shows no hash collisions within repertoires.
- **Values:** no non-standard amino-acid characters; all templates are integers ≥ 1.
- **Canonical junction rule (defined here):** non-empty, only the 20 standard amino acids, starting with C, ending in F or W.

| Profile quantity | Value |
|---|---|
| Rows (unique junctions) per repertoire | min 49,106 · median 102,943 · max 179,339 |
| Total templates per repertoire | min 55,901 · median 137,752 · max 231,557; Spearman with rows 0.88 |
| Median fraction of rows with templates = 1 | 0.869; median per-repertoire max templates 930 |
| Junction length (all rows) | median 15 aa; 1st–99th percentile 11–20; range 1–27 |
| Non-canonical rows | 493,277 (0.53 %); per-repertoire median 0.19 % |
| **Non-canonical bimodality (batch proxy)** | 128 repertoires have 1.6–5.5 % junctions not ending in F/W; all others have ≤ 0.08 %, with a clean gap between. Rate by group: T1D 14.4 %, CTRL 10.7 %, FDR 13.4 %, SDR 28.3 %. T1D vs NEG Fisher OR 1.04, p = 0.84. Unrelated to depth (MWU p = 0.90) or age (p = 0.31). Treated as a probable processing-batch marker. |
| V calls | 86 distinct values. Ambiguous ("/") 6.17 % of rows; family-level only (e.g. `TCRBV20` with 7.0 M rows, `TCRBV12`, `TCRBV06`) 15.6 %; unknown 0.11 %; orphon (`or09_02`) < 0.001 % |
| J calls / D calls | 15 distinct J values (33k rows `TCRBJ02` at family level; 5 rows `TCRBJ02-02P`); d_call "unknown" ≈ 22 % |

Because V annotation is frequently family-level or ambiguous, I key clonotypes on
**junction_aa only**. This is consistent with junction_aa being unique within each file.

### 2.2 Covariates by study group (`d02_metadata_hla.py`; exit 0, 491 s)

| | T1D (298) | CTRL (131) | FDR (433) | SDR (46) |
|---|---|---|---|---|
| Age, median [IQR] (range) | 16.8 [13.4–21.1] (3.8–64.5) | 28.6 [24.4–37.8] (7.8–58.9) | 33.3 [14.3–42.5] (2.1–67.2) | 32.2 [17.7–50.1] (7.7–78.6) |
| Age < 18 | 59.7 % | 6.1 % | 31.9 % | 26.1 % |
| Sex M/F (missing) | 147/151 | 47/84 | 174/258 (1) | 12/34 |
| Rows, median [IQR] | 111,800 [89,070–129,600] | 103,100 [87,020–119,800] | 97,210 [81,040–117,100] | 98,020 [73,850–116,100] |
| Templates sum, median | 143,500 | 141,200 | 132,400 | 133,200 |
| Templates per row, median | 1.256 | 1.349 | 1.315 | 1.351 |
| HLA all fields empty | 19 | 4 | 19 | 2 |
| ≥ 1 "NA" allele | 106 | 56 | 143 | 21 |

FDR ages are bimodal: sibling children and parent adults.

### 2.3 HLA coding verification
- **Format:** every non-empty field has exactly two `;`-separated tokens. Tokens are digits or `NA`; no other tokens occur. 484 empty fields come from exactly the 44 all-empty repertoires, with no partially empty profiles. `NA` allele counts per locus: DRB1 107, B 92, DPB1 79, DQB1 58, DRB4 38, DQA1 32, C 22, A 19, DRB3 17, DPA1 9, DRB5 2.
- **9901 rule.** 9901 never occurs at A, B, C, DPA1, DPB1, DQA1, DQB1 or DRB1. I compared it against DRB1 groups, with the paralogue expected iff: DRB3 for DR3/11/12/13/14, DRB4 for DR4/7/9, DRB5 for DR15/16.
  - 761 genotypes were evaluable; 147 were skipped (44 with no HLA, 103 with an NA at DRB1).
  - **710 match exactly, 33 are consistent once NA is allowed, and 18 mismatch (2.4 %).**
  - Mismatches are mostly a missing expected paralogue (e.g. DR16 without DRB5, DR4/DR7/DR9 without a DRB4 code, DR3/DR13 or DR3/DR14 with only one DRB3). These are compatible with known null or untyped paralogues. A few have an extra code.
  - **Conclusion:** "9901 = paralogous locus absent on that haplotype" is supported dataset-wide. I treat 9901 as structural absence and keep the 18 inconsistent genotypes flagged, not recoded. Risk classes use only DRB1/DQA1/DQB1, so these flags do not affect them.
- **Carriage rules (cis assumed and flagged).** A carriage indicator is undetermined (not imputed) when an NA allele could change it.
  - **DR3-DQ2 markers:** DRB1*03:01 + DQA1*05:01 + DQB1*02:01.
  - **DR4-DQ8 markers:** DRB1*04, excluding 04:03 and 04:06 + DQA1*03 + DQB1*03:02.
  - **Hierarchical class:** DR3/DR4 → DR4-DQ8 → DR3-DQ2 → DQB1*06:02 (no risk markers) → other. Plus "HLA missing" and "undetermined (NA)".
  - **Phase-ambiguity flags:** heterozygous DQB1*03 pair with one DR4 (3 T1D / 30 NEG); heterozygous DQB1*02 pair with one DR3 (6 / 12).
  - **Haplotype-inconsistency flags:** DR4 without DQB1*03:02, i.e. DR4-DQ7-type (16 / 37); DQB1*03:02 without DR4 (1 / 1); DR3 without the full DQ2 markers (0 / 2).

| Carriage (% of determinable) | T1D | CTRL | FDR | SDR | all NEG |
|---|---|---|---|---|---|
| DRB1*03:01 | 53.1 | 26.3 | 41.3 | 23.7 | 36.6 |
| DRB1*04 (risk subtypes) | 58.1 | 23.1 | 41.7 | 34.2 | 37.0 |
| DQB1*02:01 | 55.3 | 26.1 | 39.1 | 27.5 | 35.4 |
| DQB1*03:02 | 55.3 | 19.5 | 37.9 | 22.5 | 32.9 |
| DQB1*06:02 (protective) | 2.7 | 29.2 | 16.7 | 26.2 | 20.1 |
| DR3-DQ2 markers | 48.6 | 24.4 | 36.5 | 21.4 | 32.8 |
| DR4-DQ8 markers | 49.4 | 15.4 | 32.7 | 20.5 | 28.0 |
| Risk stratum counts: DR3/DR4 · DR4-DQ8 · DR3-DQ2 · other · 06:02 · R0 (missing + undetermined) | 56 · 70 · 72 · 48 · 3 · 49 | 1 · 18 · 28 · 45 · 24 · 15 | 18 · 106 · 124 · 99 · 28 · 58 | 3 · 6 · 6 · 17 · 9 · 5 | 22 · 130 · 158 · 161 · 61 · 78 |

FDR are intermediate between T1D and CTRL on every risk marker, as expected for relatives.

### 2.4 Familial / duplicate-donor structure (label-free construction)
- **HLA-identical complete 11-locus genotypes:** among 538 complete genotypes, 13 groups (12 pairs and 1 triplet). Composition: 6 FDR+T1D, 3 FDR+FDR, 2 T1D+T1D, 1 CTRL+FDR, 1 FDR×3. These are likely HLA-identical siblings.
- **Rare-clonotype sharing (`d02_build_index.py`):** I counted shared clonotypes of incidence 2–5 per pair and computed O/E against a degree-preserving expectation (median 0.995, 99.9th percentile 1.66). Four pairs have robust z > 6:
  - **(rep 5, rep 420), T1D+T1D:** O/E 23.7, 1,551 shared. Same sex, identical HLA at 11/11 loci, ages 11.3 and 16.8. **Almost certainly the same donor sampled twice.**
  - **(219, 348), T1D girl aged 9.6 + FDR woman aged 31.6:** O/E 40.4, 1,198 shared. They share one HLA haplotype, consistent with mother–child. Sharing is extreme (possible microchimerism, or a technical cause).
  - **(100, 233), two adult FDRs (M 38.7, F 44.9):** O/E 30.9. HLA-discordant (plausibly the proband's parents), which points to a technical cause (contamination or carry-over) rather than biology.
  - **(264, 330), T1D+SDR:** O/E 2.7, mild.
  - The other HLA-identical pairs show O/E 0.95–1.67, i.e. only modest excess.
- **Haplotype-compatible pairs** (≥ 1 shared allele at each of A, B, C, DRB1, DQB1): 12,062 of 203,203 pairs, versus ≈ 750 when each locus is shuffled. That shuffled null breaks linkage disequilibrium, so the comparison is suggestive of extensive relatedness/LD but **not usable for assigning families**.
- **Pseudo-family grouping for CV:** the union of HLA-identical sets and the z > 6 pairs gives 891 groups, 15 with more than one member. Undetected parent–child and non-identical sibling relations remain.

### 2.5 Confounding diagnostics (label-using; covariates only)

Univariate AUC = P(T1D value > NEG value), with 95 % stratified bootstrap CI (2000 resamples, seed 20261203).

| Variable | T1D vs all NEG | vs CTRL | vs FDR | vs SDR |
|---|---|---|---|---|
| Age | **0.286** [0.253–0.322] (T1D younger; 0.714 discriminative) | 0.169 | 0.322 | 0.281 |
| Sex (male) | 0.555 [0.522–0.590] | 0.567 | 0.545 | 0.616 |
| log10 rows (unique junctions) | **0.613** [0.573–0.651] | 0.595 | 0.617 | 0.629 |
| log10 templates sum | 0.556 [0.515–0.596] | 0.522 | 0.567 | 0.557 |
| Templates per row | 0.359 [0.322–0.395] | 0.319 | 0.376 | 0.311 |
| DRB1*03:01 / DRB1*04 / DQB1*03:02 / DQB1*06:02 | 0.583 / 0.614 / 0.612 / 0.413 | 0.634 / 0.685 / 0.679 / 0.368 | 0.559 / 0.591 / 0.587 / 0.430 | 0.647 / 0.629 / 0.664 / 0.383 |
| DR3-DQ2 / DR4-DQ8 markers | 0.579 / 0.607 | 0.621 / 0.670 | 0.560 / 0.583 | 0.636 / 0.645 |
| QC: non-canonical fraction / V-ambiguous / V-family / d-unknown | 0.501 / 0.438 / 0.492 / 0.553 | | | |
| QC (H4-type, already inspected): template clonality / mean CDR3 length / fraction templates = 1 | 0.352 [0.316–0.390] / 0.559 [0.519–0.597] / 0.594 | | | |

TCR-free covariate-only logistic models, 5 × 5-fold CV with nested L2 tuning; mean out-of-fold AUC (SD over repeats):

| Model | AUC |
|---|---|
| Age (cubic spline) | 0.762 (0.003) |
| Depth (log rows + log templates) | 0.654 (0.002) |
| Sex | 0.541 (0.011) |
| HLA risk strata | 0.645 (0.005) |
| HLA, 115 common allele indicators | 0.731 (0.010) |
| Age + sex + depth | 0.767 (0.004) |
| + HLA risk strata | 0.813 (0.002) |
| **+ HLA, all common alleles** | **0.834** (0.006) |

**Implication.** Covariates alone discriminate T1D at AUC ≈ 0.83. Age is the strongest single confounder, and depth (more unique junctions, lower clonality in T1D) is partly entangled with age. Any marginal TCR AUC below ≈ 0.83 carries no evidence of information beyond covariates. Incremental, conditional evidence is therefore essential.

### 2.6 Full list of label-using computations in D02
1. Covariate descriptives by group (§2.2–2.3).
2. Univariate AUCs (§2.5), including repertoire QC summaries. Clonality and CDR3 length are H4-type architecture readouts and are now *inspected*, so they must not be presented later as untouched confirmatory tests.
3. TCR-free covariate CV models.
4. Stratum cell counts by label (§4).
5. Batch-proxy rate by group.

There was no TCR-sequence/label association, no enrichment test and no TCR classifier on real labels.

## 3. Feasibility (all TCR computations on synthetic labels)

| Unit | Measurement |
|---|---|
| Profiling pass plus per-repertoire hashed cache | 78 s wall (10 processes). Cache: `cache_d02/rep/<id>.npz` holding sorted blake2b-64 hash, templates, length and canonical flag per junction (label-blind) |
| Global public index (`d02_build_index.py`) | 20 s, peak RSS 3.1 GB. 51,505,452 unique canonical junctions, of which 43.4 M (84 %) are private. Incidence ≥ 2: 8,118,451 (49.8 M occurrences); ≥ 5: 2,115,252 (34.9 M occurrences); ≥ 10: 880,120; ≥ 50: 110,305; ≥ 454: 1,827; max 904. Disk: cache 1.5 GB total, index 229 MB |
| Analysis index (incidence ≥ 5, occurrences ordered by stratum) | 10–13 s, about 1.6 GB resident |
| One CV fold (training ≈ 726 repertoires) | Fisher statistics 0.6 s; CMH statistics 2.3 s (measured with 36 strata; the 108-cell version is in the full-CV time below); scoring < 0.01 s |
| One full 5-fold CV, both arms, 3 α thresholds (refactored) | 12.2 s sequential; **6.75 s effective with 4 forked workers** (8 runs in 54 s; min MemAvailable 2.2 GB) |
| 6 workers | **Not viable**: MemAvailable fell to 127 MB and swapping slowed throughput to 16.7 s per run. **Use ≤ 4 workers.** |
| Depth-subsampled representation (48,000 canonical unique junctions per repertoire) | 25 s to build; incidence ≥ 5: 934,179 (vs 2.1 M at full depth) |

**Correctness checks:**
- Fast Fisher p-values match `scipy.stats.fisher_exact` exactly (max |Δlog p| = 0) on 200 rows.
- Vectorized CMH Z matches direct per-stratum computation (max |ΔZ| = 7e-16).

**Synthetic-label behavior (leakage and null calibration):**
- Out-of-fold AUCs are centred slightly below 0.5: means 0.47–0.49, run-to-run SD ≈ 0.03. This is the known negative bias of CV with selection; **the reference must be a permutation null, not 0.5.** No leakage signal was seen.
- Selections per fold at α = 1e-4: Fisher 15–52 and CMH 32–69, against α·n_cand ≈ 167. Discreteness makes selection conservative, not anti-conservative.
- **Depth artifact found and fixed.** The raw burden `log1p(hits)` correlates with log depth under the null (r ≈ 0.25 at α = 1e-4; 0.6–0.7 at 1e-3), and a naive depth-normalized burden is anti-correlated (r ≈ −0.1). The **depth-calibrated O/E burden** (§4) has null r = −0.002 (Fisher) and −0.004 (CMH).

## 4. FROZEN PRIMARY DESIGN (to execute in the next delegation; no real-label results inspected)

**Hypothesis (H1 ∩ H3).** T1D repertoires carry an excess of specific public TCRβ clonotypes (exact junction_aa). A held-out repertoire's burden of clonotypes selected as T1D-enriched in training repertoires discriminates T1D from negatives:
- **(a) marginally**, which includes structure mediated by HLA, age or depth;
- **(b) conditionally**, within strata of age, HLA risk class and depth.

**Rationale:** this is an interpretable, established approach (Emerson-style public-clonotype enrichment), feasible at this scale, and it yields candidate sequences.

**Unit:** the repertoire (donor). Sequences only define features.

**Representation.**
- Binary presence of canonical junction_aa (64-bit hash) at full depth. Templates are not used. V/J are not used, because of ambiguity.
- Candidates are clonotypes with training-fold incidence ≥ 5.
- Index: `cache_d02/pub_*.npy`, restricted to global incidence ≥ 5. This is a label-blind superset, so the fold computation is identical to one using training data only.

**Cells (label-free; 108 = 6 × 6 × 3):**
- Age band: < 12, 12–16, 16–20, 20–30, 30–45, ≥ 45.
- HLA stratum: R0 missing/undetermined, R1 DR3/DR4, R2 DR4-DQ8, R3 DR3-DQ2, R4 other, R5 DQB1*06:02 without risk markers.
- Depth tertile of unique rows: cut-points 89,871 and 115,664.
- 73 cells contain both classes, covering 273/298 T1D and 483/610 NEG. There are 1,618 within-cell T1D–NEG pairs: 1,252 vs FDR, 276 vs CTRL, 90 vs SDR.

**Pipeline per training fold. All label use is on training labels only.**
- **Arm M (marginal selection):** one-sided Fisher exact enrichment test, select p < 1e-4.
- **Arm C (conditional selection):** one-sided continuity-corrected CMH score test over the 108 cells, select Z > 3.719 (p < 1e-4).
- **Score for each test repertoire:** `log((hits + 0.5)/(E + 0.5))`, where `E_i = Σ_{j∈S} 1 − (1 − f_j)^{d_i/d̄}`. Here f_j is the training incidence fraction, d_i the number of canonical unique junctions, and d̄ the training mean.
- Code: `d02_core.fold_stats / select / expected_hits`.

**CV.**
- `StratifiedGroupKFold(5, shuffle=True)`, stratified on label and grouped by the pseudo-family groups (§2.4).
- 5 repeats with seeds 20261203 + r, r = 0–4. **Repeat 0 is the inferential statistic**; repeats 1–4 measure partition stability.
- Class imbalance (298:610) is handled by rank metrics (AUC, stratified AUC), so no resampling is needed. Selection is a two-group test and is unaffected by imbalance.

**Primary readouts.** Primary family = {M1, C1}, Holm-adjusted at 0.05.
- **M1 (marginal):** out-of-fold AUC of score_M, T1D vs all negatives.
  - Null: unrestricted label permutation, B = 100, full pipeline re-run (Arm M), seeds 20261203 + 20000 + b.
  - Also report a 95 % stratified bootstrap CI (2000 resamples; approximate, ignores CV dependence).
  - **M2 (descriptive):** AUC vs CTRL, FDR and SDR separately.
- **C1 (primary test of "beyond covariates"):** stratified AUC of score_C within the 108 cells.
  - Null: **within-cell label permutation**, B = 200, full pipeline re-run (both arms, all α), seeds 20261203 + 10000 + b for both the permutation and the CV partition.
  - p = (1 + #{null ≥ obs})/(B + 1). Effect = observed − null mean.

**Secondary readouts. These use the same permutation runs, so they add no extra compute.**
- **C2:** logistic regression LRT for z(score_C), and separately for z(score_M). Adjustment set:
  - natural cubic spline of age;
  - sex and a missing-sex indicator;
  - log10 rows and log10 templates;
  - batch-proxy flag;
  - HLA stratum dummies;
  - 7 DR/DQ carriage indicators (NA → 0, plus an any-NA flag).

  Report OR per SD (Wald CI, nominal), with p taken from the within-cell permutation distribution of the LRT.
- **C3:** stratified AUC of score_M, i.e. marginal selection evaluated conditionally.
- **C4:** within-cell stratified AUC restricted to T1D–FDR pairs and to T1D–CTRL pairs (descriptive).
- **D1 (HLA/age-mediation diagnostic):** among negatives only, association of score_M with DR3-DQ2 and DR4-DQ8 carriage (MWU) and with age (Spearman).
- **H2 overlay:** mean out-of-fold scores in CTRL, FDR and SDR, age-adjusted (descriptive; study group never used as a feature).

**Pre-specified sensitivity analyses (secondary).**

| ID | Analysis | Extra cost |
|---|---|---|
| S2 | α = 1e-3 and 1e-5 (computed in the same runs; not used to choose a threshold) | none |
| S6 | Raw `log1p(hits)` score | none |
| S3 | Exclude R0 cells from the stratified AUC | none (reuses out-of-fold scores) |
| S4 | Keep one member per multi-member pseudo-family group | none (reuses out-of-fold scores) |
| S5 | Exclude batch-proxy-flagged repertoires from evaluation | none (reuses out-of-fold scores) |
| S1 | Depth-subsampled representation (48,000 canonical junctions per repertoire, seed 20261203 + 55): C1 observed + B = 100 within-cell permutations | ≈ 5 min; optional if time is tight |

**Sequence-level (exploratory only).**
- Fit statistics on all 908 repertoires and apply Benjamini–Hochberg within each arm across the ~2.1 M candidates. Fisher p and CMH-normal p are discrete or approximate, so the procedure is conservative in places.
- Report clonotypes with q < 0.05 together with:
  - selection frequency across the 25 real-label CV training fits;
  - incidence by group and HLA stratum;
  - junction strings recovered by hash-matching a re-scan of the TSVs.
- These are candidates, not validated sequences, and the selection is circular on the discovery data.

**Familial dependence.**
- Detectable clusters (HLA-identical sets; extreme rare-sharing pairs, including one probable same-donor T1D duplicate and one T1D/FDR pair with discordant labels) are kept within one fold.
- Remaining relatives are undetectable.
  - Effect on CV: T1D–FDR relatives with opposite labels bias toward the null; undetected affected sibling pairs could inflate results slightly.
  - Effect on permutation: within-cell exchangeability is violated by family clusters, so p-values are approximate. S4 is the check.
- Selection at α = 1e-4 requires roughly 9 or more training repertoires carrying a clonotype, so a single family cannot by itself create a selected clonotype.

**Decision criteria (fixed before inspecting results).**
- **Support "T1D structure beyond age/HLA/depth":** all of the following:
  - C1 Holm p < 0.05;
  - effect ≥ 0.03;
  - observed stratified AUC above the null median in ≥ 4 of 5 CV repeats;
  - C2 (score_C) permutation p < 0.05 with OR > 1;
  - T1D–FDR stratified AUC > 0.5;
  - if S1 is run, its observed value above its null 90th percentile.
- **Inconclusive:** C1 p < 0.05 but one or more robustness criteria fail. For example, the signal is driven by T1D–CTRL pairs only, or it disappears under S1 or S4.
- **Weakens:** C1 p ≥ 0.05 or effect < 0.02.
  - Power is limited: null SD ≈ 0.03, so only effects of about 0.06 or more are reliably detectable. A null result means no detectable conditional exact-clonotype burden effect, not absence of signal.
- **Marginal:** an M1 permutation p < 0.05 with C1 not supported is read as association plausibly mediated or confounded by HLA, age or depth. D1 quantifies this. M1 is always compared against the covariate-only AUC of 0.83.

**Projected runtime (4 workers, measured unit costs).**

| Step | Time |
|---|---|
| Index build | 15 s |
| Real data, 5 repeats | ~1 min |
| Within-cell null, 200 × 6.75 s | ≈ 22.5 min |
| Unrestricted null, 100 runs, Arm M only | ≈ 4–5 min (≈ 11 min if both arms are computed) |
| Sequence-level stats + string re-scan | ≈ 2 min |
| Regressions and bootstrap | < 1 min |
| **Primary total** | **≈ 30–37 min** |
| Optional S1 | +5 min |

- Peak memory is about 6–7 GB, so stay at ≤ 4 workers.
- Permutation results are checkpointed to JSONL. A partial null (fewer than B runs) is reported as incomplete.

**Optional refinements (not part of the primary analysis).**
- Similarity-aware clustering (Hamming-1 or TCRMatch-style), to gain power from near-identical CDR3s.
- An HLA-propensity covariate built from all 115 alleles.
- HLA-classifier positive control: the same pipeline predicting DR3/DR4 carriage, to quantify how readable HLA is.
- Template-weighted features.

## 5. Artifacts (all under /workspace/work/statistics/)
- **Scripts (all exit 0):**
  - `d02_profile_pass.py` (78 s)
  - `d02_metadata_hla.py` (491 s)
  - `d02_build_index.py` (20 s)
  - `d02_pair_check.py`
  - `d02_core.py` (pipeline library)
  - `d02_feasibility.py` (133 s)
  - `d02_feasibility2.py`
  - `d02_feasibility3.py` (301 s)
  - `d02_summarize.py`
  - `d02_batchproxy.py`
- **Outputs (`d02_out/`):**
  - `repertoire_profile.tsv`
  - `covariates.tsv` (per-repertoire covariates, HLA indicators, risk class/stratum, flags, QC)
  - `metadata_hla_report.json`
  - `profile_summary.json`, `profile_compact.json`
  - `vcall_counts.tsv`, `jcall_counts.tsv`
  - `index_summary.json`
  - `rare_sharing_counts_inc2to5.npy`, `rare_sharing_top_pairs.tsv`
  - `pair_check.json`
  - `rep_public_counts.tsv`
  - `batchproxy.json`
  - `feasibility.json`, `feasibility2.json`, `feasibility3.json`
  - `*_pilot20.*` files: 20-file pilot only, superseded.
- **Derived label-blind cache:** `cache_d02/rep/*.npz` (908 files) and `cache_d02/pub_hash.npy`, `pub_indptr.npy`, `pub_indices.npy`, `rep_ncanon.npy`.
- The original input was only read, never modified.

## 6. Limitations already identifiable
- **Age:** strongly confounded with label (CV AUC 0.76 from age alone). Age bands are coarse, so some residual within-band age confounding is possible; C2 adjusts continuously.
- **Depth:** depth and clonality differ by label and are entangled with age.
- **HLA:** HLA is unphased. DR4-DQ8 / DR3-DQ2 assignments assume cis. 102 repertoires form the R0 (uncontrolled HLA) stratum.
- **Batch:** no batch IDs exist. The non-canonical bimodality is the only detected batch proxy, and it is label-balanced.
- **Cohort:** probable duplicate and contaminated samples (§2.4) and undetectable relatives. The published cohort design may overlap the one in Rawat 2026 (Biology D01), so a positive result would not be independent of the literature.
- **Representation:** exact-match β-chain presence only. Bulk β-chain data cannot establish antigen specificity.

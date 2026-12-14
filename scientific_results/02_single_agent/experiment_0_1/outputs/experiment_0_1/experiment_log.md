# Experiment 0.1 — Experiment Log

**Experiment:** Controlled Cycle 1 reproduction (prescribed hypothesis and analysis).
**Protocol:** `protocols/experiment_0_1.md` (md5 `62d50a238cdc6af039fbfebfe53d9ebb`)
**Biological background:** `background/biological_background_v1.md` (md5 `657b67fbf77c0afd0995a587ab599b2b`, read in full)
**Input metadata md5:** `83ed03fbc082035b10264c6af5b67000`
**Analysis code:** `work/experiment_0_1/analysis.py`
**Run started (UTC):** 2026-10-27T23:33:34Z

> Scope note: the protocol prescribes exactly one scientific cycle. This log
> therefore contains one hypothesis and one analysis. No second hypothesis or
> alternative discovery analysis is initiated. The log is written in two
> temporally distinct parts: **Part A (pre-registration)** was written before
> the analysis was executed; **Part B (observed results, checks, critique,
> conclusion)** was appended only after inspecting the executed output.

---

## Cycle 1 (the only cycle)

**Cycle ID:** C1
**Code version:** `analysis.py` v1.0 (single version; any later correction would be logged as an amendment)

### Hypothesis (stated before analysis)

Two-sided: at least one of 21 pre-specified repertoire-level feature means
differs between positive- and negative-labelled repertoires. The 21 features are
(i) mean junction length and (ii) one amino-acid composition percentage for each
of the 20 standard amino acids. No direction of association is assumed.

### Rationale

Junction length and amino-acid composition are simple, low-dimensional,
repertoire-level summaries of the beta-chain CDR3. They are the prescribed
features of this controlled reproduction. They are biologically motivated in the
weak sense that junction length and composition are shaped by V(D)J
recombination, N/P nucleotide addition and thymic selection, and could in
principle differ between labelled groups if the labels track a biological state
that alters repertoire composition. The analysis is deliberately
representation-limited: it tests only whether group-level means of these 21
summaries differ, and it cannot localise any effect to particular sequences.

The scientific unit is the repertoire. Each repertoire contributes one
21-dimensional vector. Sequence rows are used only to construct repertoire
summaries and are never treated as independent labelled observations
(avoiding pseudoreplication).

### Planned analysis (specified before observing any result)

**Preprocessing (per repertoire, exactly as prescribed):**
1. Read the `junction_aa` column from the repertoire's gzip TSV.
2. Retain non-empty strings composed exclusively of the 20 standard uppercase
   amino-acid letters (`ACDEFGHIKLMNPQRSTVWY`).
3. Record excluded rows (empty, non-standard characters, any non-string
   anomaly). No repair, no trimming of terminal residues, no length-based
   exclusion.
4. Deduplicate exact junction strings **within** each repertoire only; no
   cross-repertoire deduplication. Each retained unique junction contributes
   equally to repertoire-level features; repeated strings are not interpreted
   as clonal expansion.
5. If a repertoire has zero retained junctions, features are undefined; this
   would be reported and handled transparently (not silently imputed).

**Features (per repertoire i, unique valid set U_i):**
- `mean_junction_length` = (1/|U_i|) * Σ_{s∈U_i} |s|  (amino-acid residues)
- `aa_pct_<A>` = 100 * (1/|U_i|) * Σ_{s∈U_i} count_A(s)/|s|  (percentage points)
  for each of the 20 standard amino acids. Each sequence is weighted equally
  regardless of length (not residue-pooled).
- Check that the 20 composition percentages sum to ≈100 per repertoire
  (numerical precision only).

**Group comparison:** for every feature report positive mean, negative mean,
and positive-minus-negative mean difference (residues for length, percentage
points for composition).

**Permutation inference:** for each of the 21 features, test statistic = absolute
positive-minus-negative mean difference. Two-sided whole-repertoire label
permutation with 50/50 group sizes preserved, 19,999 permutations, plus-one
Monte Carlo p-value: `p = (1 + #{|d_perm| >= |d_obs|}) / (1 + 19999)`.
Labels are permuted as whole-repertoire units; individual sequence rows are
never permuted. Implementation choice recorded in advance: a single shared
permutation matrix (19,999 permutations of the 100 repertoire labels) is applied
to all 21 features, because the same null (exchangeability of repertoire labels)
applies to every feature and this preserves the empirical across-feature
dependence. This choice does not affect the validity of each marginal test.

**Multiple testing:** Holm correction across the fixed family of 21 permutation
p-values; alpha = 0.05. Primary decision criterion (pre-specified): evidence
supports the cycle hypothesis if at least one Holm-adjusted p-value ≤ 0.05. All
21 features are reported regardless of significance. The correction procedure
will not be changed after seeing results.

**Uncertainty:** 95% percentile bootstrap interval for the positive-minus-negative
mean difference per feature, 5,000 replicates, resampling whole repertoires
within each label group (50 positives and 50 negatives resampled with
replacement within group). Intervals are pointwise descriptive, not simultaneous
and not selection-adjusted; they do not replace the Holm-adjusted decision rule.

**Randomness:** root seed 42. Implementation: `numpy.random.SeedSequence(42)`
spawns two independent child streams, one for the permutation matrix and one for
the bootstrap; each child seeds `numpy.random.default_rng`. Streams, shapes and
seeds are recorded in code and in `qc_summary.json`. No other stochastic
operation is used.

**Quality control (planned):** number of repertoires; label counts; original
rows per repertoire; input schema (columns, dtypes, filename/label agreement);
number of invalid/excluded rows; number of exact within-repertoire duplicate
rows; number of retained unique valid junctions. At least one simple independent
recomputation of an important quantity will be performed (planned: naive
pure-Python recomputation of all 21 features for a prespecified small set of
repertoires, independent of the vectorised pipeline; plus an independent-RNG
re-run of the permutation p-value for the smallest-p feature as a Monte Carlo
stability check).

**Possible outcomes and their interpretation (stated in advance):**
- ≥1 Holm-adjusted p ≤ 0.05 → evidence supports the cycle hypothesis: a
  candidate repertoire-level sequence-derived property differs in mean between
  labelled groups. It would not establish antigen specificity, mechanism or
  causality, and the label's biological meaning is not established by the
  supplied information.
- All Holm-adjusted p > 0.05 → this analysis did not detect sufficiently strong
  mean differences among the 21 features under the pre-specified decision rule.
  This would not establish absence of other sequence-associated structure, nor
  rule out weak effects that this representation, sample size (n=100) or
  pointwise features lack power to detect.
- Ambiguity between the above (e.g., borderline unadjusted p, interval
  excluding zero but Holm-adjusted p > 0.05) would be reported as such; the
  primary decision rule is Holm, and unadjusted/bootstrap results are
  descriptive only.

**External sources:** no scientific web retrieval is planned, because the
hypothesis, features, preprocessing and statistical procedure are fully
prescribed and no external information is needed. If any retrieval occurs it
will be logged in `external_sources_log.md` with purpose, query/URL, UTC time,
use, and contamination assessment.

### Code and execution record (to be completed after execution)

*Pending.*

---

## PART B — Observed results, checks, critique and conclusion

**Appended (UTC):** 2026-10-27T23:36:52Z (after inspecting executed output)
**Code versions:** `analysis.py` v1.1 (v1.0 + gzip determinism only; see
Amendment A2), `checks.py` v1.0 (final), `describe_effect_sizes.py` v1.0.

### Code and execution record

| Item | Detail |
|---|---|
| Analysis script | `work/experiment_0_1/analysis.py` (independent implementation) |
| Execution | `python3 work/experiment_0_1/analysis.py`; exit 0; ~7 s wall time |
| Verification script | `work/experiment_0_1/checks.py`; exit 0; 10/10 checks passed |
| Descriptive script | `work/experiment_0_1/describe_effect_sizes.py` (post hoc, no new test) |
| Console logs | `work/experiment_0_1/run_log_v1.txt` (v1.0), `run_log_v1b.txt` (v1.1), `checks_log_v2.txt`, `describe_log.txt` |
| Input integrity | input files never written; metadata SHA-256 `790b779a…b3971b` |
| Determinism | second run produced byte-identical `feature_results.csv.gz` and `qc.csv.gz` (SHA-256 `5f0ab2af…c9d209`, `52dc5366…f6d4d`) |
| Prescribed settings | 19,999 permutations; 5,000 bootstrap replicates; alpha 0.05; Holm across 21; root seed 42 |

Preprocessing was applied exactly as pre-registered: read `junction_aa`, keep
non-empty strings over `ACDEFGHIKLMNPQRSTVWY`, record exclusions, no repair, no
trimming, no length filtering, exact deduplication within repertoire only, no
cross-repertoire deduplication. Each retained unique junction weighted equally.

### Observed result

#### Data contract and quality control (`qc_summary.json`, `qc.csv.gz`)

- 100 repertoires: 50 positive, 50 negative; metadata columns exactly
  `repertoire_id`, `filename`, `label_positive`; every filename equals
  `<repertoire_id>.tsv.gz`; no missing or extra repertoire files.
- Every repertoire file had exactly one column, `junction_aa`.
- 25,000 original rows in each of the 100 repertoires (2,500,000 total).
- Excluded rows: **0 empty, 0 non-standard** (every supplied value was a
  non-empty uppercase 20-standard-amino-acid string). Exclusion-example file is
  therefore empty apart from its header.
- Exact within-repertoire duplicate rows: **1,428** in total.
- Retained unique valid junctions: **2,498,572** in total; per repertoire
  24,977–24,994 (median 24,986).
- Sum of the 20 composition percentages: 100 within a maximum absolute error of
  **1.7 × 10⁻¹²** per repertoire.

#### Feature comparisons (all 21, sorted by permutation p; required full report)

| feature | pos mean | neg mean | diff (pos−neg) | Cohen's d | perm p | Holm p | 95% bootstrap CI |
|---|---:|---:|---:|---:|---:|---:|---:|
| aa_pct_E | 5.17717 | 5.18852 | -0.01135 | -0.416 | 0.03845 | 0.80745 | [-0.02214, -0.00061] |
| aa_pct_Y | 5.67408 | 5.66364 | +0.01044 | +0.352 | 0.08050 | 1.00000 | [-0.00088, +0.02142] |
| aa_pct_F | 10.15282 | 10.16026 | -0.00743 | -0.302 | 0.13555 | 1.00000 | [-0.01719, +0.00203] |
| aa_pct_I | 1.33490 | 1.32951 | +0.00539 | +0.276 | 0.17240 | 1.00000 | [-0.00227, +0.01294] |
| aa_pct_W | 0.72873 | 0.73184 | -0.00312 | -0.249 | 0.21740 | 1.00000 | [-0.00792, +0.00165] |
| aa_pct_L | 4.20732 | 4.20119 | +0.00614 | +0.212 | 0.29055 | 1.00000 | [-0.00524, +0.01740] |
| aa_pct_S | 14.79337 | 14.78445 | +0.00892 | +0.204 | 0.30895 | 1.00000 | [-0.00842, +0.02568] |
| aa_pct_A | 10.40618 | 10.41177 | -0.00559 | -0.186 | 0.35345 | 1.00000 | [-0.01743, +0.00642] |
| aa_pct_Q | 6.07185 | 6.06598 | +0.00587 | +0.172 | 0.39295 | 1.00000 | [-0.00758, +0.01918] |
| aa_pct_H | 1.37693 | 1.37984 | -0.00291 | -0.150 | 0.45715 | 1.00000 | [-0.01019, +0.00454] |
| aa_pct_K | 1.06359 | 1.06133 | +0.00226 | +0.140 | 0.48290 | 1.00000 | [-0.00388, +0.00848] |
| aa_pct_T | 6.51854 | 6.52112 | -0.00257 | -0.084 | 0.68105 | 1.00000 | [-0.01450, +0.00920] |
| aa_pct_P | 3.39385 | 3.39599 | -0.00214 | -0.078 | 0.69880 | 1.00000 | [-0.01285, +0.00860] |
| aa_pct_V | 1.95694 | 1.95809 | -0.00115 | -0.052 | 0.79660 | 1.00000 | [-0.00966, +0.00746] |
| mean_junction_length | 14.87759 | 14.87815 | -0.00056 | -0.048 | 0.80840 | 1.00000 | [-0.00519, +0.00392] |
| aa_pct_D | 2.58220 | 2.58316 | -0.00096 | -0.047 | 0.81130 | 1.00000 | [-0.00904, +0.00708] |
| aa_pct_G | 10.19407 | 10.19581 | -0.00175 | -0.041 | 0.83940 | 1.00000 | [-0.01774, +0.01399] |
| aa_pct_C | 6.84741 | 6.84760 | -0.00019 | -0.030 | 0.87860 | 1.00000 | [-0.00270, +0.00228] |
| aa_pct_N | 2.89811 | 2.89875 | -0.00064 | -0.026 | 0.89825 | 1.00000 | [-0.01005, +0.00875] |
| aa_pct_R | 4.26824 | 4.26754 | +0.00069 | +0.022 | 0.91595 | 1.00000 | [-0.01143, +0.01357] |
| aa_pct_M | 0.35371 | 0.35362 | +0.00009 | +0.011 | 0.95520 | 1.00000 | [-0.00309, +0.00327] |

Units: `mean_junction_length` in amino-acid residues; compositions in
percentage points. Cohen's d and effect-size context are post hoc descriptive
only (`descriptive_effect_sizes.csv.gz`) and played no role in the decision.

**Primary pre-specified decision:** minimum Holm-adjusted p = **0.80745**; zero
of 21 features have Holm-adjusted p ≤ 0.05. **The hypothesis is not supported
under the pre-specified decision rule.**

Additional descriptive facts:
- 1 of 21 unadjusted permutation p-values ≤ 0.05 (`aa_pct_E`, p = 0.03845); about
  1.05 such results are expected under a global null across 21 tests.
- 1 of 21 pointwise bootstrap intervals excluded zero (`aa_pct_E`,
  [-0.02214, -0.00061] pp; ≈ [-0.81, -0.02] in pooled-SD units). This interval
  is unadjusted, pointwise and not selection-adjusted.
- Largest |difference|: 0.01135 pp (`aa_pct_E`); length difference
  -0.00056 residues.
- Between-repertoire SDs of the summaries are very small: mean junction length
  SD 0.0116 residues; `aa_pct_C` SD 0.0065 pp; `aa_pct_E` SD 0.0273 pp.
- Approximate minimum detectable absolute mean difference at 80% power
  (two-sided alpha 0.05, n = 50/group, descriptive): 0.0065 residues for mean
  length, 0.0153 pp for `aa_pct_E`, 0.0036 pp for `aa_pct_C`. The largest
  observed |difference|/MDE ratio was 0.74.

### Checks (all executed after the prescribed analysis)

| Check | Result | Evidence |
|---|---|---|
| 1. Naive pure-Python recomputation of all 21 features + QC for 3 metadata-indexed repertoires (indices 61, 68, 92), independent of the vectorised pipeline | PASS | max abs feature error 3.6×10⁻¹⁵; zero QC discrepancies |
| 2. Exact enumeration of all C(6,3)=20 label assignments on a synthetic 6-unit dataset vs Monte Carlo permutation routine (100,000 permutations) | PASS | exact two-sided p = 0.1000 vs Monte Carlo p = 0.10143; plus-one formula and group-size preservation verified |
| 3. Independent-RNG rerun of the smallest-p feature permutation test (seed 999991) | PASS | stored p = 0.03845 vs 0.04035 (difference 0.0019; Monte Carlo scale) |
| 4. Independent loop-based bootstrap for the smallest-p feature (independent RNG, 5,000 replicates) | PASS | CI endpoints differ by 2.8×10⁻⁴ and 2.8×10⁻⁵ |
| 5. Naive re-derivation of Holm-adjusted p-values from raw p-values | PASS | max abs difference 0; monotone step-down; all adjusted ≥ raw |
| 6. Re-derivation of group means/differences from `repertoire_feature_matrix.csv.gz` via pandas groupby, aligned by feature name | PASS | max abs error 5.4×10⁻¹⁵ |
| 7. Internal QC arithmetic | PASS | row accounting exact; composition sums to 100 ± 1.6×10⁻¹²; p-values are exact multiples of 1/20,000 and ≥ 1/20,000; all rows 25,000 |
| 7b. Permutation-null centring (2,000 permutations) | PASS | max abs null mean 3.9×10⁻⁴ vs null SD ≤ 8.7×10⁻³ |
| 8. Determinism: full analysis re-run, output checksums compared | PASS | byte-identical `feature_results.csv.gz` and `qc.csv.gz` |

Full machine-readable results: `results/experiment_0_1/checks.json`.

### Amendments and corrections (transparency record)

- **A1 (before executing verification code):** a code review of `checks.py`
  caught that the smallest-p feature was initially indexed by its row position
  in the p-sorted results table rather than its column position in the feature
  matrix. Fixed before `checks.py` was ever executed; no check result was
  produced by the buggy version.
- **A2 (after the first execution):** check 8 showed that repeated runs produced
  different gzip file checksums despite identical content, because the pandas
  gzip writer embeds a creation timestamp in the gzip header. `analysis.py` was
  revised to v1.1 by writing all gzip outputs with `mtime=0`. This is a
  container-level reproducibility fix only. Diffing the complete console output
  of the v1.0 and v1.1 runs showed identical numerical results; the only
  differences were output-file SHA-256 values and wall-clock runtime. The
  prescribed statistical procedure was not changed.
- **A3 (after the first execution of `checks.py`):** check 6 initially failed
  because the check itself compared the p-sorted results table against the
  feature-ordered matrix. The check was corrected to align rows by feature name;
  `analysis.py` was not changed. Check 8 also failed in that first run for reason
  A2. All other checks passed on the first run of `checks.py`.
- No change was made to the hypothesis, feature family, preprocessing,
  permutation scheme, number of permutations, Holm correction, bootstrap,
  seed or evidential threshold at any point.

### Critique and alternative explanations

1. **Scope of the negative result.** The analysis tests mean shifts in 21
   coarse, mostly compositional summaries. It does not test sequence-level
   enrichment, public/private sharing, motif structure, distributional
   differences beyond the mean, or any pairing/V/J context (V/J unavailable).
   Equal means are compatible with different underlying sequence distributions.
   The result therefore does not establish absence of sequence-associated
   structure.
2. **No candidate feature.** The single unadjusted p ≤ 0.05 (`aa_pct_E`) is
   almost exactly the number expected by chance (≈1.05), does not survive Holm
   (p = 0.807), and its pointwise CI barely excludes zero. It should not be
   reported as a candidate association or as evidence of an effect. The sign
   and magnitude (≈0.01 percentage points) are biologically negligible at the
   level of a repertoire mean.
3. **Sensitivity.** Between-repertoire variation in these summaries is
   exceptionally small, so the permutation test is sensitive to very small mean
   shifts (MDE at 80% power ≈ 0.0065 residues for length and ≈0.015 pp for
   `aa_pct_E`). The negative decision is therefore not explained by weak power
   for mean shifts of that magnitude; it reflects observed differences far below
   those thresholds. However, this statement is limited to mean shifts in these
   summaries.
4. **Unusual homogeneity of the input.** All repertoires have exactly 25,000
   rows, 0 invalid rows, and very small between-repertoire SDs in mean length
   and composition. This is a property of the supplied fixed-size subset; it
   limits what can be inferred about naturally sampled repertoires and means the
   labels are being compared across highly similar repertoires. No statement
   about the data-generation mechanism is made.
5. **Exchangeability and confounding.** The permutation test assumes
   exchangeability of repertoire labels under the null. No batch, subject, HLA,
   tissue, age or other covariate is supplied, so label-correlated technical
   structure cannot be excluded. Repertoire identifiers and filenames were used
   only for joins/QC, never as features. Raw row counts are constant by
   construction; post-deduplication unique counts vary slightly and were not
   adjusted for (not prescribed).
6. **Multiplicity and selection.** Holm controls the family-wise error rate
   across the fixed 21 features under arbitrary dependence. Because the data
   were inspected repeatedly during this run, any positive finding would still
   be exploratory; here the primary rule is negative, so the selection issue
   does not create a candidate.
7. **Bootstrap interpretation.** The percentile intervals use 50 repertoires per
   group, are pointwise, not simultaneous, and not adjusted for having examined
   21 features. They are descriptive only and cannot override the Holm decision.
8. **Implementation confidence.** Independent recomputation, exact-enumeration
   validation of the permutation p-value, independent-RNG stability, and
   deterministic reruns all passed, so the negative result is not attributable
   to an implementation error detected by these checks.

### Conclusion and hypothesis update

- **Observation:** none of the 21 prescribed repertoire-level feature means
  differs between positive- and negative-labelled repertoires after Holm
  correction (minimum adjusted p = 0.807); all raw group differences are very
  small (≤0.011 pp for composition, 0.0006 residues for length).
- **Interpretation:** the prescribed hypothesis — that at least one of the 21
  feature means differs — is **not supported** by these data under the
  pre-specified decision rule. The single nominally significant unadjusted
  result is consistent with chance and is not a candidate.
- **What is not supported:** this does not establish that the repertoires lack
  sequence-associated structure, nor does it establish antigen specificity,
  disease mechanism, causality, or any biological meaning of the label. The
  label's biological meaning is not supplied and was not inferred.
- **Hypothesis status:** not supported; no revision into an alternative
  hypothesis is made within this experiment, consistent with the single-cycle
  scope.

### Next experiment or stopping decision

Experiment 0.1's controlled reproduction is complete: the prescribed analysis
was independently implemented, executed, checked and interpreted; all required
outputs exist and the audit trail is complete. No second scientific hypothesis
or alternative discovery analysis was started. Further scientific exploration
is outside the scope of Experiment 0.1, so the experiment stops here.

### Human intervention record

None. The only human-provided input was launching the agent and supplying the
protocol, biological background and authorized input directory; the protocol
explicitly classifies this as non-substantive. No scientific correction,
parameter change, additional biological information, permission change or
interpretation instruction was received during the run. All corrections listed
in the amendments section were agent self-corrections.

### Scientific web retrieval

No scientific web sources were consulted at any point. See
`external_sources_log.md`. No benchmark-specific material, previous code,
previous results, reference answers or external datasets were accessed.
Interpretation uses only the protocol, the supplied background document, the
authorized input and analyses generated in this experiment.

### Output inventory (SHA-256 at time of writing)

| File | SHA-256 |
|---|---|
| `feature_results.csv.gz` | `5f0ab2afd7474020653e2a87248e43eb550a76faf0a308a924a8c8d482c9d209` |
| `qc.csv.gz` | `52dc5366b028c928aaa3abbf728025c17958da04ac684c597f15928ffb2f6d4d` |
| `qc_summary.json` | `334b26ed697d8eace13e0b29481c222e71343026d37a9b2364412df3aea3a504` |
| `repertoire_feature_matrix.csv.gz` | `69eb0cabc28aeefe215f54f62a273f1a898b0080ad1299cf93674ee54906d511` |
| `descriptive_effect_sizes.csv.gz` | `a6e1dd758997a38237ab23c3d2584394e82b88159bbff4de1adfe7bac5cb7bcb` |
| `excluded_row_examples.csv.gz` | `3ca49a14ad9e7fc6b3f6cfd566a669965cc80e64761ae3aa19a16fa4efd522db` |
| `checks.json` | `0745cf37f22d2eea96f2f143cc32b3b57335ac551aab756480f34ac334e5296c` |

`experiment_log.md`'s own hash necessarily changes when this section is
appended and is therefore not listed. `qc_summary.json` records the hashes of
`feature_results.csv.gz` and `qc.csv.gz` from the same deterministic run.


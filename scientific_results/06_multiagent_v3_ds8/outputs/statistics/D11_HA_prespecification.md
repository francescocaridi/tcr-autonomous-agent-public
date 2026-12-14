# D11 Part B — H-A assay-sensitivity control: PRE-SPECIFICATION (frozen before any HLA-target readout)

Agent: tcr-ma-statistics · Delegation D11 · Investigation 20261203T170926Z_ma_scientific_2265 · Cycle 2 · 2026-12-04

## Status at freeze

No HLA-target TCR readout has been computed by anyone.

| Computation done before this freeze | Data used | Purpose |
|---|---|---|
| `d11_design_labelfree.py` → `d11_out/design_labelfree.json` | metadata only; **no TCR data** | allele carrier counts, determinability, within-cell variance share |
| Planted-design carrier fractions | the T1D per-cell counts (cycle-1 margins) | design property only |

The disclosure in the coordinator state record applies: the post hoc cycle-1 T1D readouts (D11 Part A) were seen before this design. They concern T1D, not HLA. **The T1D label is never a target here.**

## 1. Question and logic

Can the cycle-1 instrument detect a known, strong, genetically determined repertoire-level TCRβ signal in ds8 at this depth and sample size? The instrument is:
- exact canonical junction_aa presence, candidates at training incidence ≥ 5;
- in-fold one-sided Fisher selection (Arm M) and CMH selection over the 108 cycle-1 cells (Arm C), α = 1e-4;
- depth-calibrated O/E burden;
- StratifiedGroupKFold(5) with pseudo-family groups.

Two complementary readouts are used:
- **(A) Direct target.** Can the instrument read HLA carriage itself, using all determinable repertoires?
- **(B) Planted, T1D-design-matched curve.** With exactly the cycle-1 C1 design (T1D's 298 positives distributed over the 108 cells exactly as T1D is, the same CV, the same metric, and **the same saved D05 within-cell null**), how strongly must a pseudo-label be enriched for an HLA allele before C1 detects it?

(B) converts "the instrument can read HLA" into a statement about what the **cycle-1 T1D test** could and could not have detected.

**Statistical unit:** the repertoire. Sequences only define features.

## 2. Targets (HLA carriage; label-free definitions)

**Carriage coding.** Uses `d11_common.carriage` (verbatim from d10_common):
- 1 = the allele token is present;
- 0 = the allele is absent and both tokens are typed;
- −1 = undetermined (empty locus, or one NA token with the other ≠ allele).

**No imputation or recoding.** Undetermined repertoires stay in the CV partition, stratified as a third class, but are excluded from every training statistic, every permutation and every evaluation metric.

| Role | Target | Carriers / non / undetermined | Carrier freq. | Within-108-cell variance share | Within-cell pairs (108 / 216 cells) |
|---|---|---|---|---|---|
| **Primary T-A** | **A\*02:01** (locus A, code 201) | 354 / 497 / 57 | 0.416 | 0.860 | 2,371 / 1,668 |
| Secondary T-B | DQA1\*01:01 (code 101) | 204 / 635 / 69 | 0.243 | 0.812 | 1,701 / 1,216 |
| Secondary T-C | DPB1\*04:01 (code 401) | 491 / 318 / 99 | 0.607 | 0.869 | 2,113 / 1,477 |

**Rationale and selection rules** (metadata only, label-free):
- **T-A** was chosen on biological grounds: the most common HLA-A allele, a class I allele with well-characterised HLA-associated public TCRβ in the literature, and **not part of the DR/DQ risk-stratum definitions**. Most of its variance lies within cells, so it can be evaluated within them.
- **T-B rule:** the most frequent allele in the DR–DQ region (DRB1/DQA1/DQB1) that does not define an R stratum, with determinable carrier frequency in [0.15, 0.85] and within-108 variance share ≥ 0.80.
  - Excluded by the rule: DQA1\*01:02 (share 0.67), DRB1\*07:01 (0.79), DRB1\*15:01 (0.64).
  - Rationale: a class II (CD4-type) DR/DQ-region control is the most T1D-relevant class.
- **T-C rule:** the most frequent class II allele at a locus not used in stratum definitions (DPA1/DPB1), with frequency in [0.15, 0.85] and share ≥ 0.80. DPA1\*01:03 is excluded at frequency 0.91.
- **Excluded on principle:** any target that is a function of the R0–R5 strata (DR3-DQ2 and DR4-DQ8 markers, DRB1\*03:01, DRB1\*04, DQB1\*02:01, DQB1\*03:02, DQB1\*06:02). Their within-cell variance share is 0.03–0.42, so they cannot be evaluated within cells.
- **Linkage disequilibrium.** A detected signal is a property of the allele **and its LD haplotype**. No allele-specific restriction claim will be made; the control only needs a genetically determined signal.

## 3. Direct-target design (A)

**Pipeline.** `d11_common.one_cv_target(t, det, seed, 'MC')` with all three α values. Scores are O/E and raw, exactly as in cycle 1. The 108-cell CMH and Index are unchanged.

**Conditioning (minimal justified variant of cycle 1).**
- Evaluation and permutation use **216 cells = 108 cycle-1 cells × T1D label**.
- **The T1D label is used here explicitly, only as a stratification variable.**
- **Why:** carriage may correlate with T1D, and T1D correlates with age, depth and TCR features. The null must preserve the target's association with T1D, age band, risk stratum and depth tertile, so that success cannot arise through T1D/age/depth structure. Within-216-cell pairs are T1D-homogeneous, so the metric itself cannot exploit T1D.

**Readouts.**

| ID | Readout |
|---|---|
| **P1 (primary)** | sAUC over 216 cells (determinable only) of **C\|1e-4\|oe**, repeat 0 |
| P2 | Same score, sAUC over the 108 cycle-1 cells |
| P3 | Marginal AUC (determinable) of **M\|1e-4\|oe** |
| P4 | sAUC216 of M\|1e-4\|oe |
| P5 | α = 1e-3 and 1e-5 versions |
| P6 | S4: one repertoire per pseudo-family, sAUC216 |
| P7 | Selection counts per fold, real vs null |
| P8 (T-A only) | Feature stability: number of clonotypes selected in ≥ 20 of 25 real fits, Arm C and Arm M at 1e-4 |

P2–P8 are secondary and descriptive.

**Null: within-216-cell permutation** of the target among determinable repertoires, with the full pipeline re-run.
- p = (1 + #{null ≥ obs}) / (B + 1); effect = obs − null mean.
- All readouts use the same null runs.

**Seeds and B (SEED = 20261203).** One seed per run drives both the permutation RNG and the CV partition.

| Target | Real CV seeds | Null seeds | B |
|---|---|---|---|
| T-A | SEED + r, r = 0–4 | SEED + 50000 + b | **100** |
| T-B | SEED (repeat 0 only) | SEED + 51000 + b | 40 |
| T-C | SEED (repeat 0 only) | SEED + 52000 + b | 40 |

**Decision rule for T-A.**
- **DETECTED:** all of the following:
  1. P1 p < 0.05;
  2. P1 effect ≥ 0.05;
  3. P1 above the null 95th percentile in ≥ 4 of 5 repeats;
  4. P6 (S4) effect ≥ 0.03.
- **NOT DETECTED:** P1 p ≥ 0.05, or effect < 0.02.
- **EQUIVOCAL:** anything else.

**Secondary targets (T-B, T-C).** The same rule applies without criterion 3, using Holm-adjusted P1 p across the two targets. They are descriptive and do not enter the classification below.

## 4. Planted T1D-design-matched sensitivity curve (B) — defined before any readout

**Pseudo-label.** In each of the 108 cycle-1 cells k, the label has **exactly n1k positives**, where n1k is T1D's count in that cell (total 298).
- Positives are drawn without replacement (successive sampling, `numpy Generator.choice` with p) with weight ω for determined A\*02:01 carriers and 1 for everyone else.
- Undetermined repertoires are simply not preferred; this is not imputation.
- ω = ∞ means carriers first, then the rest, each in random order.
- The T1D label enters only through n1k. Pseudo-positives are chosen regardless of actual T1D status.

**Grid and replicates.**

| ω | 1 (calibration) | 2 | 4 | 8 | ∞ |
|---|---|---|---|---|---|
| Replicates | 6 | 12 | 12 | 12 | 12 |

- Seed SEED + 60000 + 100·l + j, where l is the level index 0–4 and j the replicate, drives both planting and CV.
- Design property (median of 20 label-free draws; carrier fraction among determined pseudo-positives / pseudo-negatives; MH OR):

| ω | 1 | 2 | 4 | 8 | ∞ |
|---|---|---|---|---|---|
| Carrier fraction, pos / neg | 0.40 / 0.42 | 0.49 / 0.38 | 0.57 / 0.34 | 0.62 / 0.31 | 0.69 / 0.28 |
| MH OR | ≈ 1 | 2.3 | 5.6 | 14 | ∞ |

**Pipeline.** Exactly the cycle-1 one_cv: all repertoires are determinable, and stratification is on the pseudo-label. Equivalence with `d05_common.one_cv` is verified in `d11_check.py`.

**Metric.** Exactly D05 C1: sAUC over the 108 cells (all repertoires) of C\|1e-4\|oe.

**Null.** The **saved D05 within-cell null** (`d05_out/null_within.jsonl`, B = 200). Any label vector with T1D's per-cell counts has exactly this permutation null.
- p < 0.05 ⇔ obs > 0.55377.
- p < 0.025 ⇔ obs > 0.57169.

**Readouts per level.**
- mean C1, and effect vs null mean 0.5022;
- **power₀.₀₅** = fraction of replicates with p < 0.05, with a Clopper–Pearson 95 % CI;
- power₀.₀₂₅;
- realised MH OR and carrier fractions.

Secondary, descriptive:
- M\|1e-4\|oe marginal AUC against the D05 within-null marginal-AUC distribution;
- C\|1e-3\|oe sAUC.

**Calibration check.** At ω = 1, the mean C1 should fall within the null mean ± 3·SD/√6 (0.502 ± 0.043). Otherwise the planted machinery is flagged as faulty and (B) is not interpreted.

## 5. Pre-specified classification of the cycle-1 negative

- **INFORMATIVE** (the instrument is sensitive, in the cycle-1 design, to HLA-strength signals): T-A DETECTED **and** planted power₀.₀₅ at ω = ∞ ≥ 10/12.
- **PARTIALLY INFORMATIVE:** either of
  - T-A DETECTED with planted power₀.₀₅(∞) of 6–9 out of 12;
  - T-A EQUIVOCAL with power₀.₀₅(∞) ≥ 6/12.
- **UNINFORMATIVE:** T-A NOT DETECTED, **or** power₀.₀₅(∞) ≤ 5/12.

**Calibrated bound (reported in all cases).**
- ω₈₀ = smallest grid ω with power₀.₀₅ ≥ 10/12.
- ω₅₀ = smallest grid ω with power₀.₀₅ ≥ 6/12.
- Each is reported with its realised carrier fractions, MH OR and mean C1 effect.

**Pre-declared interpretation.** If INFORMATIVE: C1 would have detected a T1D-associated exact-public-clonotype signal at least as TCR-readable as an A\*02:01 enrichment of ω₈₀ within cells. The cycle-1 negative argues against signals of that strength, **not** against weaker, private, motif-level or abundance-level signals.

## 6. Validity issues addressed

| Issue | How it is handled |
|---|---|
| Target defined by the strata | Excluded on principle (§2); chosen targets have within-cell variance share 0.81–0.87 |
| T1D/age/depth pathways | (A) 216-cell null and metric preserve target–T1D/age-band/stratum/depth-tertile association. (B) uses the exact cycle-1 null and margins. Residual within-band age or depth confounding of HLA carriage is not plausible biologically and is partly controlled by cells |
| Undetermined HLA | Kept in the partition but excluded from training, permutation and evaluation. In (B), weight 1. Counts are reported |
| Familial dependence | Pseudo-family groups are never split across folds. S4 robustness criterion (iv). Selection at α = 1e-4 needs roughly ≥ 9 enriched training carriers, so a single family cannot create a selected clonotype. Undetected relatives share HLA **and** clonotypes, so permutation p is approximate and probably anti-conservative. This is stated as a limitation |
| LD between loci | No allele-specific claims (§2) |
| Class imbalance | Rank metrics (AUC/sAUC) throughout |
| Multiplicity | Single primary target and single primary readout. Secondary targets are Holm-adjusted across 2. The planted curve is a calibration, not a test |
| Leakage | Selection uses training-fold target labels only; test-fold invariance is checked in `d11_check.py` |

## 7. Verification before execution (`d11_check.py`)

1. `one_cv_target(t, all-True)` reproduces `d05_common.one_cv` **exactly** (all score keys, nsel, folds) on synthetic labels.
2. Exact reproduction of saved D05 within-null record b = 0. The record contains permuted labels only, so this is not a new T1D readout.
3. Determined repertoires' scores are invariant to the target values of undetermined repertoires.
4. Changing test-fold labels leaves test-fold scores unchanged.
5. `perm_within` preserves per-cell counts and leaves undetermined repertoires untouched; `planted_label` margins are exact.
6. carriage() token logic is correct.
7. Timing of one representative unit.

## 8. Compute estimate and order

**Unit cost.** D05 measured about 24 s per both-arm CV run per worker with 4 forked workers, i.e. ≈ 6.5 s effective. Peak memory is about 6–7 GB with ≤ 4 workers.

**Runs.** 241 in total:
- T-A: 5 real + 100 null;
- planted: 54;
- T-B and T-C: 41 each.

That is ≈ 26 min of compute plus about 3 min of setup, i.e. **about 30 min**.

**Execution order** (priority if time runs short):
1. T-A real;
2. planted curve;
3. T-A null;
4. T-B;
5. T-C.

All nulls are checkpointed to JSONL in `/workspace/work/statistics/d11_out/` and are resumable. An incomplete null is reported as incomplete together with its actual B.

**Minimum for classification:** steps 1–3. If the T-A null stops at 40 ≤ B < 100, the actual B is used and disclosed.

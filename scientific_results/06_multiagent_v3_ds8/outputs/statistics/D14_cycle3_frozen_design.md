# D14 — Cycle 3 FROZEN DESIGN: sub-public CDR3β similarity families (H-B), calibration gate and pre-registered T1D decision rule

Agent: tcr-ma-statistics · Delegation D14 (attempt 14) · Investigation 20261203T170926Z_ma_scientific_2265 · run 20261204T143405Z_ma_scientific_13901 · Cycle 3 · 2026-12-04

**Freeze.** This file is frozen before any calibration run. Its sha256, together with the sha256 of every script, is recorded in the FIRST entry of `/workspace/work/statistics/d14_out/runlog.jsonl` (event `FREEZE`). The T1D readout script refuses to run if any hashed file has changed.

## 0. Disclosure of prior exposure (D12 §9 item 1)

**Already seen by Statistics and the Coordinator:**
- cycle-1 real-label results (D05, including the pre-specified S1–S6 and the exploratory sequence-level table);
- post hoc readouts of the saved D05 outputs (D10/D11 Part A);
- cycle-2 H-A results.

**Seen in D14 before this freeze. None of it is a T1D readout of the new representation.**
- Label-free build statistics (§2).
- Selection counts under a synthetic Bernoulli label independent of T1D: family index 89–114 rows/fold at α = 1e-4; exact index 38–55.
- The already-known D05 null record b = 0, reproduced exactly (C1 0.451).
- **Planting mechanics for one synthetic example** (`check.json` E_example_info: k = 10, ρ = 5, D = 12). Per family:
  - 37–56 witnesses;
  - family presence after the sub-public rule 12–31;
  - 2–7 member junctions reaching exact incidence ≥ 5.

  No score, selection outcome or detection result of any planted label was computed or viewed.

  *This mechanics observation changed the grid before the freeze:* the primary dispersion was raised from D = 12 to D = 16, so that planted members are predominantly sub-public (the H-B premise), and a low-dispersion contrast level (D = 4) was added. Disclosed as a pre-freeze design adaptation.

**Real T1D labels were used in D14 only:**
- as per-cell margins for within-cell permutation/planting (as in D11);
- inside `d11_common.setup`, which defines `y_t1d`.

## 1. Resources and feasibility (measured, label-free)

- **Hardware:** `nproc` = 2; RAM 9 GiB (8 available); swap 4 GiB, not relied on. All runs use 2 worker processes.
- **Build** (`d14_build.py` → `d14_out/build_summary.json`): 527 s total, maxrss 2.7 GB.

  | Step | Time |
  |---|---|
  | Parse + exact hash | 77 s |
  | Global exact incidence | 9 s |
  | Sub-public family keys | 295 s |
  | Bucketed family incidence (8 buckets) | 144 s |

- **Re-encoding equals D02 exactly:**
  - 51,505,452 unique canonical junctions;
  - identical incidence histogram 1..30;
  - identical per-repertoire canonical counts;
  - 2,115,252 junctions with incidence ≥ 5.
- **Instrument cost** (`d14_out/verify_fast.json`, batches of 8 labels): 1.14 s/label for the family instrument, 0.89 s/label for the exact comparator. Two workers.
  - Projected Part 2 compute: about 10–12 min.
  - **Pre-declared reduction rule:** if the null phase takes more than 10 min, the planted phase uses 24 instead of 48 replicates per level, keeping the k = 0 level at ≥ 24.

## 2. Hypothesis, representation and statistical unit

**Hypothesis H3 (D08 H-B, sharpened to be complementary to cycle 1).** Within the 108 cycle-1 covariate cells (age band × DR/DQ risk stratum × depth tertile), T1D repertoires carry more **sub-public CDR3β similarity families** than expected from their depth and architecture. These families must be selected as T1D-enriched in independent training folds.

A *sub-public* family is defined as follows:
- members are canonical junctions that are each present in < 5 repertoires, i.e. invisible to the cycle-1 exact index;
- members are grouped as Hamming-1 "star" families at one core position;
- the family as a whole is present in ≥ 12 repertoires.

Why this, rather than H-C or H-D:
- It is Biology's leading explanation of the cycle-1 null.
- It is the representation cycle 1 was structurally blind to (D12 §8: "uninformative about … private, similarity/motif-level" signals).
- By construction it uses **only** junctions outside the cycle-1 index, so any finding is new information rather than a re-reading of cycle 1.
- H-C's descriptors are partly pre-inspected with labels (D08).
- H-D is a relatedness question that needs no T1D readout.

**Representation** (`d14_enc.py`, `d14_build.py`; label-free; reads only `filename` from metadata):
- *Canonical junction:* D02 rule (20 standard aa, starts with C, ends with F/W).
- *Exact key:* 64-bit simple tabulation hash of (length, residues). The tables are seeded with PCG64(14140001). Equality with D02 was verified as above.
- *Family key:* the exact key with residue p replaced by a wildcard, for core positions 3 ≤ p < L−3 (the 3 germline-proximal residues are excluded at each end). Two junctions share a family key iff they have the same length and are identical except possibly at p.
  - This is a 1-wildcard star family (single-linkage Hamming ≤ 1 at a fixed position).
  - It is V/J-agnostic, because about 22 % of V calls are ambiguous (D08 confounder 6).
- *Sub-public rule:* a repertoire contributes a family key only through junctions with global exact incidence < 5.
  - This yields 58,260,705 junction occurrences (62.6 % of canonical occurrences) and 375,284,970 distinct family keys.
- *Family index:* family keys with global incidence ≥ **12**, giving 2,414,909 families and 39,826,800 non-zeros. Two label-free reasons for this threshold:
  1. Compute: the nnz budget is ≤ 40 M, comparable to the cycle-1 index (34.9 M).
  2. Testability: with the 5-fold training size (~726) and positive fraction ≈ 0.33, a family needs about ≥ 9 training carriers, even if all are positive, to reach Z > 3.72 (α = 1e-4). Global incidence ≥ 12 corresponds to about ≥ 9.6 training carriers. Excluded families could rarely, if ever, be selected.
- *Depth/architecture measure:* d_i = n_sub_i, the number of sub-public canonical junctions in repertoire i (label-free). Quantiles: 29,610 / 51,239 / 63,744 / 76,969 / 113,285.
- *Global (all-908) label-free filters:* the member-incidence < 5 rule and the family-incidence ≥ 12 rule. These are transductive but label-free, the same status as the cycle-1 global incidence ≥ 5 index.

**Statistical unit:** the repertoire (n = 908). Labels are repertoire-level. Pseudo-family groups (D02) are never split across folds.

## 3. Instrument (machinery held fixed from cycle 1; only the feature matrix changes)

Code: `d14_common.py`, `d14_fast.py`.

Per training fold:
- Candidate rows: training incidence ≥ 5.
- Selection: one-sided continuity-corrected CMH Z, strata = the 108 cells, using **training labels only**. Formulas are verbatim from `d02_core.fold_stats` (C part).
- Selected rows: Z > isf(α_sel).
  - **Primary α_sel = 1e-4** (as cycle 1).
  - Secondary α_sel = 1e-3.
- **Held-out score:** O/E burden, log((hits + 0.5)/(E + 0.5)), where E_i = Σ_j [1 − (1 − f_j)^(d_i/d̄_train)] and f_j is the training incidence fraction.

**Partition:** a fixed, **label-free** 5-fold partition, `StratifiedGroupKFold(5, shuffle=True, random_state=SEED14 + p)`, stratified on cell id with pseudo-family groups.
- **p = 0** is used for the null, the calibration and the primary readout. p = 1..4 are robustness readouts.
- *Change versus cycle 1:* D05 used per-seed label-stratified partitions. Here the partition no longer depends on any label. This removes the m-vi transductive property and makes the within-cell permutation test exact conditional on the partition.

**Verified equivalences** (`d14_out/check.json`, `verify_fast.json`):
- (A) The index builder reproduces the `d02_core.Index` arrays exactly.
- (B) The lean C-arm CV reproduces the saved D05 within-null record b = 0 exactly: |Δ| = 0 on sAUC_all/sAUC_S4/AUC at three alphas, identical nsel, 266 flipped labels.
- (C) Splitting the index into row blocks leaves the scores unchanged.
- (D) Training statistics are invariant to test-fold labels.
- (E) Planted labels have exact T1D per-cell margins.
- The batched, label-vectorised implementation equals the per-label reference on the same folds: max |Δscore| = 0, identical nsel, for the family and exact instruments, synthetic and planted labels.

D12 item 6's "invariance to values assigned to missing/undetermined covariates" has no counterpart here. No target is undetermined, and missing covariates enter only through the inherited 108-cell definition (R0 stratum), unchanged from cycle 1.

## 4. Conditioning set and what it removes by construction (D12 §9 item 7)

The conditioning set is unchanged from cycle 1: the 108 cells (6 age bands × 6 DR/DQ risk strata × 3 depth tertiles of n_rows), used for both selection (CMH) and evaluation (within-cell sAUC). Margins and permutation scheme are identical to cycle 1. Nothing was tuned on any readout.

**Removed by construction:**
- T1D association that runs through the DR/DQ risk stratum, including families common to risk-haplotype carriers whether or not they have disease;
- between-band age effects;
- coarse depth.

The O/E expectation additionally removes the depth/architecture-driven expected family presence (d_i = n_sub_i).

**Retained:**
- disease-specific family excess **within** a risk stratum (for example an HLA-restricted family present in patients but not in risk-matched relatives);
- residual within-band age effects;
- class I, DP and non-risk DR/DQ structure;
- relatives' family sharing.

## 5. Architecture/size-matched control and leakage controls

**A1 — matched random-family control** (computed in every null run and in the readout):
- In each fold, for each selected family, draw a random candidate family with the **identical training incidence count**.
- Score these with the same O/E formula.
- Its within-cell sAUC versus the label is compared with its own null (two-sided).
- If T1D repertoires simply have more near-neighbour families than their depth predicts (D08's critical architecture confounder), A1 departs from its null.

**A2 — continuous adjustment:** C2-type logistic regression using the D05 adjustment matrix (age spline, sex, log rows, log templates, batch proxy, HLA stratum and risk-allele carriage, NA flag), plus log n_sub, clonality and a clonality-missing indicator. Effect = OR per SD of the primary score, with an LRT.

**Leakage controls:**
- selection uses training-fold labels only (check D);
- the partition is label-free;
- the representation is built without labels;
- group-disjoint folds are asserted in every fold;
- study group is never a feature (used only for descriptive subgroup sAUC).

## 6. Within-cell permutation null (own null; D12 §9 item 5)

- B = 200 within-108-cell permutations of the T1D label for calibration, extended to **B = 1000** before the T1D readout.
- Seed for b: SEED14 + 10000 + b (SEED14 = 20261214).
- Each permuted label is run through **both** instruments (family and exact comparator), so the nulls are paired. Each record also stores the A1 control.
- The permutation keeps the T1D per-cell counts exactly, and this is asserted.
- p = (1 + #{null ≥ obs})/(B + 1).
- **Shared-null dependence:** all calibration replicates are judged against the same 200 null records, so their outcomes are weakly dependent and the critical value carries Monte-Carlo error.

## 7. Planted calibration model (feature-space planting; D12 §9 item 2)

Planting happens only in derived in-memory representations. `/workspace/data/ds8/` is never modified.

**Pseudo-label:** for replicate (l, j), y′ is a within-108-cell permutation of the T1D label, with exact T1D margins (seed SEED14 + 60000 + 1000·l + j). The same RNG then plants the families.

**Planted families:** k synthetic families, each a 1-wildcard star of D member junctions.
- Witness probability for repertoire i: π_i = 1 − exp(−λ_{y′_i} · n_sub_i / mean(n_sub)).
  - λ0 = −log(1 − q0), so the negative witness rate at mean depth is q0.
  - λ1 = ρ·λ0.
- Each witness carries one member, drawn uniformly from D.
- **Exact layer:** a member becomes an exact column if its incidence is ≥ 5. Witness ncanon increases by 1.
- **Family layer (sub-public rule):**
  - the family key is present in witness i only if i's member has incidence < 5;
  - the key becomes a family column if that presence count is ≥ 12;
  - n_sub increases by 1 for each sub-public member;
  - a member's keys at other positions have incidence < 5 < 12 and never enter the index.
- **Stylised assumptions:**
  - no collisions with real junctions or keys;
  - families are independent;
  - one member per witness;
  - uniform member choice;
  - single-position star families (the case most favourable to this representation);
  - depth-dependent witnessing.

**Grid** (q0 = 0.02 throughout; 48 replicates per level, subject to the §1 reduction rule):

| Level | k | ρ | D | Role |
|---|---|---|---|---|
| L0 | 0 | — | — | Calibration (k = 0 ≡ ω = 1) |
| L1 | 10 | 3 | 16 | Weak |
| **L2** | **10** | **5** | **16** | **GATE level** (a few dispersed families, moderate per-family enrichment) |
| L3 | 30 | 3 | 16 | Many weak families |
| L4 | 30 | 5 | 16 | Strong |
| L5 | 10 | 5 | 4 | Low-dispersion contrast: members mostly ≥ 5, visible to the exact layer, lost to the sub-public layer |

**Readouts for each level** (both instruments evaluated on the identical planted replicate):
- power at one-sided p < 0.05, against the instrument's own null (B = 200), with Clopper–Pearson 95 % CI;
- mean sAUC and effect;
- S4 and α = 1e-3 variants;
- planted families selected per fold;
- oracle within-cell sAUC of the true witness count;
- paired McNemar comparison.

**Cycle-1 comparator:** the exact public-clonotype instrument (cycle-1 index, incidence ≥ 5, depth = ncanon) under the same machinery, partition and planting. It differs from the D05 C1 run only in using the label-free fixed partition. Its null is paired, B = 200.

## 8. GATE (evaluated literally by `d14_summarize.py`)

| Criterion | Requirement |
|---|---|
| **G0 implementation** | All checks in §3 pass; null records unique, all with 298 positives, all finite |
| **G1 calibration** | At L0 (n ≥ 12), the Clopper–Pearson 95 % CI of the family instrument's rejection rate at p < 0.05 contains 0.05. Comparator calibration is reported alongside |
| **G2 sensitivity** | At L2, the family instrument's power at p < 0.05 has CP 95 % **lower bound ≥ 0.50** |
| **G3 material gain over cycle 1** | At L2, family CP lower bound > exact-comparator CP **upper** bound (non-overlapping CIs) |

**GATE = PASS iff G0 ∧ G1 ∧ G2 ∧ G3.** No other quantity enters the gate.

Power at ω = ∞ (or any infinite-effect level) is not used. L1, L3, L4 and L5 are descriptive curve points.

What the gate does **not** establish: that real T1D signals, if any, have this architecture, or that the stylised assumptions of §7 hold.

## 9. Pre-registered T1D decision rule (to be run only by a later delegation, only if GATE = PASS)

**Commands, in this order** (after the coordinator verifies the freeze):
1. `"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/d14_run.py null 1000`
   - Extends the paired null from 200 to 1000 records with the same seeds and code.
2. `"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/d14_t1d_readout.py`
   - Output: `d14_out/readout_T1D.json`.
   - It asserts GATE = PASS, design and code sha256 equal to the FREEZE entry, and ≥ 1000 unique null records.

**§9.1 Primary P1.** Family instrument, partition p = 0, α_sel = 1e-4, O/E score.
- Statistic: within-108-cell sAUC of the T1D label.
- Test: one-sided permutation p against the B = 1000 within-cell null, at **α = 0.05**.
- Effect = obs − null mean.
- One-sided 95 % upper bound on the effect = obs − q05(null).

**§9.2 Secondary readouts** (3 tests, Holm across the 3):
- S4: one-per-pseudo-family sAUC vs its null;
- α_sel = 1e-3 sAUC vs its null;
- A2 adjusted one-sided LRT.

**§9.2b Control and robustness:**
- A1 control: two-sided p vs its null.
- R: mean P1-type sAUC over partitions p = 1..4 minus the p = 0 null mean.

**§9.3 Descriptive only (no test):**
- exact-comparator sAUC under the same partition (a re-readout of the cycle-1 representation; disclosed as such);
- within-cell sAUC of T1D vs CTRL, vs FDR and vs SDR;
- nsel per fold.

**§9.4 Verdict mapping (applied in this order):**
1. P1 p ≥ 0.05 → **WEAKENS H-B (calibrated)**.
   - Report the effect upper bound.
   - Report the calibrated sensitivity statement: planted signals at levels where family power had CP lower bound ≥ 0.8 would very probably have been detected, and levels with lower power are not excluded.
2. P1 p < 0.05 and A1 two-sided p < 0.05 → **INCONCLUSIVE — architecture**. The association cannot be attributed to selected families rather than generic family-burden architecture.
3. P1 p < 0.05, effect ≥ 0.03, S4 effect ≥ 0.02, and R ≥ 0.02 → **SUPPORTS H-B (exploratory, discovery data only)**.
4. Otherwise → **INCONCLUSIVE — fragile**.

Secondary Holm p-values and A2 are reported. They do not change the verdict, except that a SUPPORTS verdict with A2 Holm p ≥ 0.05 must be described as "not robust to continuous covariate adjustment".

**§9.5** No family list is produced in the readout. A family-level follow-up (for example fold-stable families) needs a new pre-specification and must not claim antigen specificity.

**§9.6** If GATE = FAIL, no T1D readout under this design. The gate failure is recorded as an informative feasibility result.

## 10. Pre-stated limitations (D12 §9 item 9)

1. Comparators are FDR-dominated: about 77 % of within-cell pairs. T1D-vs-CTRL power is low.
2. Undetected familial dependence makes permutation p-values approximate and possibly anti-conservative. Relatives can share whole families, so this threat is larger than in cycle 1 (D08). S4 covers detected clusters only.
3. HLA provenance is unverified. It affects the DR/DQ stratum used for conditioning.
4. Discovery data only, with multiple cycles run on the same data, so any positive is exploratory.
5. The global label-free filters (member incidence < 5; family incidence ≥ 12) are transductive in the same way as cycle 1.
6. Presence only: `templates` are not used. Families are V/J-agnostic.
7. The planting model is stylised (§7). Families spanning several positions, or with skewed member usage, are not calibrated.
8. The sub-public rule makes the instrument blind to families whose members are moderately public. L5 quantifies this.

# D14 Part 2 — Cycle-3 calibration of the sub-public similarity-family instrument, and literal GATE evaluation

Agent: tcr-ma-statistics · Delegation D14 (attempt 14) · Investigation 20261203T170926Z_ma_scientific_2265 · run 20261204T143405Z_ma_scientific_13901 · Cycle 3 · 2026-12-04

**Design:** `/workspace/results/statistics/D14_cycle3_frozen_design.md`, sha256 `e061c06c6c1853902a15fa94c377e5af2847f77a3c5f5564947159d739bd6817`, frozen 2026-12-04T15:26:33Z (first entry of `d14_out/runlog.jsonl`, together with 13 script hashes).

**Execution status: Part 2 COMPLETE.**
- Null: 200/200.
- Planted: 6 levels × 48/48.
- No real-T1D readout of the new representation was computed. The T1D label entered only as per-cell margins: every evaluated label is a within-108-cell permutation of it, with or without planted families.

## Result in one line

**GATE = FAIL.**
- G0 implementation: PASS.
- G1 calibration: PASS.
- **G2 sensitivity: FAIL.** Family-instrument power at the gate level was 11/48 = 0.23 (Clopper–Pearson 95 % CI 0.12–0.37); the requirement was a lower bound ≥ 0.50.
- G3 gain over the cycle-1 comparator: PASS, narrowly (family CP lower 0.120 > exact CP upper 0.111).

Under frozen design §9.6, **no T1D readout of this instrument may be run**. The failure is recorded as an informative feasibility result.

## 1. Execution log (UTC; 2 CPUs, 9 GiB RAM)

| Step | Time | Wall | Status |
|---|---|---|---|
| Label-free build (pre-freeze) | 14:50–14:59 | 527 s | complete (`build_summary.json`) |
| Structural checks A–E (pre-freeze) | ~15:03–15:06 | 174 s | all PASS (`check.json`) |
| Batched-implementation verification (pre-freeze) | 15:08–15:22 | 2 runs | PASS; first run memory-bound and rewritten |
| **FREEZE** | **15:26:33** | — | runlog entry 1 |
| Re-verification on frozen code | 15:26:47–15:29:07 | 142 s | PASS (`verify_fast.json`; **not logged in runlog**, see §7) |
| Null, B = 200, paired, both instruments | 15:29:11–15:34:44 | 333 s | 200/200 complete; runlog entries 2–3 |
| Planted grid, 6 levels × 48 replicates, both instruments | 15:34:55–15:41:30 | 395 s | 288/288 complete; runlog entries 4–5 |
| Summary + gate (`d14_summarize.py`) | 15:41 | < 10 s | `calibration_summary.json` |

- **Total compute for Parts 1–2:** about 40 min.
- **Seeds:** SEED14 = 20261214.

| Use | Seed |
|---|---|
| Null b | SEED14 + 10000 + b |
| Control RNG (family / exact) | SEED14 + 30000 + b / SEED14 + 40000 + b |
| Planted (l, j) | SEED14 + 60000 + 1000·l + j |
| Partition p = 0 | SEED14 |
| Tabulation tables | PCG64(14140001) |

- **Reduction rule:** not triggered (null phase 5.5 min < 10 min), so 48 replicates per level were used.

## 2. Structural checks (D12 §9 item 6)

All passed; G0 = PASS.

| Check | Result |
|---|---|
| Re-encoding vs D02 | 51,505,452 unique canonical junctions; identical incidence histogram 1..30; identical per-repertoire canonical counts; 2,115,252 junctions with incidence ≥ 5 |
| (A) Exact index builder | Arrays identical to `d02_core.Index` |
| (B) Reference-pipeline equivalence | Saved D05 within-null record b = 0 reproduced exactly: |Δ| = 0 for sAUC_all/sAUC_S4/AUC at α = 1e-3/1e-4/1e-5; identical nsel; 266 flipped labels |
| (C) Row-block (parts) equivalence | Identical scores |
| (D) Test-fold label invariance | Training statistics unchanged when test-fold labels are flipped |
| (E) Planted labels | Exact T1D per-cell margins; planted columns respect incidence rules |
| Batched vs per-label reference | Max |Δscore| = 0 and identical nsel, for family and exact, on synthetic and planted labels; re-run on the frozen code |
| Null integrity | 200 unique b; every null label has 298 positives; all values finite |
| Pseudo-family groups | Never split across folds (asserted in every fold) |

## 3. Own within-cell permutation null (B = 200, paired labels)

| Instrument / readout | Mean | SD | q95 | Max |
|---|---|---|---|---|
| **Family, α_sel 1e-4, sAUC_all (P1-type)** | 0.498 | 0.031 | 0.552 | 0.574 |
| Family, 1e-4, sAUC_S4 | 0.499 | 0.032 | 0.553 | 0.580 |
| Family, 1e-3, sAUC_all | 0.498 | 0.036 | 0.555 | 0.583 |
| Exact comparator, 1e-4, sAUC_all | 0.499 | 0.037 | 0.564 | 0.623 |
| A1 control (family), 1e-4, sAUC_all | 0.498 | 0.029 | 0.543 | 0.582 |

**Selected rows per fold under the null:**
- family: 65.1 at 1e-4 and 784 at 1e-3;
- exact: 42.8 at 1e-4. This agrees with the D05 within-null value of 42.3, an independent consistency check of the fixed-partition comparator.

All calibration replicates are judged against these same 200 records, so their outcomes are weakly dependent and the critical value has Monte-Carlo error. The p floor is 1/201.

## 4. Calibration (k = 0; ≡ ω = 1), 48 replicates

| Instrument | Rejections at p < 0.05 | CP 95 % | Mean sAUC (null mean) |
|---|---|---|---|
| Family (P1-type) | 4/48 = 0.083 | 0.023–0.200 | 0.503 (0.498); z of mean = +1.04 |
| Exact comparator | 4/48 = 0.083 | 0.023–0.200 | 0.508 (0.499) |

**G1 = PASS**: the CI contains 0.05. The comparator is calibrated too. The point rate of 0.083 is compatible with 0.05 but could hide mild anti-conservatism of up to about 0.2, which 48 replicates cannot exclude.

## 5. Planted calibration curve

Settings: q0 = 0.02; 48 replicates per level; both instruments on identical planted replicates. Power is at one-sided p < 0.05 against the instrument's own null. The primary key is α_sel = 1e-4, sAUC over 108 cells.

| Level (k, ρ, D) | Oracle sAUC* | Witnesses per family (pos) | Family presence after sub-public rule | **Family power** (CP 95 %) | Family effect | Planted families selected/fold (family) | **Exact power** (CP 95 %) | Exact effect | Exact cols/family | McNemar (fam-only / exact-only, p) |
|---|---|---|---|---|---|---|---|---|---|---|
| L0 (0, –, –) | — | — | — | 4/48 (0.02–0.20) | +0.005 | — | 4/48 (0.02–0.20) | +0.009 | — | 4/4, 1.0 |
| L1 (10, 3, 16) | 0.642 | 30.6 (18.7) | 26.8 | 2/48 (0.01–0.14) | +0.002 | 0.17 of 10 | 1/48 (0.00–0.11) | −0.005 | 0.70 | 2/1, 1.0 |
| **L2 (10, 5, 16) GATE** | 0.741 | 42.1 (30.4) | 30.8 | **11/48 = 0.23 (0.12–0.37)** | +0.024 | 1.32 of 10 | **1/48 (0.00–0.11)** | −0.005 | 2.02 | 11/1, **0.006** |
| L3 (30, 3, 16) | 0.773 | 30.6 (18.8) | 26.7 | 3/48 (0.01–0.17) | +0.009 | 0.46 of 30 | 0/48 (0.00–0.07) | −0.001 | 0.72 | 3/0, 0.25 |
| L4 (30, 5, 16) | 0.892 | 42.3 (30.3) | 30.9 | **25/48 = 0.52 (0.37–0.67)** | +0.056 | 3.83 of 30 | 3/48 (0.01–0.17) | +0.005 | 2.04 | 24/2, < 1e-5 |
| L5 (10, 5, **4**) contrast | 0.747 | 42.2 (30.4) | **0.19** | 3/48 (0.01–0.17) | +0.005 | 0 | 3/48 (0.01–0.17) | +0.010 | 3.95 | 3/3, 1.0 |

\*Oracle sAUC: within-cell sAUC of the true number of planted families witnessed, against the pseudo-label. It is descriptive and depends on the planted truth only.

**Pre-specified variants (descriptive).**

| Readout | L2 | L4 |
|---|---|---|
| Family S4 (one per pseudo-family) | 10/48 (0.10–0.35) | 25/48 |
| Family α_sel = 1e-3 | 8/48 (0.08–0.30) | 15/48 (0.19–0.46) |
| Exact α_sel = 1e-3 | 3/48 | 8/48 |

The looser selection threshold is *less* sensitive for the family instrument: null selections rise from 65 to 784 per fold and dilute the burden.

## 6. Literal gate evaluation (frozen §8; `d14_out/calibration_summary.json` → `gate`)

| Criterion | Value | Requirement | Result |
|---|---|---|---|
| G0 implementation | all checks and integrity conditions true | all true | **PASS** |
| G1 calibration (L0, n = 48) | 4/48, CP 0.023–0.200 | CI contains 0.05 | **PASS** |
| G2 sensitivity (L2) | 11/48, CP lower **0.120** | CP lower ≥ 0.50 | **FAIL** |
| G3 gain vs cycle-1 comparator (L2) | family CP lower 0.120 vs exact CP upper 0.111 | lower > upper | **PASS** (margin 0.009) |
| **GATE** | | G0 ∧ G1 ∧ G2 ∧ G3 | **FAIL** |

**Consequence (frozen §9.6).** The pre-registered T1D readout (`d14_t1d_readout.py`) must not be run. That script asserts GATE = PASS and would refuse to run. It was **not** executed in any mode in D14, including dry-run, so its code path is untested.

## 7. Deviations and disclosures

1. **Pre-freeze design adaptation** (already disclosed in design §0). Planting mechanics observed for one example at D = 12 (witness and presence counts only, no performance) led to raising D to 16 and adding the L5 contrast before the freeze.
2. **Post-freeze re-verification not in the runlog.** `d14_verify_fast.py` was re-run on the frozen code at 15:26:47–15:29:07Z. The run is evidenced only by the `verify_fast.json` file time and this report. This repeats D12 m-vii's gap for a check script; the calibration runs themselves are logged with design and code hashes. The pre-freeze verification, before the A1-control branch was added, was likewise not logged.
3. **Partition protocol differs from cycle 1** (pre-declared in design §3). The fixed label-free partition replaces D05's per-seed label-stratified partitions. The comparator is therefore "cycle-1 representation and selection/score under the cycle-3 partition protocol", not the literal D05 C1 run. Its null nsel (42.8/fold) matches D05's (42.3).
4. **One display-only script added after the freeze:** `d14_print_summary.py`. It reads `calibration_summary.json` and is not part of any computation.
5. No other deviation. The grid, replicate counts, seeds and gate were applied as frozen.

## 8. Observations, then interpretation (requires Reviewer/Biology review)

**Observations.**
- **(i)** The sub-public family instrument is calibrated and detects dispersed planted families that the exact-clonotype instrument cannot:
  - L2: 11/48 vs 1/48 (paired McNemar p = 0.006);
  - L4: 25/48 vs 3/48.
- **(ii)** Its absolute sensitivity is low.
  - About 50 % power (0.52, CI 0.37–0.67) needs about **30** dispersed families, each witnessed in about 30 of 298 positives (≈ 10 %) at 5× the negative rate (L4; oracle sAUC 0.89).
  - With 10 such families (L2), power is 0.23.
  - At ρ = 3, power is at null level for both 10 and 30 families.
- **(iii)** The bottleneck is **per-family selection at α_sel = 1e-4**.
  - Only 13 % of planted families are selected per fold, at both L2 and L4.
  - Each selected family has to compete with about 65 null-selected families in the burden score.
  - Loosening to α_sel = 1e-3 lowers power.
- **(iv)** At low dispersion (L5, D = 4):
  - the sub-public layer is blind by construction (family presence 0.19);
  - the exact layer is also at null level (3/48), even though the planted families yield about 4 exact columns each with about 10 witnesses.
  - So 10 four-member families at ρ = 5 are invisible to **both** instruments under this select-then-burden machinery.
- **(v)** Oracle signal strength is not comparable across architectures. In D11, the exact instrument reached 8/12 at an oracle-type contrast of about 0.6 for A\*02:01, which is carried by hundreds of correlated clonotypes. Here an oracle of 0.74 concentrated in 10 dispersed families gives exact power 1/48. Detectability depends on how many features carry the signal, not on the total signal.

**Interpretation.**
- The new representation removes the cycle-1 instrument's structural blindness to dispersed families: G3 passes, and the McNemar comparisons agree.
- The frozen gate required more than that: a CP lower bound ≥ 0.5 at a "few moderately enriched families" setting. The instrument does not meet it.
- A null T1D readout with this instrument would therefore exclude only strong, many-family H-B architectures, of the order of L4 or stronger, at roughly coin-flip power. That is why the pre-registered rule withholds the readout.
- **This is not evidence about T1D.** No T1D readout of this representation exists.

## 9. Uncertainty and limitations

1. **Precision.**
   - With 48 replicates per level, power CIs are ±0.12–0.15.
   - G3 passes by a margin of 0.009 in CP bounds: fragile, though the paired McNemar test (p = 0.006) supports the direction.
   - The null of B = 200 is shared across replicates (Monte-Carlo error in the critical value ≈ 0.552).
2. **The planting model is stylised** (design §7):
   - single-position star families;
   - uniform member usage;
   - one member per witness;
   - independent families;
   - no collision with real sequences.

   Real epitope-specific families spanning several positions would split across several family keys, which would lower sensitivity further. Skewed member usage would push members above incidence 5 and out of the sub-public layer.
3. **The gate level and the 0.50 threshold are design choices,** fixed before any calibration outcome was seen. A different gate level would have produced a different verdict. The curve (§5) is the substantive result.
4. **Inherited limits** (design §10): FDR-dominated comparators, undetected relatedness, unverified HLA provenance, discovery data only, transductive label-free global filters.

## 10. Recommended next step (proposal; Coordinator decision)

1. **Record cycle 3 as:** "representation built, frozen, calibrated; GATE FAIL; no T1D readout".
   - The informative content is the calibrated sensitivity curve.
   - Select-then-burden at α = 1e-4 has low sensitivity to dispersed-family signals carried by ≤ 10–30 families, in either representation.
   - The sub-public family representation materially improves on exact matching for dispersed families.
2. **Reviewer check (recommended before any redesign):**
   - the planting model and the witness/dispersion parameterisation;
   - the fixed-partition change;
   - the literal gate evaluation;
   - the unlogged post-freeze re-verification.
3. **If another cycle is justified:** the evidence points to the **selection step**, not the representation, as the limiting factor.
   - A selection-free or soft-weighted family score is a concrete candidate: for example, training-fold shrunken log-odds weights over all candidate families, or a within-cell permutation-calibrated kernel/similarity statistic.
   - It would need a new freeze and a new gate on the same planting model.
   - The existing representation, paired null machinery and planted-replicate generator make this cheap: about 10–15 min of compute.
   - It must not be tuned against any T1D readout. None exists for this representation, which keeps that option clean.

## 11. Artifacts

**Reports** (`/workspace/results/statistics/`):
- `D14_cycle2_correction_addendum.md`
- `D14_cycle3_frozen_design.md`
- this file

**Scripts** (`/workspace/work/statistics/`):
- `d14_enc.py`, `d14_build.py`, `d14_feas_time.py`
- `d14_common.py`, `d14_fast.py`
- `d14_check.py`, `d14_verify_fast.py`, `d14_freeze.py`
- `d14_run.py`, `d14_summarize.py`, `d14_print_summary.py`
- `d14_t1d_readout.py` (frozen, **not executed**)

**Outputs** (`/workspace/work/statistics/d14_out/`):
- `runlog.jsonl` (FREEZE entry plus 4 run entries)
- `feas_time.json`, `build_b1.json`, `build_b3.json`, `build_summary.json`, `fam_inc_hist.npy`
- `check.json`, `verify_fast.json`
- `null.jsonl` (200), `planted.jsonl` (288)
- `calibration_summary.json` (incl. `gate`)

**Derived cache** (`/workspace/work/statistics/d14_cache/`; label-free):
- `h/` (per-repertoire exact hashes)
- `k/` (per-repertoire sub-public family keys, 4.0 GB; `h/` is 0.7 GB; the remaining files are 0.85 GB)
- `exact_U.npy`, `exact_C.npy`
- `fam_hash.npy`, `fam_indptr.npy`, `fam_indices.npy`

Inherited files and `/workspace/data/ds8/` were read only.

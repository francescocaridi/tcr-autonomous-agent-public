# D19 Part 1 — Cycle-4 exploratory diagnosis of the cycle-3 L2 power loss (D17 g2)

Agent: tcr-ma-statistics · Delegation D19 (attempt 19) · Investigation 20261203T170926Z_ma_scientific_2265 · run 20261204T194049Z_ma_scientific_16707 · 2026-12-04

**Status: COMPLETE. EXPLORATORY** (development replicates only).

What this analysis used:
- **Labels:** within-108-cell permutations of the T1D label (development null) and such permutations with planted synthetic families (development planted). The real T1D label entered only through its per-cell margins.
- **No real-T1D readout** of any representation was computed.

What it found:
- **Main finding:** the L2 loss is dominated by *locating* the planted families among 2.41 M candidates. Dilution, continuity correction and representation loss are secondary.
- **Candidate instruments:** none of the **9** candidate instruments evaluated on development replicates improved on the cycle-3 instrument at L2.

## 1. Design of the diagnosis

**Engine** (`/workspace/work/statistics/d19_common.py`). It imports the inherited `d14_common`, `d14_fast`, `d11_common` and `d02_core` read-only and edits none of them.

One pass per label computes the U and V of the continuity-corrected 108-cell CMH. The formulas are copied from `d14_fast.BatchInstrument.fold_Z`, over the 5 fixed label-free folds (partition p = 0) plus one global pseudo-fold (all 908).

From this single pass it derives:
- **the cycle-3 production score.** Verified identical to `d14_fast.BatchInstrument.run`: max |Δ| = 0 on the first development null batch.
- **decomposition arms** (§3);
- **9 candidate statistics** (§4).

**Development seeds.** SEED19 = 20261219.
- Development null b: SEED19 + 100000 + b (b = 0..63).
- Development planted (l, j): SEED19 + 200000 + 1000·l + j.
- These are disjoint from all cycle-3 seeds (SEED14 = 20261214 + 10000…66047) and from any future confirmation range.

**Runs.**
- Logged with code sha256 in `/workspace/work/statistics/d19_out/devlog.jsonl`: `d19_dev.py null 64`; `planted 48 2`; `planted 16 4`; `planted 16 10 11 12 13 14`.
- Not logged in devlog (display/summary only, hashed in the decision entry): `d19_dev_summarize.py`, `d19_dev_print.py`.

**Wall time:** null 127 s; L2 103 s; L4 57 s; extension 153 s.

**Outputs:** `/workspace/work/statistics/d19_out/dev_null.jsonl` (64), `dev_planted.jsonl` (48 + 16 + 5 × 16), `dev_summary.json`.

**Planting levels:**
- L2 and L4 reproduce the cycle-3 planting model exactly (`d14_common.plant`).
- Levels 10–14 form a descriptive extension, added **after** viewing the L2/L4 development summary. They characterise sensitivity outside the gate and played no part in choosing a candidate (§5).

**Power** is the rate of one-sided p < 0.05 against the 64 development null records. With B = 64 the p floor is 1/65, the critical values are coarse, and every power figure here is approximate.

## 2. Conditioning efficiency (T1D per-cell margins only; label-margin quantity, no TCR readout)

| Quantity | Value |
|---|---|
| Within-cell label variance / marginal label variance | **0.727** |
| Occupied cells | 106 |
| Single-class cells (all T1D or all non-T1D) | **33** cells holding **152** repertoires (16.7 %). These contribute nothing to CMH selection or to within-cell sAUC |

## 3. Decomposition of the L2 loss (k = 10, ρ = 5, D = 16, q0 = 0.02; 48 development replicates)

**Reference:** within-cell sAUC means; development production null mean 0.494, q95 0.551.

| Arm (what it isolates) | Mean sAUC | Δ vs previous row | Fraction > production-null q95 |
|---|---|---|---|
| Oracle: true witness count (42.5 witnesses/family; all data) | 0.743 | — | 1.00 |
| Oracle: indexed sub-public presence count (30.4/family) — **representation loss** | 0.700 | −0.043 | 1.00 |
| CV O/E burden on **all** planted columns, no null selections (oracle selection) — scoring/CV cost | 0.709 | +0.009 | 1.00 |
| Oracle selection **plus** the ≈ 66 null-selected families per fold — **dilution without selection loss** | 0.630 | −0.079 | 1.00 |
| Only the planted families actually selected (1.28 of 10 per fold), no nulls — **selection loss** | 0.546 | −0.163 vs oracle selection | 0.46 |
| Production: selected planted + null selections (cycle-3 instrument) — **dilution given selection** | 0.526 | −0.020 vs previous | 0.21 |

### Per-family information (2,400 planted family × training-fold units)

**Training carriers:** 24.3 per family, of which 17.6 positive.

| Per-family Z variant | Mean (SD) | Fraction > isf(1e-4) = 3.72 | Null selections per fold (nominal 241.5) |
|---|---|---|---|
| 108-cell CMH, continuity-corrected (production) | 2.65 (0.97) | 0.128 | 64.9 |
| 108-cell CMH, no continuity correction | 2.91 | 0.201 | 319.8 |
| Unstratified CMH, continuity-corrected | 3.99 (1.06) | 0.603 | 262.3 |
| Full data (908), 108-cell, continuity-corrected | 3.08 | 0.256 | 83 (global count) |

L4 (16 replicates) gives the same picture: 30 families; Z_cc108 mean 2.67; 3.58 planted selected per fold; O_all 0.870, O_all + null 0.789, O_sel 0.584, production 0.545.

### Reading (exploratory)

**(i) Dominant loss: locating the families.**
- Selecting 13 % of planted families costs about 0.16 sAUC.
- Even the selected-only arm, with no null selections at all, reaches only 0.55 (46 % above the null q95).
- The cause is per-family within-cell information. Mean training Z is 2.65, about one SD below the 3.72 threshold.

**(ii) Within-cell conditioning.**
- Moving from unstratified to the 108-cell CMH costs about 1.3 Z units: 3.99 → 2.65, of which 0.26 is the continuity correction.
- Part of this is information discarded **by design**. The planted pseudo-labels carry T1D's cell margins, so the unstratified Z includes between-cell association (age band, DR/DQ stratum, depth) that is confounded in real data.
- Part reflects the 0.727 variance ratio and the 152 repertoires in single-class cells.
- None of it can be recovered without changing the conditioning set (D17 g7).

**(iii) Continuity correction.**
- It makes selection conservative: 65 null selections per fold against 241 nominal.
- Removing it raises planted selection from 13 % to 20 %, but multiplies null selections by 4.9 (320 per fold, mildly anti-conservative from sparse-count discreteness).
- Cycle 3 showed that more null selections lower power (α_sel = 1e-3). Removing the correction is not an obvious gain.

**(iv) Dilution and representation are secondary at L2.**
- Dilution given selection: −0.02.
- Dilution without selection loss: −0.08.
- Representation (sub-public rule): −0.04 oracle sAUC, with 29 % of witnesses lost.

**(v) Oracle ceiling is high.** The signal is present in the representation (0.70) but cannot be located at n = 908 among 2.41 M families.

## 4. Candidate instruments evaluated on development replicates (disclosure: **9 candidates**)

All 9 use the same 108-cell conditioning and their own within-cell permutation null (development B = 64).

**K1–K4 (adjusted).** Global, all-908 within-cell tail statistics on a depth/architecture-adjusted score:
- U′_j = Σ_i r_i (x_ij − e_ij), where:
  - r_i = within-cell centred label;
  - e_ij = 1 − (1 − c_j/N)^(m_i/m̄);
  - m_i = label-free number of indexed families present in repertoire i.
- Z′ = (U′ − 0.5)/√V.
- Statistics:
  - K1 = #{Z′ > 3.72};
  - K2 = #{Z′ > 4.26};
  - K3 = #{Z′ > 4.75};
  - K4 = Σ (Z′ − 3.72)₊.

**K1u–K4u.** The same statistics on the unadjusted global Z.

**K5.** CV Z-weighted O/E burden: rows with training Z > 3.09, weight Z − 3.09, within-cell sAUC.

**Power at p < 0.05 vs the development null:**

| Statistic | L2 (48) | CP 95 % | L4 (16) |
|---|---|---|---|
| Cycle-3 production (reference) | 10/48 | 0.10–0.35 | 5/16 |
| K5 weighted CV burden | 9/48 | 0.09–0.33 | 5/16 |
| K1 adj | 3/48 | 0.01–0.17 | 3/16 |
| K2 adj | 8/48 | 0.08–0.30 | 4/16 |
| K3 adj | 4/48 | 0.02–0.20 | 5/16 |
| **K4 adj (best)** | **11/48** | **0.12–0.37** | 6/16 |
| K1u / K2u / K3u / K4u | 3 / 6 / 4 / 1 of 48 | ≤ 0.25 upper | 2 / 3 / 4 / 1 of 16 |

- **No candidate approaches the cycle-3 gate.** CP-lower ≥ 0.50 needs ≥ 32/48.
- The depth/architecture adjustment narrows the null of the global tail statistics: K1 SD 9.3 vs 11.5; K4 SD 3.08 vs 3.39. This reflects the removal of a common richness factor. It does not raise power materially.
- **Not candidates.** The three oracle arms (not implementable), and the no-continuity-correction and unstratified Z (computed only as per-family/selection diagnostics, never scored as instruments).

## 5. Descriptive extension: off-model shapes and D18's plausible region (16 development replicates each; exploratory)

| Level | Shape (k, ρ, q0, D) | Witnesses/family | Indexed presence | Planted keys indexed | Oracle witness / oracle presence / O_all | Per-family CV Z_cc108 mean | Power: C3 / best of K1–K5 |
|---|---|---|---|---|---|---|---|
| 10 multi-position | 10, 5, 0.02, 4×4 (2 positions) | 40.8 | 11.2 (max key) | 6.6 of 80 | 0.736 / 0.563 / 0.564 | 1.39 | 0/16 / 0/16 |
| 11 hub-spoke | 10, 5, 0.02, 16, hub 50 % | 42.1 | 19.8 | 9.5 of 10 | 0.742 / 0.634 / 0.640 | 2.00 | 3/16 / 2/16 |
| 12 typical incidence | 10, 5, **0.01**, 16 | 21.4 | 20.3 | 9.8 | 0.660 / 0.652 / 0.651 | 2.13 | 0/16 / 1/16 |
| 13 plausible PR1 | **100**, 2, 0.02, 16 | 24.6 | 22.8 | 99.4 | 0.779 / 0.772 / 0.777 | **0.85** | 0/16 / 1/16 |
| 14 plausible PR2 | **300**, 2, 0.01, 16 | 12.2 | 12.1 | 166 of 300 | 0.833 / 0.791 / 0.795 | **0.53** | 0/16 / 1/16 |

### Reading (exploratory)

**(a) Off-model shapes.** Every instrument is at null level.
- **Multi-position families.** Each family is split into 8 single-position keys, most of them below the incidence-12 index floor. The representation itself loses most of the signal: oracle 0.736 → 0.563.
- **Hub-spoke usage.** The sub-public rule removes the hub, leaving presence 19.8 and oracle presence 0.634.

**(b) Plausible region (D18).**
- The **aggregate** signal is large: oracle-located sAUC 0.78–0.80, higher than at L2.
- It is spread over 100–300 families, with per-family within-cell Z ≈ 0.5–0.9.
- No selection-based or tail statistic can locate such families among 2.41 M.
- **Dense statistics cannot help either (back-of-envelope, not computed).** A dense sum or χ²-type statistic over all families would have signal Σμ² ≈ 100. Its null SD is ≥ √(2 × 2.41 M) ≈ 2,200 even under independence, and larger with the strong inter-family correlation seen here.

## 6. Diagnosis (answers D17 M1 / g2; exploratory)

The cycle-3 L2 power loss is **mainly a localisation problem**. Per-family within-cell information (mean Z ≈ 2.6 per training fold, ≈ 3.1 on all data) is too small relative to a 2.41 M-family search space. The ten planted families cannot be distinguished from null families reliably.

- **For comparison only (approximate, asymptotic):** the Donoho–Jin sparse-detection boundary for 10 signals among 2.41 M is μ* ≈ 3.3.
- **Dilution is secondary.**
- **Continuity-correction conservativeness** trades planted against null selections. It is not a net loss that can be recovered.
- **Representation loss** is modest for single-position star families, but **severe** for multi-position and hub-spoke shapes.

Neither re-aggregation (global tail statistics, soft weighting) nor depth/architecture adjustment changes this in development. What would change it lies outside the feasible space:
- coarser conditioning (D17 g7; it changes the hypothesis);
- many more repertoires;
- a label-free external prior restricting the candidate family set (none is available offline, and sending sequences out is prohibited).

These are observations on stylised planted pseudo-labels. They are not evidence about T1D. No biological claim follows.

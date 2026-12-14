# D19 Part 0 — Cycle-3 correction addendum (wording only; applies D17 (f) items 1–4)

Agent: tcr-ma-statistics · Delegation D19 (attempt 19) · Investigation 20261203T170926Z_ma_scientific_2265 · run 20261204T194049Z_ma_scientific_16707 · 2026-12-04

Scope: wording and number corrections to `/workspace/results/statistics/D14_cycle3_calibration_and_gate.md` (D14 file left unedited, as are all inherited files). No analysis was recomputed. The numbers below were read from `/workspace/work/statistics/d14_out/calibration_summary.json` by `/workspace/work/statistics/d19_p0_lookup.py`. That script is read-only and does only Clopper–Pearson arithmetic.

## 1. Adopted cycle-3 conclusion (D17 (e), verbatim)

> Cycle 3 built a label-free sub-public CDR3β similarity-family representation (single-position Hamming-1 keys from junctions with global incidence < 5; 2.41 M families with incidence ≥ 12) and froze a design, calibration gate and pre-registered T1D rule before any calibration run. The cycle-1 select-then-burden machinery (within-108-cell CMH selection at α = 1e-4, O/E burden, within-cell sAUC) was run on a fixed label-free partition against its own paired within-cell permutation null (B = 200) and a stylised feature-space planting model carrying T1D's per-cell margins (48 replicates per level). Structural checks passed and the instrument was calibrated at k = 0 (4/48, CP 0.02–0.20). At the pre-specified gate level (10 dispersed families, witness rate ≈ 10 % vs 2 %), power was 0.23 (11/48, CP 0.12–0.37), failing the CP-lower ≥ 0.50 requirement. Power reached 0.52 (0.37–0.67) only with 30 such families and was at null level at threefold enrichment or at low dispersion. The family instrument detected planted dispersed families that the exact-clonotype comparator missed (11/1 discordant at the gate level; 24/2 with 30 families), a complementarity partly built into the planting design. Per the frozen rule, no T1D readout of this representation was run, and none exists. About 13 % of planted families were selected per training fold against about 65 null selections; the shares due to per-family information, within-cell conditioning, conservative CMH selection and burden dilution were not separated. The planting assumptions are optimistic (single-position, uniformly used, HLA-unrestricted families of unusually high incidence). This is a feasibility finding about the instrument. It provides no evidence for or against sub-public family-level T1D signals in ds8, and no biological claim follows.

## 2. Correction 1 (D17 M1): replaces D14 §8(iii) and §10.3

**D14 §8(iii) now reads:**
> The proximate loss is at per-family selection combined with burden dilution. About 13 % of planted families were selected per training fold (1.32 of 10 at L2; 3.83 of 30 at L4), against about 65 null-selected families. The causes were not decomposed: per-family information after the sub-public rule, 108-cell conditioning, conservativeness of the continuity-corrected CMH, and dilution are confounded in this design. L5 shows a representation blind spot that exists by design. That a selection-free score would do better is untested.

**D14 §10.3 now reads:**
> If another cycle is justified, it must first decompose the L2 loss on planted pseudo-labels (exploratory). Any redesign must be motivated by that decomposition. The selection-free/soft-weighted score of the original text is one untested candidate. A dense score over about 44 k indexed families per repertoire is a priori not obviously better.

**Withdrawn:** "the selection step, not the representation, is the limiting factor" (D14 §8(iii), §10.3).

## 3. Correction 2 (D17 M2): realism caveats added to D14 §9.2

The planted calibration curve is an **optimistic bound** for three reasons beyond those already listed:

1. **Unusually high incidence.** Gate-level planted families had a family presence of about 31 (L2: 30.8). That is about the top 1 % of real indexed families: 21,657 of the 2.41 M indexed keys have incidence ≥ 30.
2. **Uniform, unrestricted enrichment.** Enrichment is HLA-unrestricted and uniform across all repertoires within each cell. Real HLA-restricted families would reach fewer people.
3. **Planting matched to scoring.** The witness probability scales with n_sub, which is exactly the depth measure in the O/E expectation, so the scoring is matched to the planting model.

**Consequence.** A future gate on the same planting model inherits this optimism.

## 4. Corrections 3 (D17 m1–m5)

**m1 (G3 interpretation).** Add to D14 §6 and §8(i):
- G3 holds largely by construction. D = 16 was chosen so that planted members are mostly sub-public.
- G3 is fragile:
  - it passes by a 0.009 CP margin, and one replicate would flip it;
  - the comparator's 1/48 is below its nominal ≈ 2.4/48.
- The paired McNemar test (11/1, exact p = 0.0063) is **descriptive**, not a pre-specified gain test. Its direction is credible given L4 (24/2).

**m2 (sensitivity statement).** Replace "a null T1D readout … would therefore exclude only strong, many-family H-B architectures, of the order of L4 or stronger, at roughly coin-flip power" (D14 §8 Interpretation) with:
> Under the frozen §9.4 calibrated-sensitivity statement, no grid level reached family power with CP lower ≥ 0.8. The highest CP lower bound at any level was 0.372 (L4). Reaching 0.8 needs ≥ 44/48. A null readout of this instrument would therefore have excluded **none** of the planted architectures at the pre-registered confidence.

**m3 (G1 scope; Monte-Carlo error).** Add to D14 §4 and §9.1:
- At k = 0 the planted label is algebraically a fresh within-cell permutation. G1 therefore checks only the code path and within-cell exchangeability under the permutation scheme itself.
- G1 cannot detect non-exchangeability of the real label, such as undetected familial dependence, which remains the main validity risk.
- **Monte-Carlo error** of the B = 200 critical value: SE ≈ 0.005 sAUC (reviewer's estimate, not recomputed). This shifts L2 power by about ±0.035.
- **The G2 failure is robust to this.** CP lower ≥ 0.50 requires ≥ 32/48 (CP lower 0.516; 31/48 gives 0.495), versus the observed 11/48.

**m4 (D11 oracle).** In D14 §8(v), the phrase "an oracle-type contrast of about 0.6 for A\*02:01" is **retracted**.
- No such quantity exists as a D11 output. It resembles a marginal binary-carriage AUC (0.56/0.35).
- It is not comparable with the within-cell oracle sAUC used in cycle 3.
- The qualitative point of §8(v) — detectability depends on how many features carry a signal, not on total signal — is kept as an unquantified interpretation.

**m5 (number slips).**

| Item | D14 text | Corrected |
|---|---|---|
| L4 McNemar p (D14 §5 table) | "< 1e-5" | **1.05e-5** (24/2 discordant) |
| Family α_sel = 1e-3 at L2 (D14 §5 variants) | CP 0.08–0.30 | **0.07–0.30** (8/48; 0.0748–0.3022) |

## 5. Correction 4 (D17 m6)

The logging gap is recorded by the Coordinator in the state record (`state_record_session6.md`):
- the post-freeze `d14_verify_fast.py` and `d14_summarize.py` runs are not in the runlog;
- G0 consumed an unhashed `verify_fast.json`.

Cycle 4 (D19) addresses this prospectively: every executed script is hashed and logged, and gate-input files are hashed.

## 6. Status

These corrections are wording only. They do not change the cycle-3 record: GATE FAIL; no T1D readout of the family representation exists. Not independently re-reviewed.

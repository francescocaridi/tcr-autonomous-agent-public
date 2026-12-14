# D17 — Reviewer post-result review of cycle 3 (D14)
Saved verbatim by the coordinator from the tcr-ma-reviewer handback (agentId a6841227453d4e6fe; 38 tool uses; ~500 s),
run 20261204T194049Z_ma_scientific_16707. Read-only review; no computation reproduced.

## (a) Files and evidence inspected

**Read in full:**
- `/workspace/results/statistics/D14_cycle2_correction_addendum.md`, `D14_cycle3_frozen_design.md`, `D14_cycle3_calibration_and_gate.md`
- `/workspace/work/coordination/D12_reviewer_cycle2.md`
- `/workspace/work/statistics/d14_common.py`, `d14_fast.py`, `d14_run.py`, `d14_summarize.py`, `d14_check.py`, `d14_verify_fast.py`, `d14_build.py`, `d14_t1d_readout.py`
- `/workspace/work/statistics/d14_out/calibration_summary.json`, `check.json`, `verify_fast.json`, `runlog.jsonl`, `build_summary.json`

**Read in part:**
- `null.jsonl` (record b = 0) and `planted.jsonl` (L2 reps 0–1)
- `d11_common.py` (setup, CV, sAUC)
- `d02_core.py` (`fold_stats`, `within_strata_permutation`, `pseudo_family_groups`, `expected_hits`)
- `d10_partA.py` lines 172–206
- D11 results table §3.3
- Protocol §5–§9 and the V3 sections

**Not read:** `d14_enc.py` (header and grep only), `d14_freeze.py`, `d14_print_summary.py`, `d14_feas_time.py`, `build_b1/b3.json`, the caches.

**Mtimes:** I have no direct mtime access. I inferred relative order only from Glob's mtime-sorted listings.

## (b) Findings

### Confirmed correct

- **Addendum.** MATERIAL-A..D and m-i..m-x are faithful to D12. The D12 §8 wording is adopted verbatim. The MATERIAL-A refinement (DQA1\*01:01 within-cell variance share 0.81) is sourced from D11. The m-viii text matches `d10_partA.py` 187–192.
- **Planting.** π_i = 1 − exp(−λ_y·n_sub_i/mean). Each witness gets one uniformly drawn member. Members reaching incidence ≥ 5 become exact columns. The family key is present only through members with incidence < 5, and becomes a family column at presence ≥ 12. The ncanon and n_sub updates are correct, and the logic about other-position keys is correct. Planted parts are scored with training labels only.
- **Batched CMH.** U and V are algebraically identical to `d02_core.fold_stats`, and the test rows are zeroed. `verify_fast.json` shows max |Δ| = 0.
- **Null and partition.** Labels come from `within_strata_permutation` with asserted margins. The partition is `StratifiedGroupKFold` on stratum108 plus label-free pseudo-family groups, which makes it label-free and sound, and it removes the m-vi transductive property.
- **No leakage found.** `d14_build.py` reads only `filename`, and `y_t1d` enters only through `perm_label`.
- **Gate evaluated literally.** Checked against `calibration_summary.json`: G0 true; G1 4/48, CP 0.023–0.200, passes; G2 11/48, CP lower 0.120 < 0.50, fails; G3 0.1203 > 0.1107, passes; overall FAIL.
- **Numbers.** Every number in the report tables matches the JSON, apart from the two minor slips in m5.
- **No T1D readout was run.** There is no `readout_*.json`, and `runlog.jsonl` has no readout entry (the readout script writes its runlog line before computing anything).
- **Freeze order.** The mtime order is d14_summarize.py < design.md < verify_fast.json < null.jsonl, and d14_freeze.py < verify_fast.json. Consistent with the disclosed sequence.
- **D12 §9 items 1–9 are all addressed.** Caveats are listed under m1, m3 and m6.

### MATERIAL

**M1. The claim that "the selection step, not the representation" is the limiting factor (§8(iii), §10.3) goes beyond the evidence.** Status: suspected over-reach; interpretive.
- Confirmed: 1.32/10 planted families selected per fold at L2 and 3.83/30 at L4, against about 65 null selections. Moving to α = 1e-3 raises planted selection to 32% but null selections rise about 12-fold and power falls.
- Never separated: no oracle-selection arm and no selection-free arm was run. Confounded with "selection":
  1. Per-family information is small: about 18 positive and 7 negative training carriers per planted family after the sub-public rule, which removes 27% of witnesses (42.1 to 30.8).
  2. Conditioning on 108 cells with T1D-concentrated margins wastes contrast. Rough unstratified estimate of mean Z for an L2 family ≈ 3.9, suggesting ~50% selection rather than 13% (back-of-envelope, not computed from data). Second hint: synthetic Bernoulli labels selected 89–114 rows per fold vs 65 under within-cell T1D permutations (partitions differ).
  3. Continuity-corrected CMH is conservative: 65 null selections against about 241 nominal (2.41 M rows × 1e-4, if nearly all rows are candidates).
  4. Burden dilution.
- Counter-evidence: L5 shows a representation-level blind spot that is there by design.
- Caution on proposed fix: a dense, selection-free score sums weights over about 44k indexed families per repertoire (39.8 M nnz / 908). A priori not obviously better.
- Impact: the cycle-4 direction rests on an unproven diagnosis. Correction: reword as in (f).

**M2. The realism caveats leave out three optimistic features.** Status: confirmed from the outputs.
- Planted gate-level families have presence ≈ 31 — about the top 1% of real indexed families (21,657 of 2.41 M keys have incidence ≥ 30).
- Enrichment is HLA-unrestricted and uniform across all repertoires within each cell. Real restricted families would reach fewer people.
- The witness probability scales with n_sub, which is exactly the O/E depth measure, so the scoring is matched to the planting model.
- Impact: the curve is an optimistic bound, and a cycle-4 gate on the same model inherits this. Correction: one caveat paragraph.

### minor
- **m1.** G3 is largely by construction and fragile (D = 16 chosen so members are mostly sub-public; one replicate flips G3; comparator 1/48 below nominal ~2.4/48). McNemar 11/1 (p = 0.006) descriptive; direction credible given L4 (24/2).
- **m2.** "Would exclude only … L4 or stronger, at roughly coin-flip power" is inconsistent. Under §9.4, no grid level reached CP lower ≥ 0.8, so a null readout would exclude none of the planted architectures.
- **m3.** k = 0 is algebraically a fresh within-cell permutation, so G1 checks only the code path and exchangeability. Real risk is non-exchangeability of the real label (familial dependence), which G1 cannot detect. MC error of the critical value (SE ≈ 0.005 sAUC, estimate) shifts L2 power by ~±0.035. G2 failure robust: ~32/48 would have been needed.
- **m4.** The D11 "oracle-type contrast ≈ 0.6" in §8(v) does not exist as a D11 output (matches a marginal binary-carriage AUC 0.56/0.35); not comparable with within-cell oracle sAUC. Label approximate or drop.
- **m5.** L4 McNemar p is 1.05e-5, not "< 1e-5". Family α = 1e-3 interval at L2 is 0.07–0.30, not 0.08–0.30.
- **m6.** Post-freeze verify run and `d14_summarize.py` run not in runlog; G0 reads an unhashed `verify_fast.json`. Mitigated by consistent mtime order and by verify comparing implementations only.
- **m7.** Pre-freeze D 12→16 change: mechanics only (`check.json` has no performance values), disclosed, favoured the family instrument; no effect on FAIL.
- **m8.** Calibration is conditional on the single partition p = 0.

## (c) Unverified computations
sha256 equality; absolute timestamps; `d14_enc.py` key/hash correctness beyond D02-equivalence numbers; aggregation of all 488
JSONL records (3 spot-checked); CP bounds (plausible, not recomputed); that no planted performance values were viewed before the
freeze (consistent, not provable); A1, A2 and readout code paths never exercised.

## (d) Unsupported claims
1. "The selection step, not the representation" is the limiting factor (M1). 2. A null readout would "exclude" L4-type
architectures (m2). 3. A G3 pass shows general gain over cycle 1 beyond designed complementarity (m1). 4. D11 "oracle ≈ 0.6" (m4).
No biological, mechanistic or antigen-specificity claim found.

## (e) Verdict: ACCEPT WITH CORRECTIONS
"GATE FAIL, no T1D readout, informative feasibility result" is the correct record. Supportable wording:

> Cycle 3 built a label-free sub-public CDR3β similarity-family representation (single-position Hamming-1 keys from junctions with global incidence < 5; 2.41 M families with incidence ≥ 12) and froze a design, calibration gate and pre-registered T1D rule before any calibration run. The cycle-1 select-then-burden machinery (within-108-cell CMH selection at α = 1e-4, O/E burden, within-cell sAUC) was run on a fixed label-free partition against its own paired within-cell permutation null (B = 200) and a stylised feature-space planting model carrying T1D's per-cell margins (48 replicates per level). Structural checks passed and the instrument was calibrated at k = 0 (4/48, CP 0.02–0.20). At the pre-specified gate level (10 dispersed families, witness rate ≈ 10 % vs 2 %), power was 0.23 (11/48, CP 0.12–0.37), failing the CP-lower ≥ 0.50 requirement. Power reached 0.52 (0.37–0.67) only with 30 such families and was at null level at threefold enrichment or at low dispersion. The family instrument detected planted dispersed families that the exact-clonotype comparator missed (11/1 discordant at the gate level; 24/2 with 30 families), a complementarity partly built into the planting design. Per the frozen rule, no T1D readout of this representation was run, and none exists. About 13 % of planted families were selected per training fold against about 65 null selections; the shares due to per-family information, within-cell conditioning, conservative CMH selection and burden dilution were not separated. The planting assumptions are optimistic (single-position, uniformly used, HLA-unrestricted families of unusually high incidence). This is a feasibility finding about the instrument. It provides no evidence for or against sub-public family-level T1D signals in ds8, and no biological claim follows.

## (f) Minimum corrections (wording only, no recomputation)
1. M1: replace §8(iii) and §10.3 with "the proximate loss is at per-family selection combined with burden dilution; the causes were not decomposed; L5 shows a representation blind spot; that a selection-free score would do better is untested."
2. M2: add the three realism caveats.
3. m1–m5: apply the wording and number fixes.
4. m6: add a note to the state record.

## (g) Requirements for a cycle-4 redesign
1. Justification and stopping rule: justify a further instrument iteration (not merely to obtain a pass). Pre-commit that if the cycle-4 gate fails, H-B is recorded as not testable at useful sensitivity in ds8 under this conditioning, with no further instrument search.
2. Diagnose before designing, using planted pseudo-labels only, reported as exploratory. Decompose the L2 loss into: representation loss; per-family Z distribution under the 108-cell CMH vs an unstratified reference; selection conservativeness; dilution via an oracle-selection arm with and without null selections; oracle ceiling.
3. Separate development from confirmation: choose/tune on development replicates and null records; evaluate the gate on fresh, disjoint seeds generated after the freeze; disclose the number of candidate methods tried.
4. Gate continuity: keep L2 gate parameters and CP-lower ≥ 0.50. Any change is outcome-informed and must be disclosed. Report full L0–L5 grid with the cycle-3 instrument and exact comparator as paired in-run comparators. Pre-specify any paired gain test rather than CI non-overlap.
5. Off-model robustness (non-gating, pre-specified): at least one planting breaking the M2 assumptions (multi-position families, skewed member usage, typical index-sized families with incidence 12–20, or HLA-restricted witnessing).
6. Validity checks for the new statistic: own within-cell null (B ≥ 200 calibration, ≥ 1000 before readout); k = 0 calibration ≥ 48 replicates; test-fold-label invariance on the production (batched) path; equality with a reference implementation; no shrinkage prior/normalisation/weighting using labels outside the training fold.
7. Conditioning set: keep the 108 cells for comparability; any coarsening must be justified up front on label-free grounds, with margins and null rebuilt.
8. Freeze integrity: log every executed script (check, verify, summarize) with hash; hash output files the gate consumes; freeze before any confirmatory-seed output exists.
9. Pre-registered T1D rule: keep §9 structure; state in advance what happens on gate failure; disclose multiplicity across cycles (any positive exploratory, discovery-data-only, no family list, no antigen claims).
10. Carry forward limitations: restate design §10 limitations together with M2.

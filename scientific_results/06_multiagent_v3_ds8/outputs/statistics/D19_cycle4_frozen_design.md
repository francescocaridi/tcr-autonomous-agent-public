# D19 Part 2 — Cycle-4 FROZEN DECISION: no further H-B instrument is justified; T1D readout withheld

Agent: tcr-ma-statistics · Delegation D19 (attempt 19) · Investigation 20261203T170926Z_ma_scientific_2265 · run 20261204T194049Z_ma_scientific_16707 · Cycle 4 · 2026-12-04

**Freeze.** This file is frozen by the FIRST entry of `/workspace/work/statistics/d19_out/runlog.jsonl` (event `FREEZE`, decision `NO_INSTRUMENT`). That entry records:
- the sha256 of this file;
- the sha256 of every D19 script that was executed and every inherited module it imported;
- the sha256 of every development output file.

No confirmation-seed output exists at freeze time, and none will be generated (§5).

## 0. Decision

**Decision.** Within the feasible space, no cycle-4 instrument for H-B (sub-public CDR3β similarity families associated with T1D) is justified. The feasible space is:
- the label-free sub-public family representation, or the exact representation;
- 108-cell within-cell conditioning (D17 g7);
- n = 908;
- presence-only data;
- no external sequence priors.

Accordingly:
1. **No instrument is frozen.**
2. **No confirmation calibration is run** (Part 3 not applicable).
3. **No T1D readout** of any similarity-family representation is run or prepared. This covers:
   - the cycle-3 instrument, which remains withheld under D14 §9.6;
   - all 9 cycle-4 development candidates.
4. The pre-committed stopping rule (§2) takes effect now.

This is the outcome D17 g1 and the D19 brief explicitly allow. It is **outcome-informed by development replicates** (D17 g3). That is disclosed here; it is not a confirmation result.

## 1. Justification (from Part 1, D17, D18)

All of the following are exploratory development evidence on planted pseudo-labels. Source: `/workspace/results/statistics/D19_cycle4_diagnosis.md`.

**(J1) The loss is localisation, and the 9 disclosed candidates do not fix it.**
- At L2 the best candidate reached 11/48 (K4 adjusted global tail statistic; CP 0.12–0.37). The cycle-3 instrument on the same replicates reached 10/48.
- Continuity of the gate (D17 g4: L2, CP lower ≥ 0.50) requires ≥ 32/48 on fresh seeds. Given the development evidence, a pass is implausible: even the upper CP bound of every candidate is < 0.50.
- Freezing a candidate only to confirm a foregone failure would spend compute and a real-label look budget for no information.

**(J2) The bottleneck is not engineering.** Development decomposition at L2:

| Stage | Loss |
|---|---|
| Representation | −0.04 sAUC |
| CV/O-E scoring | +0.01 |
| Selection (locating 1.3 of 10 families per fold) | −0.16 |
| Dilution given selection | −0.02 |

- Per-family within-cell Z is 2.65 per training fold and 3.08 on all data, against 2.41 M candidates.
- The unstratified Z (3.99) is higher. Recovering it would mean dropping the within-cell conditioning that removes age/HLA/depth confounding. That changes the hypothesis, and D17 g7 bars it without a label-free reason. The efficiency loss is driven by label margins (33 single-class cells), so no label-free reason exists.

**(J3) Plausible region (D18) is structurally undetectable at n = 908.**
- Oracle-located aggregate signal is high (0.78–0.80), but per-family Z is ≈ 0.5–0.9 (PR1: 100 families; PR2: 300 families; ρ = 2).
- Every instrument scored 0–1 of 16.
- Selection- and tail-based statistics cannot locate such families.
- Dense statistics are excluded by a back-of-envelope signal-to-noise bound (signal Σμ² ≈ 100 vs null SD ≥ 2,200).

**(J4) Biologically expected shapes are lost by the representation itself.**
- Multi-position families: oracle presence 0.56, and 6.6 of 80 keys indexed.
- Hub-spoke families: hub removed, oracle presence 0.63.
- All instruments are at null level for these shapes (D18 §3.1 confirmed in the planted model).

**(J5) D18 places the gate level L2 already at the optimistic edge.** An instrument that passed at L2 would still be blind in the plausible region. A calibrated null readout from it would exclude only CMV-like architectures that D18 already rates implausible. A positive readout would be one more exploratory look at discovery data (§4).

## 2. Pre-committed stopping rule (D17 g1) — in force from this freeze

**H-B is recorded as NOT TESTABLE AT USEFUL SENSITIVITY in ds8** under 108-cell within-cell conditioning with:
- sub-public single-position family representations;
- exact representations;
- select-then-burden, soft-weighted, or global tail aggregation.

There is **no further instrument search for H-B** in this investigation. Specifically, none of the following is permitted:
- re-tuning thresholds;
- new aggregation of the same families;
- re-gating on other planted levels;
- coarsening the conditioning to obtain a pass.

**Reopening H-B** would need a new, separately justified design built on data or information not available here:
- many more repertoires;
- a label-free external candidate set (sending sequences to external services is prohibited, and no annotated sequence set is available offline);
- verified abundance semantics for `templates`.

Each of these is a new hypothesis/design that requires review. None is a cycle-4 variant.

## 3. Gate-failure / readout policy (pre-registered)

**Chosen policy: WITHHOLD** — not "run with interpretation bounded by the calibration curve". No gate exists in cycle 4 and no instrument passed one, so the policy is applied directly.

Reasons for withholding rather than a bounded readout:
- **A null readout excludes nothing.** At every calibrated level (cycle 3, and the development extension here), family-instrument power had CP lower < 0.8. The highest cycle-3 CP lower bound was 0.372, at L4. So a null readout would exclude **no** planted architecture at the pre-registered confidence (D19 Part 0, m2).
- **A positive readout would be uninterpretable.** Under the calibrated sensitivity it could not be attributed to any calibrated architecture. It would add a further real-label look at discovery data that have already been read in cycles 1–2.
- **Withholding preserves the strongest valid statement** available: a calibrated detectability bound (§6).

## 4. Multiplicity across cycles (disclosure; D17 g9)

**Real-label TCR readouts to date:**
- cycle 1: D05, including S1–S6 and the exploratory sequence table;
- post hoc readouts of saved D05 outputs: D10/D11 Part A;
- cycle 2: H-A, with HLA targets and T1D as stratifier only.

**No real-T1D readout exists** for any similarity-family representation: not in cycle 3, and not in cycle 4.

Any later positive finding on ds8 would remain exploratory and discovery-data-only. There is no family list, and no antigen or mechanism claims are made.

## 5. What was and was not run

| Item | Status |
|---|---|
| Part 0 addendum | Done |
| Part 1 development runs (seeds SEED19 + 100000…, SEED19 + 200000…) | Done (exploratory) |
| Freeze/decision entry | Written after this file |
| Confirmation seeds (reserved range SEED19 + 500000 and above) | **Never used**; no confirmation output exists |
| Paired in-run comparators, paired gain test, off-model gating, own within-cell null for a new statistic, production-path validity checks | **Not applicable**: no instrument is frozen |
| Readout script | **Not prepared**: the policy is to withhold |
| Inherited `d14_t1d_readout.py` | Not run |

The development diagnostics that the decision rests on did satisfy the relevant validity checks:
- the production path equals `d14_fast` (max |Δ| = 0);
- labels are within-cell permutations with exact T1D margins, asserted in `perm_label`.

## 6. Carried-forward limitations (D17 g10: D14 design §10 plus D17 M2)

1. **Comparators are FDR-dominated**, so T1D-vs-CTRL power is low.
2. **Undetected familial dependence.** Permutation p-values are approximate.
3. **HLA provenance is unverified.**
4. **Discovery data only;** multiple cycles have been run on the same data.
5. **Transductive label-free global filters** (member incidence < 5; family incidence ≥ 12).
6. **Presence only.** Families are V/J-agnostic.
7. **The planting model is stylised.** It is optimistic: high-incidence, uniformly used, HLA-unrestricted, single-position families, with witnessing matched to the O/E depth measure.
8. **Sub-public blind spots.** The sub-public rule and the single-position keys are blind to near-public members, hub members and multi-position motifs. Development levels 10–11 quantify this.
9. **Development uncertainty.** The development evidence uses B = 64 null records and 16–48 replicates per level. Power figures are approximate (p floor 1/65).

## 7. Calibrated detectability bound to report (wording proposal; for Reviewer/Coordinator)

> Within the 108 age × DR/DQ-risk × depth cells, with n = 908 repertoires, presence-only sub-public single-position CDR3β families could not be tested for T1D association at useful sensitivity.
>
> The best calibrated instrument reached 0.23 power (cycle 3, confirmation) for 10 families each witnessed in ≈ 10 % of positives at 5× the matched negative rate. Nine further aggregation variants did not improve on this in development.
>
> Architectures that biology rates plausible were undetectable by every instrument (power ≈ 0), even when the aggregate oracle signal was large (oracle sAUC ≈ 0.78–0.80). These were families each with ρ ≈ 2 and π₁ ≈ 2–4 %, numbering 100–300, as well as multi-position or hub-spoke families.
>
> This is a feasibility bound on the methods available at this sample size. It is not evidence for or against T1D-associated similarity families in ds8.

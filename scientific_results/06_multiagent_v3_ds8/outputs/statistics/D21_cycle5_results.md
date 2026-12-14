# D21 — Cycle 5 results: HLA-conditional repertoire restriction (option C)

Frozen design: `/workspace/results/statistics/D21_cycle5_frozen_design.md`
(sha256 74985ef56fd1984466c2ee60b1441dfc57dbff41df72001eb782262e2a69f6af; FREEZE 2026-12-04T20:35:21Z, first entry of
`/workspace/work/statistics/d21_out/runlog.jsonl`). Status: EXECUTED (complete), one execution-only deviation (DEV1).
Not yet independently reviewed.

## 1. Question and design (summary)

Among determined carriers of a T1D-risk allele X, is the out-of-fold TCRβ imprint of X (depth-calibrated burden of
X-associated public clonotypes, selected per training fold by a CMH test stratified by T1D × age band × depth
tertile) higher in T1D than non-T1D repertoires, within cell108 (age × DR/DQ risk × depth) × X dosage?
Co-primary X: DQB1*03:02 (DQ8), DQB1*02:01 (DQ2); α = 0.025 one-sided each. Reference: A*02:01 (descriptive).
Statistic S_X = within-stratum AUC; null = 10 000 within-(fold × cell108 × dosage) permutations with features fixed,
checked against K = 10 full re-runs (labels permuted, index rebuilt, features re-learned).

## 2. Execution status

| step | script (sha256 prefix) | status |
|---|---|---|
| freeze | d21_freeze.py (f0c6839c) | ok — FREEZE entry |
| label-free checks | d21_check.py (8062af7f) | ok — all assertions passed (`d21_out/check.json`) |
| readout (frozen) | d21_readout.py (be0f8d07) | FAILED at calibration step: `PermissionError [Errno 1]` creating multiprocessing.Pool (forkserver AF_UNIX socket blocked by sandbox). rep0 readouts of all 3 alleles had completed and were printed/PROGRESS-logged; readout.json not written |
| deviation log | d21_deviation.py | ok — RUN_FAILED + DEVIATION DEV1 entries |
| readout v2 | d21_readout_v2.py (hash in DEVIATION entry) | ok — 640.9 s; reproduced the failed-run rep0 S values bit-identically (asserted); `d21_out/readout.json` (sha256 649d932d…) |

Structural checks (check.json): CMH (`d02_core.fold_stats`) vs brute-force CMH on 300 rows, max |ΔZ| = 8.9e-16;
test-fold-label invariance with 83 T1D labels and 111 carriage labels of fold 0 randomised (index rebuilt) → selected
set identical, max |Δscore| = 0.0; permutation margins exact (200 draws); statistic == inherited `d11_common.sauc_cells`
(|Δ| = 0); dosage coding consistent with inherited `carriage`.

## 3. Results (rep 0 = pre-registered primary)

| | DQB1*03:02 | DQB1*02:01 | A*02:01 (ref.) |
|---|---|---|---|
| carriers (T1D) | 328 (146) | 343 (147) | 354 (106) |
| within-stratum T1D/non-T1D carrier pairs | 427 | 328 | 214 |
| selected clonotypes per fold | 181–206 | 364–409 | 115–121 |
| P1 imprint readability (carrier vs non, within-36 AUC) | 0.905 | 0.981 | 0.976 |
| P2 graded-imprint control (2 vs 1 copy) | 0.596 (p 0.15; 29 hom.) | 0.819 (p 0.0005; 49 hom.) | 0.606 (p 0.028) |
| **S_X carriers (T1D vs non-T1D)** | **0.447** | **0.427** | 0.565 |
| cheap-null mean / sd | 0.489 / 0.047 | 0.484 / 0.051 | 0.558 / 0.033 |
| **p upper (one-sided)** | **0.815** | **0.873** | 0.436 |
| p lower | 0.198 | 0.139 | 0.614 |
| S non-carriers / Δ / p_Δ | 0.466 / −0.019 / 0.58 | 0.456 / −0.029 / 0.81 | 0.489 / +0.077 / 0.39 |
| U95 = S + 1.96·sd_null | 0.540 | 0.527 | 0.630 |
| MDE80 (α 0.025) | 0.633 | 0.643 | 0.593 |
| full re-run null mean / sd (K = 10) | 0.514 / 0.051 | 0.515 / 0.077 | — |
| miscalibration flag | no | no | — |
| **verdict** | **NULL_BOUNDED** | **NULL_BOUNDED** | (descriptive) |

**Overall frozen verdict: WEAKENS (null-bounded).**

Robustness (descriptive, B = 2000): S4 one-per-pseudo-family S = 0.447 (DQ8), 0.403 (DQ2), 0.552 (A*02:01);
partition repeats S (p upper): DQ8 0.480 (0.73), 0.398 (0.86); DQ2 0.409 (0.91), 0.399 (0.97; lower-tail p 0.037);
A*02:01 0.589 (0.075; p_Δ 0.036), 0.636 (0.18). Against the K = 10 full re-run nulls, 9/10 values exceed the observed
S for both DQ alleles.

## 4. Interpretation (observations vs inference)

Observations: the instrument reads carriage of both risk alleles strongly out of fold (P1 0.91/0.98) and reads a
graded imprint difference for DQ2 (one extra copy → within-stratum AUC 0.82). Conditional on cell108 and dosage, T1D
carriers did not show a higher imprint than non-T1D carriers for either risk allele; point estimates lie below 0.5 and
below the null means (≈ 1 null-sd), with upper bounds 0.540 (DQ8) and 0.527 (DQ2). Using the larger full-re-run sd
instead, U95 becomes 0.546 / 0.577 — still < 0.60, so the verdict is not sensitive to the sd choice.

Inference: within this operationalisation, a T1D-associated strengthening of the DQ2/DQ8 public-clonotype imprint of
sAUC ≳ 0.53–0.55 is approximately excluded; for DQ2 this is well below the dosage yardstick (0.82), i.e. a T1D
modification about one third as large as the one-extra-copy effect (sAUC ≈ 0.61) lies outside both upper bounds
(0.527 with the cheap-null sd, 0.577 with the full-re-run sd). For DQ8 the dosage yardstick
itself is weak (29 homozygotes), so the bound is less anchored. The below-0.5 tendency (weaker imprint in T1D) is
unhypothesised, not significant at the pre-registered level (lower p 0.20 / 0.14), not independent across partition
repeats, and partly a property of fold-score offsets (null means < 0.5); it should not be interpreted.
A*02:01 shows no modification beyond its own null (null mean 0.558 shows why the within-fold null is required).

This does NOT contradict PMID 41686902 in general: that work used a different operationalisation (deep-learning
subsequence motifs, 2250 participants, presumably typed HLA); our readout covers only public (incidence ≥ 5) exact
clonotypes, conditions on DR/DQ class and dosage, and compares T1D mainly with relatives (71 % FDR).

## 5. Deviations

- DEV1 (execution-only): multiprocessing failed under the sandbox; v2 runs the calibration sequentially. No change
  to statistics, seeds, B, K, thresholds, verdict mapping. Disclosed consequence: the rep0 primary numbers were seen
  (stdout of the failed run) before the calibration and verdict ran; both are mechanical pre-registered rules and the
  calibration did not trigger the conservative-p substitution. v2 writes `scores_*_rep0_v2.npz`; the failed run's
  `scores_*_rep0.npz` are retained (identical inputs/seeds).

## 6. Uncertainty and limitations

- U95 is a normal approximation using the permutation-null sd as SE (no pseudo-family bootstrap; features would
  need re-learning per resample). K = 10 full re-runs give only a coarse calibration check (sd estimate imprecise).
- HLA provenance (typed vs TCR-inferred) unverified: if inferred from TCRβ, carriage is partly defined by the imprint,
  truncating the carrier readout; the null could then reflect inference behaviour rather than biology.
- Undetected relatedness (only 15 multi-member pseudo-families) violates independence; symmetric training pool and
  S4 limit but do not remove it.
- Public clonotypes only; private HLA-restricted structure invisible. Conditioning on DR/DQ class and dosage removes
  any genotype-class-mediated modification. Sex, batch proxy not conditioned; coarse age bands.
- Fifth real-label hypothesis family on the same 908 repertoires; discovery data only; no independent confirmation.

## 7. Biological interpretation requiring review

No evidence that T1D strengthens the public TCRβ imprint of DQ2 or DQ8 beyond what age, depth, DR/DQ class and dosage
explain. No sequences, clonotypes, antigen or mechanism claims are made or implied.

## 8. Recommended next step

Cycle 5 was the last available cycle. Recommend Reviewer assessment of D21, then Coordinator synthesis of the
cumulative negative/bounded evidence (cycles 1–5) as calibrated detectability bounds; no further real-label analysis.

## Artifacts

- `/workspace/results/statistics/D21_cycle5_frozen_design.md`
- `/workspace/work/statistics/d21_out/runlog.jsonl`, `check.json`, `readout.json`, `scores_*_rep0_v2.npz`
- Scripts: `/workspace/work/statistics/d21_common.py`, `d21_check.py`, `d21_readout.py`, `d21_readout_v2.py`,
  `d21_deviation.py`, `d21_freeze.py`, `d21_finalize_log.py`

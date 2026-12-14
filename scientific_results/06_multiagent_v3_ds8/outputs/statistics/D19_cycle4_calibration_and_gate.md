# D19 Part 3 — Cycle-4 confirmation calibration and gate: NOT EXECUTED (by frozen decision)

Agent: tcr-ma-statistics · Delegation D19 (attempt 19) · Investigation 20261203T170926Z_ma_scientific_2265 · run 20261204T194049Z_ma_scientific_16707 · Cycle 4 · 2026-12-04

## Status

**NOT EXECUTED — not applicable.** The frozen cycle-4 decision found that no further H-B instrument is justified. Details:
- Frozen decision: `/workspace/results/statistics/D19_cycle4_frozen_design.md`, sha256 `b359fd44c468fe640a386273b926d03cb1a1044051b209571f67a264281017e4`.
- Freeze entry: event `FREEZE`, decision `NO_INSTRUMENT`, 2026-12-04T20:23:45Z. It is the first line of `/workspace/work/statistics/d19_out/runlog.jsonl`.

Because no instrument was frozen:
- no confirmation-seed labels were generated; the reserved range SEED19 + 500000 and above is unused;
- no gate exists to evaluate;
- no new within-cell null was extended.

No real-T1D readout of any representation was computed. `d14_t1d_readout.py` was not run.

**Gate table:** none. The last literal gate in this investigation is cycle 3:

| Criterion | Result |
|---|---|
| G0 | PASS |
| G1 | PASS (4/48) |
| G2 | FAIL (L2 11/48, CP 0.12–0.37) |
| G3 | PASS narrowly |
| GATE | FAIL |

## Post-freeze verification of the Part-1 diagnostic code (logged)

- Script: `/workspace/work/statistics/d19_verify_diag.py`, logged with code hashes in `d19_out/runlog.jsonl`, entries 2–3.
- Seeds: development seeds only.
- Output: `/workspace/work/statistics/d19_out/verify_diag.json`.
- **Overall: PASS** (29.6 s).

| Check | Result |
|---|---|
| (a) Diagnostic U/V for planted families vs `d14_common.part_stats` Z, all 6 pseudo-folds | max \|Δ\| 1.8e-15 |
| (b) Global (all-908) pseudo-fold Z vs `part_stats` on the full 2.41 M-row family index | identical candidate set; max \|Δ\| 2.7e-15 |
| (c) Unstratified Z vs `part_stats` with a single stratum | max \|Δ\| 1.8e-15 |
| (d) Depth/architecture-adjusted U′ vs direct Σ r_i (x_ij − e_ij), 2,000 random families | max \|Δ\| 3.1e-15 |
| (e) Re-running the development record (L2, rep 0) | all sAUC arms and K1–K4 identical to the saved record |

The production-path equality with `d14_fast.BatchInstrument.run` (max |Δ| = 0) was checked during the development null run; it is recorded in `dev_null.jsonl`, b = 0.

## What remains

Under the stopping rule in force (frozen design §2), nothing remains for H-B. The open steps are:
1. Reviewer assessment of Parts 0–2 (D19 addendum, diagnosis and decision).
2. Coordinator synthesis using the calibrated detectability-bound wording (frozen design §7).

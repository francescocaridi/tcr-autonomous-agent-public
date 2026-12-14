# Cycle 4 results report: primary test P6 (H7), single frozen real-label execution

Author: tcr-ma-statistics, Delegation D30, V3 Scientific Continuation 6 (same V3 investigation; original run 20261127T152217Z_ma_scientific_4509). Date 2026-11-29. Cycle 4 is the final authorised cycle.

Scope: execution and reporting only. There was no design work, no re-tuning and no other real-label computation (no "even" variant and no exploratory label analyses). Status of every result below: **exploratory; adaptive; same previously explored data; no independent validation.**

## 1. Execution provenance
- **Frozen command** (launched exactly, with no added arguments, as a subprocess of a thin wrapper):
  `"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/08_cycle4_d27/h7_run.py --labels real`
  (expanded argv: `/home/francesco/tcr_science_v2_env/bin/python /workspace/work/statistics/08_cycle4_d27/h7_run.py --labels real`, cwd `/workspace`).
- **Wrapper:** `/workspace/work/statistics/09_cycle4_exec/d30_run_wrapper.py` (sha256 `2b02c92f2660415c5a782ab629c9903c24020ff326c0f70e5e094987f1798dce`). It does not read labels.
- **Manifest hash check (before the run):** SHA-256 of `freeze_manifest_cycle4.json` = `b9dbba152e8e3e345ba8cc43a14b7fe407cc1c4d10cd2020f870ab39a7a6276e`, equal to the post-freeze record. The value was unchanged after the run.
- **The six gated files** all matched the manifest (pre-run provenance). The runner's own hash gate also passed (`hash_gate_passed: true`).

  | Gated file | SHA-256 |
  |---|---|
  | h7_run.py | 2199d098354a9c6f5b8321851b4a385afc36b0270a3bd46d9ab564c0405e4805 |
  | h7_core.py | 73967dd93ed7b168f3969742abad7608587a99cdb76e777f0b9dee01cf52ab67 |
  | c3_core.py | dffc0599ad487187f283330895a653367c59aed0584d737d56471c13c9d123a2 |
  | label_free_structure_cycle4.npz | 57ab733acea9efa900c33759847d3a10cfb01a3c073ca696f6d49f59c31ae4d6 |
  | npz .sha256 sidecar | b883f573641a6a2e1c209b2eb5d7e331be20df707e0d51ec4808979d192be43d |
  | design_preregistration_cycle4.md | 402a38f5927f108cfc3f573572a20ac6018c9f295666a88df89746a9950589c4 |

- **Exit status:** 0.
- **Runtime:** wall time 208.3 s according to the wrapper; 207.8 s internally. The run started at 2026-11-29T21:17:11Z and ended at 21:20:39Z (the console timestamps are local time, UTC+1).
- **Single invocation:** the wrapper was executed once and launched the runner once. The failure contingency (pre-execution record §3) was **not** needed: there was no failure and no rerun, and no partial directory exists. There were no permission denials.
- **Execution records:**
  - pre-run provenance: `/workspace/work/statistics/09_cycle4_exec/pre_run_provenance.json` (sha256 `b636b49f54a00afc1be32bc97c99c81723661f63fbf5c5beb34a4133cbd4443a`)
  - post-run record: `/workspace/work/statistics/09_cycle4_exec/post_run_record.json` (`f7acf3f52f45fd4e0664ec11bc429596ecfbcfb4bbe34c9aa94b7669818e9927`)
  - console log: `/workspace/work/statistics/09_cycle4_exec/real_run_console_log.txt` (`09bdb0a7dd8c15a90f6ad0937df4a464ac42c577b6975545143a48a48487c036`)
  - output hash record: `/workspace/work/statistics/09_cycle4_exec/output_hashes.json` (`33e6ac3c8d87a0b7d5f1f2cdcc3de53d1dcc82c846a9eebcd396f5a35922b838`)
  - read-only verification script: `/workspace/work/statistics/09_cycle4_exec/d30_verify_outputs.py`
- **Outputs** (`/workspace/results/statistics/09_cycle4_primary/`):

  | File | SHA-256 |
  |---|---|
  | cycle4_results.json | 2899d7b7459bc9f1f639f6f0f1d4fec426c89a7e27b3cae570a76ec5a2d99138 |
  | label_vector.json | 8b494da3ebaf3be082ad80a760814e48240c84154560486bf7689757eaff6e96 |

- **Integrity checks, all passed:**
  - `cycle4_results.json` parses;
  - B = 19,999 and permseed = 20261490;
  - `hash_gate_passed` = true;
  - the label vector has n = 100 with 50 ones, values {0, 1};
  - F_ball1 = 69,188 and F_red8 = 54,870, equal to the preregistration;
  - no candidates file, and P6 > 0.05, consistent with the "iff" rule;
  - the recorded output hashes match the recomputed ones.
- **Numbering note:** preregistration §12 names "D29 only, after D28 review". Because D28 failed, the review was D29 and this run is D30, as recorded in the Coordinator's pre-execution record §1.

## 2. Primary result P6
- **P6 = 0.1474.** k = 2,947 of B = 19,999 permuted minP values were ≤ the observed value.
- **MC 95% CI (Clopper-Pearson): [0.1425, 0.1523].**
  - The CI excludes 0.05, so the result is not MC-borderline at α.
  - The CI excludes 0.05/6 = 0.00833, so it is not MC-borderline at the cumulative-Holm threshold.

| Component | T_obs | Permutation mean (SD) of T | z of T | Raw two-sided p | minP-adjusted p | Dominant direction (descriptive only) |
|---|---|---|---|---|---|---|
| ball1 | +12.49 | 0.03 (25.80) | +0.48 | 0.6203 | 0.8454 | label_1-enriched families dominate |
| red8 | −29.88 | 0.05 (17.35) | −1.73 | 0.0821 | 0.1474 | label_0-enriched families dominate |

- The leading component (minimal raw p) is red8. The two components have opposite signs.
- Per preregistration §3 and §6, the component p values have no separate inferential role, and "no secondary p value is a finding". The red8 raw p of 0.082 is **not** a finding. The directions are signs of statistics that are not interpreted here.
- **Reading category produced by the runner:** `null (No H7 association was detected)`.

## 3. Decisions (kept separate)
**Within cycle (α = 0.05):** P6 = 0.1474 > 0.05, so the result is **not significant**.

**Cumulative Holm, m = 6** (step-down with running maximum):

| Rank | Test | Raw p | Multiplier × p | Holm-adjusted p |
|---|---|---|---|---|
| 1 | P3 | 0.045 | 6 × 0.045 = 0.270 | 0.2700 |
| 2 | P2 | 0.1375 | 5 × 0.1375 = 0.6875 | 0.6875 |
| 3 | **P6** | **0.1474** | 4 × 0.1474 = 0.5896 | **0.6875** |
| 4 | P5 | 0.1499 | 3 × 0.1499 = 0.4497 | 0.6875 |
| 5 | P4 | 0.2207 | 2 × 0.2207 = 0.4414 | 0.6875 |
| 6 | P1 | 0.333 | 1 × 0.333 = 0.333 | 0.6875 |

- The Holm-adjusted P6 is 0.6875, so P6 **does not survive cumulative Holm (m = 6)**.
- No test survives; the minimum adjusted p is 0.27 (P3).
- The "MC-borderline at the cumulative-Holm threshold" flag does not apply.

## 4. Reading (preregistration §6, verbatim for the realised null outcome)
> **Null (P6 > 0.05):** "No H7 association was detected." Scenarios with power ≥ 0.8 are "less likely at the simulated parameters" (never "excluded", "bounded" or "power ≥ 0.8").
> - *D27 specification:* that category is SM-F1 π = 0.5 at 0.04%, 0.1% and 0.4%; SM-F2 5×10 at 0.4%; and SM-F4 π = 0.5 at 0.1% and 0.4%.
> - The assumptions behind those figures: implants replace random rows; seeds are existing intermediate-incidence junctions shared by all carriers of a group; 60 replicates; B = 499.
>
> **A null does NOT exclude:**
> - scenarios with power < 0.8, including SM-F3 if low. *(D27: SM-F3 0.42; SM-F1 π = 0.2 at 0.4%, 0.28; SM-F2 10×5 at 0.4%, 0.12; SM-F2 5×10 at 0.1%, 0.33; Ref SM1, 0.05. SM-F5 was not simulated.)*
> - exact public signals (P1's domain);
> - novel private within-repertoire clusters (P5's domain);
> - families definable only with V/J, CDR1/2 or alpha context;
> - HLA-restricted families carried by fewer repertoires than simulated;
> - abundance-defined responses;
> - largely private responses (M3 suggests exposures can be mostly private);
> - single or dissimilar clonotypes;
> - "no disease-associated structure".
>
> **No secondary p value is a finding.** Diagnostics are uninterpreted if P6 > 0.05.

In the verbatim text, "intermediate-incidence" seeds means the simulation seed pool of incidence 3-15. It is not the diagnostic "intermediate" stratum (5-29), as noted in D29 F5.

**Pre-declared reporting additions (contingency file §4; fixed before the result):**
- **Null additions to "a null does NOT exclude":**
  - symmetric two-class family enrichment, which the odd aggregation cancels;
  - label-associated families carried by about 10 or fewer repertoires each.
- **Shape qualifier on "less likely at the simulated parameters":** this applies only to the simulated shape. That shape has about 25 carriers per family in one class, and every carrier carries every seed family (seeds of incidence 3-15).
- **Positive and borderline additions:** not applicable (P6 > 0.05, and the result is not MC-borderline).
- **Always:**
  - `cycle4_gate_report.md` does not exist (see §7).
  - The realised mean witness for SMF4_p50_w100 was 0.4006% (nominal 0.4%). G2 holds through other scenarios regardless.
  - The implicit selection over Biology's option set and the odd/even choice is not counted in Holm m = 6. Every result is exploratory.

## 5. Diagnostics
P6 > 0.05. The pre-declared diagnostics (preregistration §7) were **computed by the frozen runner but are NOT interpreted**, and their values are not discussed here. The runner field `diagnostics_interpretable` is `false`. The values remain in `cycle4_results.json` for audit only.

## 6. Candidates
**None.** P6 > 0.05, so the runner wrote no `candidates_hypotheses_only.json`, as the preregistration requires. The D29 F7 discrepancy about borderline labelling of the candidates file is moot, and no external database was queried.

## 7. Qualifications
1. **Adaptive selection on previously explored data.**
   - H7, its statistic (odd aggregation) and its gate were chosen after Cycles 1-3 had been seen on the same 100 repertoires (preregistration §0).
   - Blinding was procedural, not informational.
   - There is no independent validation.
   - The implicit selection over Biology's options and the odd/even choice is outside Holm m = 6.
2. **A1 and D23 F5/F6.**
   - A1 is a post hoc scope calibration of the frozen P5. It does not alter P5, its p value or R3-3.
   - D23 F5 and F6 remain binding.
   - SM-F4 mixes F5 (cross-repertoire members) with F6 (degeneracy), so it does not isolate degeneracy.
   - A1 used 40 replicates and has wide intervals.
3. **Simulation shape.**
   - Power ≥ 0.8 holds only for a very favourable public-family shape: about 25 carriers per family in one class, all carrying all seed families, with seeds of incidence 3-15 and implants replacing random rows.
   - Power collapses when families have about 5-10 carriers (0.12-0.33).
4. **Odd-aggregation cancellation.** P6 tests net directional asymmetry of the family tail. Equally strong enrichment in both classes cancels, so this null says nothing about symmetric two-class family structure. Depletion in one class remains detectable in principle (two-sided via |T|), but this was not simulated (SM-F5).
5. **CC-POP specificity is by construction.** CC-POP used balanced median splits of a label-free latent score, which odd largely cancels. Asymmetric population structure, CC4 (contamination) and CC1 at m = 320 were not simulated.
6. **CC3.** It inserts residues into private junctions only, so length shifts in shared families were not probed. Its magnitude (m = 288) has no recorded rationale.
7. **Missing gate report (addendum).**
   - `cycle4_gate_report.md`, cited at preregistration lines 59 and 246, does not exist because D27 stopped at its turn limit.
   - The preregistration was deliberately left unedited, since editing it would trip the hash gate.
   - The gate, rehearsal and freeze evidence is in:
     - `/workspace/results/statistics/08_cycle4_design/gate_cycle4_d27.json`
     - `/workspace/results/statistics/08_cycle4_design/power_simulation_cycle4_d27.json`
     - `/workspace/work/statistics/08_cycle4_d27/d27_postfreeze_record.json`
     - `/workspace/work/statistics/08_cycle4_d27/d27_hashgate_test.json`
8. **SMF4_p50_w100 witness.** The realised mean witness was 0.4006%, against a nominal 0.4%. The gate used the nominal value. G2 holds through other scenarios (e.g. SMF1_p50_w10 and SMF1_p50_w25 qualify even on CP bounds), so the gate outcome is unchanged.
9. **Construction.**
   - Families are junction_aa-only (no V/J or CDR1/2) and use 64-bit masked-key hashing.
   - Construction is transductive and label-free over all 100 repertoires, which is valid for this permutation association test but not for predictive claims.
   - No abundance information was used.

No claim is made of mechanism, antigen specificity, disease-specific receptors or validation. The null is a statement about this single frozen statistic on these 100 repertoires. It does not show that disease-associated structure is absent.

## 8. Biological interpretation requiring review, and next step
- **For the Biology Specialist and Reviewer:** the result is a pre-declared null for net-asymmetric, cross-repertoire, near-identity family occupancy. Its scope is limited by items 3-6 above.
- **Next step:** D31, the post-results Reviewer assessment of this execution and report, as planned in the pre-execution record §1. No further real-label analysis is authorised in Cycle 4.

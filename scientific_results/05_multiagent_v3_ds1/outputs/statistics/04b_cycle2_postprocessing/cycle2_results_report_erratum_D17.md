# Erratum to cycle2_results_report.md per Reviewer D17

Erratum to cycle2_results_report.md per Reviewer D17. Wording/reporting only; no numerical result of Cycle 2 changes; no recomputation; the original report is preserved unchanged.

## Header
- **Author / delegation:** tcr-ma-statistics, Delegation D18 (wording-only erratum).
  - D18 ran no computation on real labels and reran nothing.
  - The only thing D18 executed was `/workspace/work/statistics/04_cycle2_exec/04e_hash_report.py`. It is read-only: it prints sha256, size and mtime for the file paths it is given, and writes nothing.
- **Original report (not modified):** `/workspace/results/statistics/04b_cycle2_postprocessing/cycle2_results_report.md`
  - SHA-256: `2244029cf8c68faf52e05bac3bc1e4337bd874e3d512c9c5dac6dfc0427f013f`
  - 33,413 bytes; mtime 2026-11-28T17:07:07.84Z; 386 lines.
- **Review implemented:** `/workspace/results/coordination/17_reviewer_cycle2_results_review.md`
  - SHA-256: `4925cf6906b72c2ec07ff973ff771eed7341766faf6380fedb98e8955fcb6e03`
  - D17 verdict (line 1): "COMPUTATION: VALID WITH MINOR ISSUES ; INTERPRETATION: ACCEPTED WITH CORRECTIONS".
- **Status:** corrected per D17; not yet independently re-reviewed.
  - Original report line 6 ("this report has **NOT yet been independently reviewed**") was true when it was written. It is left unchanged as a historical record and is superseded by this status line.
- **Precedence:** where this erratum and the original report disagree, the erratum takes precedence for the listed wording. All text not listed here stands as written.
- **Numbers:** no numerical result of Cycle 2 changes. Every number below is either already in the original report or JSON artifacts, or is explicitly attributed to the Reviewer's (D17) hand arithmetic.

---

## 0. Corrected Cycle 2 conclusion (one paragraph; replaces the reading of report line 10 and Section 9.2)

**No H2' association was detected.** The preregistered primary statistic gave P4 p = 0.2207, with MC 95% CI 0.2125-0.2289 (single-step minP over 8 components, B = 9999). That excludes 0.05, so the result is not MC-borderline. P4 does not survive cross-cycle Holm (adjusted 0.4414), and none of the four primary tests across both cycles survives.

Under the simulation's assumptions (one motif carried by all 50 members of one class, implanted junctions forced to remain private and novel, base-null shortcut), estimated P4 power was:
- 1.00 (exact Clopper-Pearson 95% interval 0.88-1.00) for an exact 4-mer at 0.02% witness rate;
- 0.87 (0.69-0.96) for a BLOSUM-degenerate motif at 0.02%;
- 0.80 (0.61-0.92) for a background-degenerate motif at 0.05%.

These homogeneous whole-class signals are therefore less likely, not excluded. H2' is weakened by the P4 null only in this C-F7-limited sense. The result is uninformative about subset-prevalence (HLA-restricted-like) signals up to 1% witness rate, multi-motif heterogeneous signals, and signals carried partly by recurrent (shared) junctions. It does not support "no disease-associated sequence structure exists".

The conditional rules R2-4 and R2-7 to R2-11 are not interpreted (C-F8). P4adj (p = 0.9796) is uninformative, because label-covariate alignment deflates it (C-F5). ρ_Z (0.834; lower-tail p = 0.0173) is reported only as documenting that label-Z alignment, and it has no other role (Amendment §2(b)).

Two nominal, unadjusted sentinel results carry prescribed wordings:
- **C2** (p = 0.0152) is reported as a flank/length composition difference of unknown origin: technical, germline, HLA, disease, or a privateness composition shift (R2-5).
- **B0** (p = 0.029; the positive class has a private fraction higher by 0.0065) is consistent with, not confirmation of, the Cycle 1 post hoc observation, because the data are the same (R2-6).

These two results are consistent with a label-aligned covariate-composition difference of unknown origin. Neither is a finding on its own (C-F8), and neither is evidence for H2'.

In the cumulative record, Cycle 1 P3 (p = 0.045) has the A1-corrected MC 95% interval [0.032, 0.059] and remains MC-borderline. All results are exploratory, on previously explored data, without independent validation, and make no claim of antigen specificity, mechanism or validation (R2-12).

---

## 1. Required corrections (D17 REQUIRED)

### 1.1 Finding 3: superseded Cycle 1 P3 MC interval

**Sources:**
- `cycle1_results_report.md` line 29: "**[0.032, 0.059]** (A1 C2 corrected; the frozen [0.0359, 0.0545] is superseded)".
- `cycle1_results_report.md` lines 173-176: "Smaller-tail count: c = 44 of 1999 … Two-sided p = 0.045, MC 95% CI [0.0321, 0.0589]. The frozen interval [0.0359, 0.0545] was too narrow and is superseded."
- `cycle1_erratum_D8_corrections.md` line 18: "corrected MC 95% CI of the raw p [0.032, 0.059]".
- `cycle1_erratum_D8_corrections.md` line 308: "The frozen P3 MC interval (c = 89) is superseded by the A1 C2 interval (c = 44)."

A Grep of the original report for "0.0359" finds only line 127. Lines 126, 196 and 291 rely on the same superseded value implicitly, so they are corrected too.

**E1. Report line 126.** Original:
```text
- The Cycle 1 inputs match the stored Cycle 1 intervals (`vii_CF9_intervals.cross_cycle_inputs.*.matches_stored_cycle1: true`).
```
Corrected:
```text
- The Cycle 1 point p values used in the Holm step (P1 0.333, P2 0.1375, P3 0.045) equal the Cycle 1 record. The `vii_CF9_intervals.cross_cycle_inputs.*.matches_stored_cycle1: true` flags compare against the frozen Cycle 1 `results.json` intervals. For P1 and P2, which are one-sided upper-tail tests, those are also the authoritative intervals ([0.312, 0.354] and [0.122, 0.153]; `cycle1_results_report.md` lines 27-28). For P3 the frozen interval is superseded (next bullet), so its `true` flag confirms agreement with a superseded value only.
```

**E2. Report line 127.** Original:
```text
- Cycle 1 P3 is MC-borderline (CI 0.0359-0.0545).
```
Corrected:
```text
- Cycle 1 P3 is MC-borderline. Its MC 95% CI is the A1-corrected doubled interval [0.032, 0.059] (unrounded [0.0321, 0.0589], from the smaller-tail count c = 44 of 1999; `cycle1_results_report.md` lines 29 and 173-176; `cycle1_erratum_D8_corrections.md` lines 18 and 308). It supersedes the frozen interval 0.0359-0.0545 (c = 89). P3 is MC-borderline under either interval.
```

**E3. Report line 196.** Original:
```text
- **C-F9. Applies.** Intervals for every reported permutation p are in `vii_CF9_intervals`. None of the primary or secondary p values is MC-borderline. The only MC-borderline value in the record is Cycle 1 P3.
```
Corrected:
```text
- **C-F9. Applies.** Intervals for every reported permutation p are in `vii_CF9_intervals`. None of the primary or secondary p values is MC-borderline. The only MC-borderline value in the record is Cycle 1 P3, whose authoritative MC 95% CI is the A1-corrected doubled interval [0.032, 0.059]. The interval in `vii_CF9_intervals.cross_cycle_inputs.P3` (0.0359-0.0545) is the superseded frozen interval and is not to be cited. P3 is MC-borderline under either interval.
```

**E4. Report line 291.** Original:
```text
7. **MC intervals:** the stored CIs for P4, P4adj, C2 and B0 equal the recomputed CIs (`vii_CF9_intervals.stored_intervals_verification`, all match). The Cycle 1 inputs match the stored Cycle 1 intervals.
```
Corrected:
```text
7. **MC intervals:** the stored CIs for P4, P4adj, C2 and B0 equal the recomputed CIs (`vii_CF9_intervals.stored_intervals_verification`, all match). The Cycle 1 intervals recomputed by `04b` match the frozen Cycle 1 `results.json` intervals. That comparison is authoritative for P1 and P2 but not for P3: `04b_postprocess.py` line 510 calls `ci_perm(raw[k], B_CYCLE1)` without `doubled=True`, so the P3 check compared against the superseded frozen interval rather than the A1-corrected [0.032, 0.059].
```

**Note on `postprocessing_real.json` (stored output unchanged; nothing recomputed):**
- Lines 5494-5513 (`vii_CF9_intervals.cross_cycle_inputs.P3`) record c = 89, `ci95_used` [0.03590, 0.05451] and `matches_stored_cycle1: true`.
- That `true` compares against the superseded frozen value. The cause is that `04b_postprocess.py` line 510 omitted `doubled=True` for P3, a two-sided test.
- The stored output is **not** changed, and no recomputation was done. Per D17 §D, correcting the `04b` output is unnecessary. If it were done, it would have to be labelled a post-observation correction under Amendment §4.5.
- The entry's `mc_borderline_0.05: true` agrees with the corrected interval.

**Unaffected:** Holm uses point p values only. The cross-cycle Holm table (report lines 119-124), the P4 Holm sensitivity range 0.4251-0.4578 (line 128) and every conclusion are unchanged.

### 1.2 Finding 4: ρ_Z presented beyond its pre-declared role

**Rules:**
- Amendment C2-A §2(b), line 37: "Use: it only conditions the P4adj reading under C-F5. A low ρ_Z means labels align with the covariates, so P4adj is deflated. It is never evidence for or against H2'."
- C-F8 (`14_reviewer_cycle2_prereg_review.md` line 248): "No secondary or descriptive p is a finding on its own; the random-label rehearsal produced three nominal descriptors."

A Grep of the original report for "indicate" finds only lines 10 and 324. Both are corrected here. Several other ρ_Z passages already conform and are **not** changed:
- lines 146-156 (descriptive, ending with the prescribed-use quote);
- line 179 ("documents the alignment that C-F5 warns about");
- line 345 (C-F5 deflation reading).

**E5. Report line 10.** Original:
```text
**Preregistered conclusion, in one line.** P4 p = 0.2207 (MC 95% CI 0.2125-0.2289) > 0.05, so **no H2' association was detected**. The R2-3/C-F7 null wording applies, and the conditional rules R2-4, R2-7 to R2-11 are not interpreted (C-F8). Three secondary or sentinel quantities are nominal: C2 p = 0.0152, B0 p = 0.029 and ρ_Z lower-tail p = 0.0173. They indicate a label-aligned covariate-composition difference of unknown origin. They are not evidence for H2'.
```
Corrected:
```text
**Preregistered conclusion, in one line.** P4 p = 0.2207 (MC 95% CI 0.2125-0.2289) > 0.05, so **no H2' association was detected**. The R2-3/C-F7 null wording applies, and the conditional rules R2-4, R2-7 to R2-11 are not interpreted (C-F8). Two sentinel quantities with prescribed wordings are nominal. C2 p = 0.0152 is reported as a flank/length composition difference of unknown origin: technical, germline, HLA, disease, or a privateness composition shift (R2-5). B0 p = 0.029 is consistent with, not confirmation of, the Cycle 1 post hoc observation, because the data are the same (R2-6). Together they are consistent with a label-aligned covariate-composition difference of unknown origin. Neither is a finding on its own (C-F8), and neither is evidence for H2'. ρ_Z (lower-tail p = 0.0173) is reported only as documenting the label-Z alignment that deflates P4adj (Amendment §2(b); C-F5); it is not part of the composition statement.
```

**E6. Report lines 323-333 (Section 9.2 heading, "What they mean" and the "not three independent confirmations" list).** Original:
```text
### 9.2 C2, B0 and ρ_Z: what they mean and what they do not mean
**What they mean.** Three label-dependent quantities outside the primary family are nominal: C2 p = 0.0152, B0 p = 0.029 and ρ_Z lower-tail p = 0.0173. Together they indicate that the repertoire labels are associated with **covariate composition**:
- flank/length composition (C2), driven by its max component;
- private fraction (B0; positive class higher by 0.0065);
- the combined Z covariate space (ρ_Z).

**These are not three independent confirmations:**
- Z contains the private fraction (the B0 variable) and 5 C2 PCs, so ρ_Z is partly a summary of B0 and C2.
- B0 reproduces a Cycle 1 post hoc observation on the same data.
- None of the three is multiplicity-adjusted.
- The random-label rehearsal produced three nominal descriptors, and the simulated N0 sentinel rates were C2 0.058 (CP 0.048-0.069) and B0 0.0555 (CP 0.046-0.066), both nominal-or-slightly-above within simulation uncertainty.
```
Corrected:
```text
### 9.2 C2 and B0: what they mean and what they do not mean (and the restricted role of ρ_Z)
**What they mean.** Two label-dependent quantities outside the primary family carry prescribed wordings and are nominal: C2 p = 0.0152 (R2-5) and B0 p = 0.029 (R2-6). Read only through those wordings, they are consistent with the repertoire labels being associated with **covariate composition**:
- C2, driven by its max component: "a flank/length composition difference of unknown origin: technical, germline, HLA, disease, or a privateness composition shift" (R2-5);
- B0, with the positive class higher in private fraction by 0.0065: "consistent with, not confirmation of" the Cycle 1 post hoc observation, because the data are the same; never evidence for H2' (R2-6).

**ρ_Z is not part of this composition statement.** The observed ρ_Z = 0.834 (lower-tail p = 0.0173) is reported only as documenting the label-Z alignment that deflates P4adj (Section 9.3). Per Amendment §2(b), it "only conditions the P4adj reading under C-F5" and "is never evidence for or against H2'". Z contains the private fraction (the B0 variable) and 5 C2 PCs, so ρ_Z partly overlaps B0 and C2 and adds no independent support.

**C2 and B0 are not two independent confirmations:**
- B0 reproduces a Cycle 1 post hoc observation on the same data.
- The covariation of the B0 and C2 statistics under permutation was not checked (D17 §4 item 2, §6).
- Neither is multiplicity-adjusted, and "No secondary or descriptive p is a finding on its own" (C-F8).
- The random-label rehearsal produced three nominal descriptors, and the simulated N0 sentinel rates were C2 0.058 (CP 0.048-0.069) and B0 0.0555 (CP 0.046-0.066), both nominal-or-slightly-above within simulation uncertainty.
```
Report lines 335-340 ("What they do not mean" and "Not interpreted") stand unchanged. They apply to C2, B0 and ρ_Z alike.

---

## 2. Optional corrections (D17 OPTIONAL; applied)

### 2.1 Finding 5: wrong D14 hash abbreviation (report line 32)
`prerun_provenance.json` line 95 gives `"sha256": "a6d55d9545bd25a9e1f8702b4af1fb3853302202fa528f7e5aa721e019746b01"`.

Original:
```text
  - D14 review: `a6d55d95…6b29`, mtime 16:43:59Z;
```
Corrected:
```text
  - D14 review: `a6d55d95…746b01`, mtime 16:43:59Z;
```
This is a typo only. D18 did not recheck the other abbreviated hashes in lines 29-33; D17 found no other discrepancy.

### 2.2 Finding 1: single-invocation caveat and an undisclosed inspection script (report line 80, Section 2.5)
Original line 80:
```text
Caveat: the guard checks only for `cycle2_results.json`, so it cannot by itself exclude an earlier real invocation that was interrupted before writing that file. However, the window between the gate and this run's inferred start (about 13 s) leaves no room for one, and no such evidence exists.
```
Corrected line 80, followed by a new disclosure paragraph in Section 2.5:
```text
Caveat: the guard checks only for `cycle2_results.json`, so it cannot by itself exclude an earlier real invocation that was interrupted before writing that file. However, the window between the gate and this run's inferred start (about 13 s; about 12.7 s from the provenance file mtime 16:56:55.83Z, against 11.9 s of label-free setup before labels load) leaves essentially no room for one, and no such evidence exists. Even an interrupted earlier run in that window would have exposed at most the label vector, not a statistic. More fundamentally, the code and seeds were fixed (hash gate; perm seed 20261212) and the pipeline is deterministic up to BLAS last digits (Amendment §2(d)). A repeated run would therefore have reproduced the same outcome, so it could not have been used to select one.

Disclosure: `/workspace/work/statistics/04_cycle2_exec/00_inspect_rehearsal_npz.py` is an inspection script that was not reported in the original Sections 2.4-2.6.
- It is read-only by design. It loads `permutation_statistics.npz` and `label_vector.json` from the directory given as its command-line argument, prints the array shapes, the label-vector keys, label_mode, n, the label sum and P4 row 0 to stdout, and wrote no output file.
- The directory it was run on is not verifiable from the artifacts. Its docstring says it inspects the random-label rehearsal, but that is self-description only.
- The file was last modified at 2026-11-28T16:47:54.64Z (D18 `04e_hash_report.py`; sha256 90f6f6c17a891b69a91bfd18603bcb7b9ccb4ab775de8a3235383d363653ddd9). That records when it was written, not when or on what it was run.
- No real-label output existed before the run (item 1 above), and the script writes nothing, so it could not have influenced the real run or the post-processing. D17 Finding 1 judged it of no consequence.
```

### 2.3 Finding 6: Z singular values (report line 153)
Original line 153:
```text
  - The two small singular values are plausibly the unstandardised private-fraction and length columns being nearly collinear with the intercept. That is D16's inference and was not verified.
```
Corrected:
```text
  - Reviewer's hand arithmetic (D17 Finding 6; D18 did not recompute it). Singular values 2-6 (23.95, 22.66, 21.61, 20.22, 19.86) equal the C2 PC norms; for example, √(0.04490 × 129 × 99) = 23.947 and √(0.03088 × 12,771) = 19.86. The two small singular values (0.1434 and 0.00742) therefore belong to the [1, private fraction, mean eligible length] block. In the Reviewer's arithmetic they reflect the small spread of the unstandardised columns: a private-fraction SD of about 0.0144, and a mean-length SD of about 0.011 aa around a mean eligible length of about 15.0 aa. The ill-conditioning (condition number 20,360) is therefore scale-induced. The Reviewer also notes that Householder QR at this condition number gives a subspace error of about 1e-12, the `matrix_rank` tolerance (about 3e-12) is far below 0.0074, and the SVD cross-check reproduces ρ_Z to 15 digits. There is no numerical concern for P4adj or ρ_Z. This replaces D16's unverified "plausibly … nearly collinear with the intercept" inference.
```
Report line 154 stands unchanged. D18 added no new computation.

### 2.4 Finding 8: preregistration Section 1 reading (insertion in Section 9.1, after report line 308)
Inserted bullet (new text; there is no original counterpart):
```text
- **Preregistration Section 1 reading** (prereg line 19, "Weakened by a P4 null combined with the demonstrated power below"; recorded in `postprocessing_real.json` → `rule_application.prereg_section1_reading`, lines 5960-5963): H2' is weakened by the P4 null, strictly within the C-F7 scope.
  - It is weakened only for homogeneous whole-class signals of the simulated kind, which are less likely, not excluded.
  - It is uninformative about subset-prevalence (HLA-restricted-like), heterogeneous (multi-motif) and shared-junction signals, which are therefore not weakened.
  - At 0.008% witness rate it says even less (power 0.30-0.70).
  - "Weakened" is not "refuted", and it does not support "no disease-associated sequence structure exists".
```

### 2.5 Finding 7: P4adj deflation (note only, appended after report line 346)
Report line 346 reads: "D16 did not quantify how much of P4adj's position is due to deflation."

Appended note:
```text
- Note (D17 Finding 7; Reviewer's hand arithmetic from reported numbers; D18 did not recompute it). Global C-F5 deflation predicts that observed d² values shrink by about ρ_obs / E[ρ_null] = 0.834 / 0.929 ≈ 0.90 relative to the permutations. All four top-25 components shrink by about 10% (9.6-10.7%) from P4 to P4adj: exact3 10.086 → 9.067, exact4 12.965 → 11.661, red8_4 8.812 → 7.871 and red8_5 11.304 → 10.214. That is consistent with global deflation. (D18 confirmed only that these P4adj values appear in `cycle2_results.json` → `P4adj.component_obs`, lines 74-82.) D17 describes line 345 ("qualitatively what deflation predicts") as accurate for the top-25 components but incomplete for the red8 maxima. Under C-F8, this note is not used to interpret any feature, any max component or the red8_5 maxima, and no reading of the max-component behaviour is offered.
```

---

## 3. Corrections not applied, with reasons
1. **D17 §4 (Section C, the post hoc S15/S16 remark): not applicable to this report.**
   - A Grep of the original report for "S15", "S16", "m = 160" and "post hoc remark" finds nothing. The report contains no such remark, and this erratum does not add one; D17 says leaving it out is acceptable.
   - If the remark is used in the final synthesis, D17's qualifications are REQUIRED there:
     - the observed shift is imprecise (roughly 0 to 2 times the S15 magnitude);
     - the simulated C2 rate is unconditional on B0;
     - only one privateness mechanism was simulated;
     - the remark must not narrow R2-5.
   - D17's suggested wording is the appropriate form. That decision belongs to the Coordinator.
2. **Correcting `postprocessing_real.json` or `04b_postprocess.py` line 510: not done.** The delegation forbids it. D17 §D says it is unnecessary, and it would require Amendment §4.5 post-observation labelling.
3. **D17 Finding 4 context arithmetic (the share of 1 − ρ_Z attributable to private fraction): not added.** The Reviewer labelled it "post hoc, not for use as evidence". Adding a decomposition of ρ_Z would extend ρ_Z beyond its Amendment §2(b) role, which is the very issue Finding 4 corrects.
4. **D17 Finding 7's suggestion that the red8 maxima reflect "covariate-aligned contrast in those leading features": not adopted.** C-F8 bars interpreting the red8_5 feature and the candidate lists when P4 > 0.05.
5. **Edits to the original report file, including header line 6: none.** The delegation forbids modifying existing files. Line 6 is superseded by this erratum's status line.
6. **D17 §E (overall evidence assessment) and its future-work list: not incorporated.** They concern the final synthesis, not wording errors in this report.
7. **Items D17 could not verify: not investigated.** These are the B0-C2 covariation under permutation, which C2 column attains C2:max, n_unique ≈ 25,000 and the mean eligible length ≈ 15 aa. Resolving them would need new computation, which is outside a wording-only erratum.

## Artifact paths
- This erratum: `/workspace/results/statistics/04b_cycle2_postprocessing/cycle2_results_report_erratum_D17.md`
- Original report (unchanged): `/workspace/results/statistics/04b_cycle2_postprocessing/cycle2_results_report.md`
- Review: `/workspace/results/coordination/17_reviewer_cycle2_results_review.md`
- D18 file-evidence script (read-only; no output file): `/workspace/work/statistics/04_cycle2_exec/04e_hash_report.py`

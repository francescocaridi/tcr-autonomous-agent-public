# D14 reviewer handback (verbatim; saved by Coordinator)
Run 20261205T203827Z_ma_scientific_32093. Reviewer is read-only; this file is the Coordinator's transcription of the
returned handback.

---

# Review D14: cycle 4 (D10) and cycles 1-2 corrections (D11)

I did not re-run anything. Every number below comes from the reports, logs or output files. I checked code against claims by reading it, not by running it.

## 1. What I inspected
Read in full: results/statistics/c4_results.md; work/statistics/c4_plan_FROZEN.md; work/statistics/c4_addendum_PRE_FULL.md; results/statistics/c1c2_corrections.md; work/coordination/D7_reviewer_cycles1_2.md; work/statistics/c1c2corr_lrt_boot.py; results/statistics/c4_positional.tsv; work/statistics/c4_lf_reconcile2.log.
Read in part: c4_analysis_r1.py lines 55-679 (decomposition, category rule, bootstrap, secondary family, sensitivity analyses, X1-X3, addendum block, outputs); c1x_common.py (ols_hc3, bh, age_knots, logit_mle, groups); protocol sections 5, 5.1 and 6.
Grep only: c4_analysis_r1_full.log, c4_lf_reconcile.log; c4_effects.tsv (PRIMARY, SENS7, SENS8 rows); c4_lf_reconcile*.py (no labels used); c1c2corr_lrt_boot.log and .json; c1c2corr_thin_sizecheck.py and .log.
File modification order: Glob mtime ordering across work/ and results/statistics.
Not inspected: c4_pass.py, c4_verify_outputs.*, c4_addendum_lfcheck.*, c4_usage_contrib.tsv, c4_summary.json, c1c2corr_bgcheck.*, and the c1c2corr TSV/JSON files apart from the bootstrap JSON.

## 2. Overall assessment
Both pieces of work are sound. I found no critical error and no bug that changes a number.
Cycle 4 follows the frozen plan: primary endpoint beta_d with VJL cells, LOO reference and M2 (c4_analysis_r1.py:176, 353, 361); LOO reference lines 157-159; cell eligibility LOO junction count >= 20 line 147; M0-M3 with age knots refitted per subset lines 298-304; HC3 and t CIs line 310; category function lines 333-340 matches plan section 5 exactly incl. ordering of the USAGE-MEDIATED rule; secondary family of 8 BH at M2 lines 393-411; qualifier set SENS1/7/8/9 lines 438-461; X4 bootstrap with fixed design and grouped anomalous pairs lines 373-384.
The INTRINSIC category is correctly derived: lower CI bound 0.0936 > 0 and 0.1777 >= 0.5B = 0.1074 (log line 28).
The addendum was genuinely run before full mode and changes no frozen number (file order plan -> c4_analysis.py -> label-free log -> addendum feasibility check -> addendum -> c4_analysis_r1.py -> result files -> full log; c4_analysis.py never run in full mode; A1 block lines 576-642 runs after all frozen computations and after the bootstrap RNG stream; it only adds rows and keys).
The decomposition result is valid but exploratory (fifth or later look; the report says so).
The corrections largely implement D7. The parametric-bootstrap LRT recalibration is correctly designed and implemented. The "not supported" H12 readout is correct and properly described as borderline.

## 3. Critical errors
None.

## 4. Major (moderate) concerns
M1. The positional "non-germline core" claim goes beyond the data (confirmed by arithmetic on output; interpretive).
- Claim at c4_results.md:124, :162, :203.
- Largest absolute within-cell aromatic excess is at k=4 from C: +0.117 pp, q=4e-4 (c4_positional.tsv:5). That position often carries V-germline residues when untrimmed (e.g. TRBV6 CASSY Y at index 4; conceded in c1c2_corrections.md:100).
- Relative excess there (1.2%; pooled 9.9%) is similar to neighbours. "Weakest at germline aromatic positions" holds only on the J side and only on the relative scale. At k'=4 the absolute excess is +0.079 pp, comparable to core positions (:20); dividing by a large pooled frequency shrinks the relative value mechanically.
- Near-zero flank zones are expected because those positions barely vary within a cell; not evidence of location.
- ILV excess at k=4-6 from C lies where V-germline L/I residues and V-side trimming operate.
- Correction (wording): "broad across central positions k=4-10 / k'=4-10; on the relative scale, weaker at J-germline aromatic positions". Drop "non-germline core". Where ILV at k=5-6 is passed to Biology, mention less V-side trimming (retained germline residues) as an alternative.

M2. The two reports use "intrinsic" in opposite senses and must be reconciled (confirmed; matters for final report).
- c1c2_corrections.md:106 "'intrinsic CDR3 composition' is not supported" vs c4_results.md:13 "category INTRINSIC, robust".
- c1c2_corrections.md:103 explains attenuation by germline residues in the window. Cycle 4 shows the germline-implied component carries little of the label effect: beta_e = +0.037 [-0.030, +0.105], mostly J2-7 (c4_results.md:15, 112). That explains between-repertoire variation in f, not why T1D differs.
- The c4 qualification is logically coherent: by additivity and R^2(e ~ M3 + V/J/length fractions) = 1.000 (c4_lf_reconcile.log:13), the label effect on d after that adjustment must be about +0.018. Two statements hold together: the excess is not germline-implied (within germline-matched cells); the excess is linearly predicted by V-gene usage across repertoires (R^2 0.76; partial R^2 0.61 given M3).
- Correction (wording): never use bare "intrinsic" in summaries. Use e.g. "within-cell (germline-matched) excess, statistically coupled to a V-usage/age/HLA repertoire axis". Update corrections section 3 so it no longer implies the germline component carries the T1D effect.

M3. The E1 withdrawal goes further than its own new evidence (confirmed; also corrects D7).
- D7 called the R1-thin bias "confirmed for the candidate incidence range". The new check shows at the candidates' incidence (20-49) thinned hits imply T1D/NEG = 0.998; age-adjusted slope -0.003 [-0.032, +0.026] (c1c2corr_thin_sizecheck.log:21). Thinning removes ~97%+ of the ~10.7% size advantage there. Substantial over-correction only from incidence 100 upward (2.5-4%).
- "biased ... neither support nor refute" (c1c2_corrections.md:57) is too strong for candidate-range sequences.
- Correction (wording): R1-thin is roughly size-neutral at low and moderate incidence and increasingly over-corrects at high incidence. It keeps only 47.8% of entries, so its nulls are weakly informative, not invalid. The NEG excess at stringent thresholds plausibly comes from higher-incidence columns (untested). Final size reading ("age band x size jointly; residual unresolved") unaffected.

## 5. Minor issues and reporting gaps
1. "e is an exact linear function of usage fractions" (c4_results.md:149): e is linear in joint VJL cell fractions; the LOO reference makes even that inexact; linearity on marginal V/J/length fractions is empirical (R^2 1.000 to 3 dp). Cosmetic.
2. Hydrophobic co-variation asserted without check (c4_results.md:152); only aromatic d was regressed on usage. Cosmetic.
3. Robustness qualifier partly redundant: SENS7 FULL and EQW near-identical to LOO by construction (0.1774/0.1774 vs 0.1777; c4_effects.tsv:10, 69, 72). In practice "5/5 robust" tests batch exclusion, gene-resolved V and M3. Frozen rule applied correctly.
4. Direction of dependence bias unknown (c4_results.md:188): relatives on opposite sides (T1D vs FDR) would make SEs conservative; within-label clustering anti-conservative.
5. Strong dependence on adjustment set: 0.49 (M0) -> 0.29 (M1) -> 0.18 (M2) -> 0.12 (M3); r(d, age) = -0.46. Trajectory belongs next to the headline.
6. Bootstrap script provenance: header refers to "the first run started at 2026-12-05T16:38:32" (c1c2corr_lrt_boot.py:15), so edited after that run began; final summarise output has a "role" field earlier passes lack (log lines 43 vs 118). "Rule fixed before any p-value" is self-attested only. Impact nil (B=1000 0.075; B=2000 0.070; both "not supported"; p-values identical across summarise passes). Disclose the post-run edit.
7. Quasi-separation in null model: nine repertoires with fitted p0 < 1e-6 under COV; applies equally to null and alternative; not an error; note alongside convergence diagnostics.
8. Exploratory families: plan asked for BH within each exploratory family; none reported for X1. Cosmetic.

## 6. Computations not verified
All reported estimates; "exit 0" status; c4_pass.py cell construction. Indirect only: asserts at c4_analysis_r1.py lines 196 and 252 (f* reproduces cycle-1 f exactly for every cell definition; positional arrays reproduce VJL decomposition), both pass in log lines 11 and 20. c4_verify_outputs integrity claims, HLA column composition, bgcheck -0.68 reconciliation.

## 7. Claims that remain unsupported
That the excess lies in non-templated or N-region sequence (M1). That HLA-driven selection, TRB haplotype, age/thymic output or technical factors cause the usage-composition axis (all untested candidates; labelled as such). Any mechanism or antigen-specificity reading.

## 8. Proportionality
All corrections are wording changes. No new computation on cycle 4 or the corrections requested. Directly estimating beta_d after M3 + V/J/length fractions is unnecessary (identity pins it near +0.018; another label look). Cycle-4 qualifier set and addendum proportionate; COVX withdrawal appropriately conservative.

## 9. Advisory for the final cycle (protocol 5.1)
Expected gain from another aromatic look is low: bracketed at ~+0.18 at M2 without usage adjustment and ~+0.02-0.04 with full usage adjustment; a low-dimensional usage axis would only show how concentrated the coupling is and, because it correlates with age, HLA and depth, cannot separate competing explanations. Risks if pursued: a NEG-only usage predictor uses labels (not label-free), creates in-sample/out-of-sample residual-variance asymmetry (~(610-77)/610), needs cross-fitting; number of usage PCs is a forking path; over-adjustment if HLA/disease shapes V usage; >= sixth look.
Scientifically distinct alternatives (e.g. unresolved cycle-2 residual under continuous age conditioning, or an unexplored representation) are more likely to yield new information, with their own risks (re-examining a post hoc finding; depth dependence and leakage in similarity representations; need for a frozen primary readout). Choice belongs to the Coordinator.

## 10. Verdict per finding
| Finding | Verdict |
|---|---|
| C4 primary beta_d +0.178 [0.094, 0.262], INTRINSIC, qualifier robust | Valid; correctly derived; exploratory; qualifier partly redundant; strong adjustment-set dependence |
| C4 share 0.83 [0.60, 1.19] | Valid; assumes independent repertoires |
| A1 fixed-weight (DS) sensitivity | Valid; genuinely pre-full; supports "not an artefact of aggregation weights" |
| C4 section 10 reconciliation with +0.018 | Coherent and correctly qualified; "exact linear" wording needs fixing |
| Secondary F/Y/W/ILV within-cell (BH) | Valid |
| X2 positional | Numbers correct; "broad central" supported; "non-germline core" not supported (M1) |
| X3/E2 formally met, substantively weak; E3 indeterminate | Correct |
| H12 recalibrated: not supported (Bonf p_boot 0.070, MC95 0.045-0.098) | Correct design and implementation; properly qualified as borderline |
| COVX withdrawn | Appropriate |
| E1 withdrawal and thinning check | Check sound; withdrawal too broad for candidate-range incidence (M3) |
| S2 aromatic wording (55-100%, usage-associated) | Faithful to D7; must be integrated with c4 (M2) |
| E2/S5 cosmetic items | Faithful |

## 11. Recommendation
Minor revision: wording only, no new computation. Priority: (1) M2 reconcile "intrinsic"; (2) M1 replace "non-germline core"; (3) M3 incidence-dependent R1-thin description; (4) cosmetic items in section 5.

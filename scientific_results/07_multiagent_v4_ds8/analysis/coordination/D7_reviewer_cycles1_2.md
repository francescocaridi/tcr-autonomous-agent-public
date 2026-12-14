# Recovered D7 reviewer handback

Source scientific run: 20261205T090541Z_ma_scientific_25442

Recovered verbatim from the completed task notification in the original agent event log. This is existing reviewer output, not a new review, researcher instruction, or scientific delegation.

D7 completed before interruption. Its corrections have not yet been implemented.

---

# Review of D7 (cumulative): cycles 1 and 2, DS8 TCRb

## 1. Scope and what I inspected
This is a read-only review. I re-ran nothing, and none of the numbers below are my own reproductions.

- **Read in full:** `/workspace/results/statistics/c1x_results.md`, `/workspace/results/statistics/c2_results.md`, `/workspace/results/biology/c2_interpretation.md`, `/workspace/work/statistics/c1x_common.py`, `/workspace/work/statistics/c1x_cv.py`.
- **Read in part:** `c2_predict.py` lines 75-189 (selection, nesting, models).
- **Searched (Grep) only:**
  - Code: `c1x_assoc.py` (LRT and df logic), `c1x_posthoc.py` (differential-penalty class and section 4), `c1x_posthoc2_aromatic.py`, `c2_common.py` (thinning, folds, CMH), `c2_screen.py`, `c2_posthoc.py`.
  - Plan: the decision rules in `c1x_plan_FROZEN.md`.
  - Rules and contract: protocol section 5.1 and `data_contract_brief.md`.
  - Logs: `c1x_assoc.log`, `c1x_cv_full.log`, `c1x_posthoc.log`, `c1x_posthoc2_aromatic.log`, `c1x_posthoc2_checks.log`, `c2_screen.log`, `c2_predict.log`, `c2_posthoc.log`.
- **Not read** (turn budget): `c2_plan_FROZEN.md`, the shared analysis brief, `c1_data_audit.md`, `c1x_features_pass.py`, `c1x_posthoc2_checks.py`, `c2_build_incidence.py`, `c2_characterise.py`, and the output TSV/JSON files.

## 2. Overall assessment
Most of the work is sound. The core conclusions largely stand.

- **Leakage:** none found.
  - Cycle 1: age knots, scaling and C are fitted inside folds (`c1x_cv.py:65-118`).
  - Cycle 2: sequence selection uses inner cross-fitting, and test features are the mean of the 5 inner selections (`c2_predict.py:117-138`).
  - The permutation check re-runs the whole pipeline, including fold construction (`c1x_cv.py:279-283`; null mean 0.501).
  - Label-free transductive steps (rare-category pooling, incidence ≥5 eligibility, the batch flag) are acceptable.
- **study_group_description** is used only for subset selection and descriptive displays (Grep across all c1x/c2 scripts).
- **Spot-checked numbers all match the logs:**
  - Block LRTs, including H12 LR=107.71, df=68, p_bonf=0.00772.
  - Aromatic M0/M1/M2.
  - dAUC -0.0084 [-0.0296, +0.0121] and the repeat mean -0.0044.
  - Permutation p=0.0099.
  - Differential-penalty runs: +0.0023 [-0.0106, +0.0157], and the subset values -0.0767 / -0.0063.
  - The Holm family (0.012 / 0.22 / 0.45 / 1 / 1 / 1).
  - The raw-usage adjusted estimate +0.018 [-0.039, +0.075] and within-NEG R²=0.896.

Two readouts need correction or qualification (sections 3 and 4), and the aromatic finding needs narrower wording.

## 3. Confirmed problems

**E1. The cycle-2 size equaliser (R1-thin) is not size-neutral; it penalises larger repertoires. Material for the size-artefact reading in readout (b) and for the M1 reading; readout (a) is unaffected.**
- **Evidence:**
  - `c2_common.py:206-207` keeps each presence entry with probability n_min/n_i.
  - The data contract says each junction_aa occurs at most once per repertoire.
  - Therefore the expected thinned hit count for a repertoire is n_min × (hits_i / n_i), which is proportional to the per-10^5 burden.
  - `c2_results.md` §8.4 reports that the per-10^5 burden of the incidence-matched background falls with log size (Spearman -0.68 in negatives). Presence is sublinear in size.
  - So for columns in the candidates' incidence range, thinned hits *decrease* with size. T1D repertoires are about 1.11× larger, so thinning biases results towards NEG-enrichment.
- **Symptoms in the outputs fit this:**
  - The thinned P0 shows an excess of NEG-enriched sequences at 1e-2 and 1e-3 (p=0.005 each). The report lists this but does not interpret it.
  - M1_thin T1D vs CTRL AUC is 0.422, below chance (`c2_predict.log:63`).
  - All five M1_thin fold AUCs are ≤0.513.
- **Impact:** "vanishes under size equalisation" and "M1 is size-driven (0.495)" are not valid evidence. The frozen rule was applied correctly, but its instrument is biased. The size-artefact reading must rest on the S1/S3 stratified analyses instead. Those remove most of the excess (174/37.7 falls to 174/117.5-138.2) but not all of it.
- **Scope:** confirmed by the code plus the reported statistic, for the candidate incidence range (median about 46). The size of the bias across all 954k thinned columns is unverified.
- **Minimum correction:** stop citing R1-thin as evidence of size neutrality in `c2_results.md` §4, §7(a)/(b) and in Biology §4. Optionally, check thinned background hits against original log size within negatives, by incidence bin.

**E2. Reporting slips. These are cosmetic.**
- The headline "+0.018" model uses 150 adjustment columns (df=759; `c1x_posthoc2_aromatic.log:91`). The "184 columns" figure belongs to the +0.000 model that also adjusts for flank CLR (line 94).
- `c1x_cv.json` still holds NaN subset CIs. This is acknowledged in the report.
- Biology §2.1 quotes "+4% relative". That is the unadjusted group-mean difference; the M2-adjusted shift is about +1.2% relative (+0.00097 on 0.0822).

## 4. Major concerns (suspected, not confirmed)

**S1. The H12 block LRT may be anti-conservative. This could change the frozen "SUPPORTED (association)" readout.**
- The full model has about 98 parameters, 298 events and n=908, so p/n ≈ 0.11 (`c1x_assoc.log:14`).
- In logistic regression at this ratio, the LR statistic is known to be inflated relative to χ²_df, by roughly 10-20% or more when the covariates carry real signal. This comes from my own knowledge (Sur & Candès, PNAS 2019), not from anything checked this session.
- An inflation of about 1.12-1.2 would move p_bonf from 0.008 to roughly 0.07-0.2.
- The df handling itself is correct (rank difference, CLR blocks with one column dropped).
- **Check:** a parametric bootstrap of LR under the fitted COV-only model (about 500-1,000 simulations, minutes of compute), also for the AA block. Until then, call H12 "nominally supported (asymptotic χ²)".

**S2. Aromatic decomposition: the attenuation is real in-sample, but "~89%" and "usage-mediated" overstate it.**
- **Overfitting and collinearity are not the explanation.**
  - With 150 columns and df=759, the OLS label coefficient stays unbiased under linearity.
  - The CI is narrow because usage explains R²≈0.90 of the outcome.
  - M3 (+0.167) lies well outside the adjusted CI [-0.039, +0.075], so the attenuation is not a variance artefact.
  - The negative HC3 variance diagonals affect only non-label coefficients.
- **The 89% is the most extreme of several representations.**
  - V-family CLR + J + LEN at M3: +0.072 (p=0.045), a 57% reduction.
  - M2 + VJ + LEN (CLR): +0.123 (p=0.0006).
  - Raw V-gene: +0.018. With flank CLR: +0.000.
  - The plausible range is about 55-100%. The CI gives a lower bound of about 55%.
- **The flank-CLR model over-adjusts.** Flank composition is part of the same CDR3 composition (correlation +0.236; log line 87). It should not be counted as support.
- **The central window [4, L-4) contains germline residues.** From my own knowledge (germline sequences not verified this session):
  - TRBV6-family CASSY… places a V-encoded Y at index 4.
  - TRBJ2-7 …SYEQYF, TRBJ1-2 …NYGYTF and TRBJ2-1 …SYNEQFF place J-encoded Y at L-5/L-6.
  - The aromatic scalar is therefore partly a germline-weighted usage score by construction. This fits J alone giving R²=0.66.
- **Technical V resolution may be mixed in.** The raw V-gene fractions include `_famonly` resolution categories, so part of the adjustment is for technical V resolution, which is itself label-associated.
- **Supported reading:** the conditional aromatic shift is mostly not separable from small, coordinated V/J/length usage shifts. "Usage-associated" is supported. "Usage-mediated" implies a causal path that has not been shown. `c1x_results.md` §9 ("NOT demonstrably intrinsic") is appropriately cautious; the coordinator's "89% explained" summary is not.

**S3. Single shared C (claim 3): the differential-penalty sensitivity addresses it adequately.**
- Covariates are multiplied by s after scaling (`c1x_posthoc.py:101-114`), so their penalty is divided by s².
- At (C=0.01, s=100), the effective covariate C is 100, matching what COV alone chose. The s grid edge is therefore not binding in substance.
- WEAKENED is robust: the differential-penalty upper bound is +0.0157, below 0.02, and 4 of the 6 completed seeds are above 0. I agree the remaining repeats are low-value.
- **Caveats:**
  - Robustness now rests on a post hoc fix, because the frozen model was biased (the T1D-vs-CTRL subset shows this strongly).
  - The grouped bootstrap of pooled out-of-fold scores treats the fitted fold models as fixed, so the CIs are optimistic.
  - Grouping covers only 3 related pairs; wider family structure cannot be recovered.
  - Seed-repeat SDs measure partitioning variability, not sampling uncertainty. The report states this correctly.

**S4. The cycle-2 post hoc residual excess (Fisher statistic under stratified permutation) is a valid test but has a strong alternative explanation.**
- Any statistic is valid under within-stratum permutation.
- But the strata use only 3 age bands, while age alone gives AUC 0.77 and the T1D-enriched candidates are age-linked within negatives (Holm 0.049; ratio burden vs age ρ=-0.21).
- Residual within-band age confounding could therefore produce the excess.
- Several p-values sit at the permutation floor (1/201), and the test was chosen after seeing the frozen null.
- "Hypothesis-generating" is the correct label. Biology §4, "size artefact is a sufficient explanation", is overstated, especially given E1.

**S5. Biology §5, the "positive control / upper bound" reading, is partly circular.**
- The DQ6.2-linked sequence was found by the same screen.
- It shows only that a single sequence with roughly a 10-fold carriage difference (3% vs 17-29%) at incidence about 66 is detectable.
- It does not bound diffuse effects or effects at other incidences. Call it an "existence demonstration".
- The HLA-linked reading itself is well supported: OR about 1,000 in negatives, and the association is lost under DQ stratification.

## 5. Minor issues
- **HLA coding is consistent.** Partially NA genotypes become "undetermined" unless a carrier allele is present, and an all-empty indicator is included.
  - The COVX allele columns code untyped as non-carrier, but the HLA indicator block is also in COVX, so this is acceptable.
  - Cycle 2 codes HLA differently (8 markers + 3 indicators, fixed C=1). Even so, its M0 has the same AUC and CI as cycle-1 COV (0.811 [0.780, 0.840]). This is probably a coincidence; I did not verify it.
- **P2 exchangeability:** 55 repertoires fall in single-label strata and contribute nothing (`c2_screen.log:5`). Within-label family clustering could make all the permutation nulls anti-conservative.
- **V/J "marginal only":** the per-feature conditional null reflects limited sensitivity, not absence. The decomposition itself shows a coordinated joint usage shift.

## 6. Prioritised corrections
1. **(Material)** Fix E1. Withdraw R1-thin as size-neutral evidence and rest the size-artefact reading on S1/S3. Keep the residual unresolved and flag age-within-band as the leading alternative. The optional size-neutrality check is cheap.
2. **(Material)** Calibrate the H12 and AA block LRTs by parametric bootstrap, and relabel H12 until that is done.
3. **(Material, interpretation)** Report the aromatic attenuation as a range (about 55-100%), drop the flank-CLR model as evidence, and state the germline-in-window issue. Use "usage-associated", not "usage-mediated". Qualify the frozen "H1 composition SUPPORT" as not separable from usage.
4. **(Moderate)** Update Biology:
   - +4% unadjusted vs +1.2% adjusted.
   - The size artefact explains "most of" the excess, not all of it.
   - Requalify the positive-control claim.
   - E1 (usage/window) is now largely supported, and §1's "one conditional association survives" needs that qualifier.
5. **(Cosmetic)** Correct "184" to 150 for the headline model, describe the bootstrap CIs as conditional on fitted models, and note the NaN CIs left in JSON.

All of these cost minutes of compute or are wording changes. They are proportionate. I would not require completing the differential-penalty repeats, reconstructing family structure, or doing further cycle-2 refinement beyond item 1. The remaining cycle-2 questions belong in the cycle-3 design.

## 7. Verdict on each main finding

| Finding | Verdict |
|---|---|
| H1 length INCONCLUSIVE | Valid. Weakly informative (CI -0.18 to +0.13). |
| Aromatic M2 +0.215 SD, q=0.007, same sign vs CTRL and FDR | Valid as an exploratory covariate/HLA-conditional association. Tiny in absolute terms. "Intrinsic CDR3 composition" is unsupported; it is largely usage-linked. |
| V/J marginal only | Valid, but limited sensitivity: conditional non-significance ≠ absence. |
| H3 WEAKENED (beyond covariates) | Valid and robust to the single-C issue, given the optimistic CIs. |
| H12 LRT p_bonf=0.0077 | Possibly anti-conservative. Needs calibration before it can be called SUPPORTED. |
| Post hoc usage decomposition | Valid in-sample attenuation. The "89%" figure and "mediated" are overstated. |
| C2 predictive increment null | Valid and informative for exact-identity incidence. |
| C2 marginal excess = size artefact | Largely supported by S1/S3; the thinning evidence is invalid; the residual is unexplained. |
| C2 conditional P1/P2 not supported | Valid frozen readout, low sensitivity. The post hoc residual is hypothesis-generating, with residual age confounding as the main alternative. |
| FWER NEG sequence is DQB1*06:02-linked | Valid and well supported. |

## 8. Recommendation
**Revise.** The needed revisions are minor to moderate. No critical error invalidates the main conclusions. One confirmed instrument bias (E1) and one suspected inferential issue (S1) change two specific readouts, and the aromatic finding needs narrower wording.

## 9. Validity risks for the planned next directions

**(a) Cycle 3: similarity-neighbourhood / convergent-family representation**
- **Depth dependence.** Neighbour counts depend on depth even more strongly than exact incidence does. E1 shows that presence-level thinning penalises larger repertoires. Pre-specify a size model and check that it is flat in negatives, such as expected occupancy as a function of log size and incidence.
- **Leakage.** Cluster definitions (radius, metric, V handling) must be label-free and fixed before labels are seen. Any label-aware cluster selection must happen inside training folds. Do not tune the radius on real-label results; freeze a small grid with its own multiplicity correction.
- **Generation bias.** Short, high-Pgen CDR3s dominate neighbourhoods and are age- and HLA-linked, as in cycle 2. Use incidence- and length-matched or Pgen-aware nulls. Avoid V-keyed definitions, because V resolution is label- and batch-associated.
- **Overlap.** Clusters overlap, so per-cluster tests are correlated. Use repertoire-level permutation with maxT or a small frozen primary family.
- **Conditioning and positive control.** Use continuous age/size/HLA conditioning rather than 3 coarse age bands. Recovering the DQ6.2 clonotype's family would be a sensible pre-specified positive control.

**(b) Cycle 4: composition within V-gene × J × length cells**
- **Cell definition.** About 15.6% of V calls are family-only and 6.2% are ambiguous (slash). Set the rule label-free (for example, V family or exclusion of ambiguous calls) and run the alternative as a sensitivity.
- **Germline position.** Germline residues still sit at variable positions because trimming varies. Use germline-anchored or position-resolved attribution, with consensus germline derived across the whole dataset.
- **Aggregation weights.** Aggregate within-cell deviations with fixed, label-free pooled-cell weights, not each repertoire's own usage weights, which would bring usage back in. Set minimum cell counts and shrinkage label-free. Adjust for depth, because within-cell noise depends on depth.
- **Estimand and expectations.** This answers "beyond usage", not "does T1D differ". The expected effect is about 0.02-0.07 marginal SD, so power is low. Pre-specify an informativeness or equivalence margin so a null is reported as "not demonstrably intrinsic, CI excludes ≥X" rather than as absence.
- **Selection history.** This is at least the fifth look at a selected feature. Keep one primary endpoint (central aromatic within cells) and one sensitivity (F/Y), label the cycle exploratory, and keep HLA in the adjustment set, since HLA is associated with aromatic content within each label.
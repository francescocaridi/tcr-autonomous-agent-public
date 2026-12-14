# Shared scientific state — CONTINUATION run 20261211T160500Z_ma_scientific_4985

Investigation: 20261210T200828Z_ma_scientific_1451 (same investigation; NOT a replication).
Parent run: 20261211T105908Z_ma_scientific_1337. Current run: 20261211T160500Z_ma_scientific_4985.
State file (Coordinator-owned; specialists READ-ONLY): /workspace/work/coordination/state_continuation_20261211T160500Z_ma_scientific_4985.md
Inherited states (preserved unchanged): work/coordination/state.md (run 1451: s0 data contract, cycle 1);
state_continuation_20261211T011500Z_ma_scientific_5306.md (cycle 2, DEC-04..07);
state_continuation_20261211T105908Z_ma_scientific_1337.md (cycle 3 evidence E-D13/E-D14, DEC-08/09). Read those for detail.
Protocol: /workspace/protocols/multiagent_pilot_v4_ds8_kmer_guided.md

## R. Continuation reconciliation (Coordinator, start of run 4985)
- Provenance: results/coordination/continuation_20261211T160500Z_ma_scientific_4985_provenance.json (1337 -> 4985; 215 files).
- Latest inherited state = state_continuation_..._1337.md. Last entries: D15-D18 (Reviewer) + D19 (Statistics) "DISPATCHED"
  as one parallel batch (DEC-09).
- Glob of work/ and results/ for D15-D29/d15-d29: NO artifacts (no D19 frozen plan, no d19_* scripts, no archived review
  reports; results/statistics newest = D14_*, work/statistics newest = d14_*). Reviewers are read-only, so their reports could
  survive only via Coordinator archiving -> none. D19 was instructed to write a frozen plan first -> none exists.
  => D15, D16, D17, D18, D19: INTERRUPTED / NOT COMPLETED. All five CHARGED (conservative). No H10/H7b computation exists.
- Unrecorded extra attempts in run 1337: not plausible (single parallel batch blocks further dispatch until it returns; no
  return evidence). No reserve charged (same rationale as run 5306 for D10/D11). One extra reserve would not change decisions.
- Coordinator re-verified against primary artifacts this run: D14_H8c_dauc_table.tsv (primary +0.0001, p=0.039; M3 vs M0
  -0.0010 p=0.98; M1 vs M0 -0.0012 p=0.997; no Holm survivor); D13_scan_results.json (max|Z| 4.502 < null q95 4.949; S-B 4.318
  < 4.914); D14_H9_anatomy_results.json (PRIMARY Kd beyond S+Kf DR3 +0.0212).
- Wall clock: this run assumes a fresh 180-min safety limit from its start (~16:05Z).

## 0. Verified data contract (unchanged; full text state.md s0; summary in 1337 state s0)
- 908 TRB repertoires (TSV: junction_aa, v_call, j_call, d_call, templates) + metadata.csv. 298 T1D / 610 negatives
  (CTRL 131, FDR 433, SDR 46). study_group_description label-revealing: NEVER feature/target proxy. templates NOT established
  abundance. No alpha chain, antigen labels, batch IDs, family IDs, nucleotide sequences. HLA "a1;a2" codes, "NA"/"9901"
  tokens, decoding unverified. Missing sex "EMPTY" = own category. Confounders: age (AUC 0.714), sex, depth (0.613), HLA (0.685).
- Engines: work/statistics/d08_common.py (E1-fixed; do NOT edit inherited files); d14_common.py (stratum kernel, DEV-1 fixed).

## 1. Investigation status
- Cycles: 1 COMPLETED+REVIEWED. 2 EXECUTED (D08, D09), UNREVIEWED (D10 interrupted, D12 failed, D17/D18 interrupted).
  3 EXECUTED (D13, D14), UNREVIEWED (D15/D16 interrupted). 4 OPENED by DEC-09 (H10, H7b) but NO evidence produced (D19
  interrupted) -> cycle 4 continues (not a new cycle). Cycle 5 remains available.
- Delegation attempts charged at run start: 19/35 (D01-D06, D07-U, D08-D19). Remaining: 16. Next ID: D20.
- UPDATE: D20-D23 completed (23/35). Cycles 2-3 REVIEWED. Cycle 4 executing (D24, D25 Statistics; D26 Biology) -> 26/35, remaining 9.
- Completed: D01-D05, D08, D09, D11, D13, D14. Failed: D12. Interrupted: D06, D10, D15-D19. Unverified reserve: D07-U.
- Real-label analyses performed (artifact-verified): D02 (metadata), D03 (cycle-1), D08 (H6), D09 (H3 + DV-1), D13 (H7 +
  post-hoc PH1-6), D14 (H8 run-1 + corrected H8c; H9-opt imprint score). H9 anatomy label-free w.r.t. T1D (negatives only).

## 2. Hypothesis register
| ID | Short | Status | Real-label run? |
|----|-------|--------|-----------------|
| H1 | Global central 3-mer composition differs (marginal/conditional) | executed+REVIEWED (D03/D04) | yes |
| H2 | Central vs flank localisation | partial, executed+REVIEWED; no N-D-N attribution | yes |
| H4 | HLA class II mediation + HLA positive control | executed+REVIEWED | yes |
| H5 | Redundancy with length/V/J/1-2-mers | executed+REVIEWED | yes |
| H6 | Expanded (templates>=2) compartment 3-mers carry non-HLA structure | frozen+executed (D08); UNREVIEWED | yes |
| H3 | Sparse central 4-mer carrier burden | frozen+executed (D09) + post-hoc DV-1; UNREVIEWED | yes |
| C2-3 | TRBJ2-7 EQYV germline vs technical | executed label-free (D08 A4); UNREVIEWED | descriptive OR |
| H7 | Rare T1D-enriched 4-mers: motif-level vs sample-level vs artefact | frozen+executed (D13) + post-hoc; UNREVIEWED | yes |
| H8 | HLA-restricted (effect-modified) disease 3-mer structure | frozen+executed (D14) + post-hoc corrected kernel; UNREVIEWED | yes |
| H9 | HLA-imprint anatomy (germline usage vs central 3-mers) + imprint score share | frozen+executed (D14); UNREVIEWED | imprint-score part yes |
| H10 | HLA class II imprint persists in central 3-mers WITHIN fixed TRBV genes | DISPATCHED D25 (cycle 4); not yet frozen/executed | no (label-free) |
| H7b | Rare-4-mer upper-tail excess (D21: real under frozen strata) / HVVW tracks HLA background | DISPATCHED D24 (cycle 4), post-hoc exploratory | (will be yes) |
| H11 | Antigen-informed k-mer similarity to literature islet-antigen CDR3b (vs control specificities) | CANDIDATE cycle 5; feasibility via D26 | no |
(Review status update: H6, H3, H7, H8, H9 now executed+REVIEWED (D20-D23), with corrected wording of record in s4.)

## 3. Evidence register (summary; detail + numbers in 1337 state s3 and artifacts)
- Cycle 1 (REVIEWED): marginal B0->B0+Kc dAUC 0.039 [0.027,0.053] p<=0.001; HLA-conditional 0.0047 p<=0.002 (detectable,
  negligible); label info in central 3-mer composition largely redundant with HLA class II genotype (corrected wording, state.md s4).
- Cycle 2 (UNREVIEWED): H6 primary -0.0009 p=0.881; H3 frozen -0.0224 p=0.0216 not accepted as evidence (DEC-06), DV-1 null.
- Cycle 3 (UNREVIEWED): H7 no motif FWER-significant (HVVW 25/298 vs 8/610 best, FW p 0.36); selection reproduces enrichment;
  burden shift = depth. H8 corrected: no detectable HLA-restricted structure (posctrl-characterised sensitivity ~>=0.03
  within-stratum AUC). H9: imprint mostly V/J/length; deep-central adds +0.018..0.027; imprint score explains ~all marginal
  T1D 3-mer gain (share 0.997).

## 4. Review and correction register
- R-D04 (cycle 1): corrections adopted (state.md s4). E1 fixed in d08 code.
- Cycles 2 and 3 REVIEWED this run (D20-D23, archived results/coordination/D2{0,1,2,3}_reviewer_report_*.md). All four: "revise",
  NO redo; NO confirmed computational error or leakage in D08/D09/D13/D14 code inspected. d08 engine leakage-free, E1 fixed (D23).
  DEV-1 fix in d14 correct and legitimately handled (D20).
- R-D23 (D08) MATERIAL: (M-a) B3 "marginal Kexp gain matched by depth-matched singletons" was NEVER TESTED marginally (B3 is
  Hx-conditional; difference of two nulls) -> attribution UNSUPPORTED; fix = add E18 (B0e+Kt1m) vs E1 or drop attribution.
  Observation: marginal Kexp gain +0.021 vs CTRL but +0.003 [-0.005,0.010] vs FDR (fits genetic background/HLA). (M-b) parametric-
  bootstrap (pboot) null may be too narrow (generator in-sample AUC 0.891 vs CV 0.836; pboot q95 0.0006 vs strat-perm 0.0014)
  -> calibration check from saved null matrices; affects A2 (S|H, Kc|H p=0.004) and D14 p=0.039. STATUS: delegated D24.
- R-D22 (D09) MATERIAL (wording/interpretation): DEC-06 conclusion legitimate but reasoning partly wrong: frozen p (0.0216; MC range
  ~0.011-0.035) is valid against its null; H3 not supported because frozen support criteria (dAUC_HX>=0.01 AND CI lb>0) fail ->
  frozen category "detectable, negligible"; dAUC_HX -0.022 CI entirely <0. Marginal +0.0042 = weak, post-hoc, non-robust,
  plausibly HLA/depth-linked (weakening flags: thinning +0.0003; grouped CV +0.0012; burden predicts DR4/DQ8 among negatives as
  well as T1D; nothing beyond Kc). Motif list = "repeatedly selected across overlapping folds", witness rates selection-inflated.
  STATUS: wording ADOPTED below (no recomputation needed).
- R-D21 (D13) MATERIAL (interpretation): "noise tail"/"selection reproduces enrichment" REJECTED as worded: under frozen S-A strata
  the real upper tail is heavier than null (rare motifs Z>=3.5: 23 vs 8.7 exp, p=0.0005; all motifs Z>=3: 194 vs 116); part tracks
  n_rows (log10 clonotype count = depth AND richness, not separable); small residual excess with decile strata (post-hoc, nominal,
  smallest of ~12 correlated tail tests). HVVW-HLA link: descriptive only (Z attenuation with HLA strata not controlled for
  efficiency loss). (iii) disfavoured for contamination/exact public sharing only (no Pgen model). Unverified: missing ages ->
  np.digitize would place NaN in >=40 band (check). STATUS: wording ADOPTED below; missing-age check + HLA tail test -> D24.
- R-D20 (D14) MATERIAL (wording): H8 p=0.039 is NOT evidence of effect modification (likely shrinkage/tuning artefact: lambda at
  bound 44/50 folds; weight grid excludes theta=1; CI includes 0); sensitivity statement must be restricted to PC-B construct;
  H9 "imprint mostly carried by V/J/length" REJECTED as worded. Optional cheap check (fold-level lambda/weights; null-draw
  correlation M1-M0 vs M3-M1). STATUS: wording ADOPTED below; optional check -> D24.

### CORRECTED WORDING OF RECORD (cycles 2-3; Coordinator-adopted from D20-D23; replaces specialist wording)
- H6 (D08): "Central 3-mer composition of multi-template (templates>=2) junctions adds no detectable T1D information beyond
  B0e+HLA (dAUC -0.0009, p=0.881; lambda at upper bound 40/50 folds; minimum detectable effect not quantified). Its marginal gain
  (+0.014) adds nothing beyond whole-repertoire unique composition (-0.0007) and disappears under HLA conditioning. Whether
  depth-matched singletons give a similar marginal gain was not tested [pending D24 E18]." Not "antigen-experienced" except as hypothesis.
- A1: no reproducible per-k-mer residual structure detected after Hrich (rho -0.04); coarse H borderline. Not "absent".
- A3: no detectable association of HLA carriage/missingness with age, sex, depth, EQYV among negatives (0/60); batch unobservable.
- A4: bimodal TRBJ2-7 EQYV variant fraction compatible with a cis-acting germline allele, hard to explain as depth/QC artefact;
  heterozygote prediction failed and the rescuing usage model was post-hoc; HWE check low-powered and not expected in families;
  batch not excluded; female excess unexplained.
- H3 (D09): "Frozen test p=0.0216 (fragile) against an additive B0+HX logistic null, but dAUC_HX -0.022 (CI <0) fails the frozen
  support criteria -> frozen category 'detectable, negligible'; not evidence of HLA-independent sparse-motif burden. Post-hoc
  cross-fitted DV-1: HX -0.0006 (p=0.34). Marginal +0.0042 is weak, post-hoc, non-robust, plausibly HLA/depth-linked. Method
  sensitivity to genotype structure is weak -> 'not detectable at this sensitivity', not absence."
- H7 (D13): "No D09 motif individually distinguishable at FWER 0.05 (sensitivity ~|Z|>=4.9). The upper tail of T1D-enriched rare
  4-mers exceeds the permutation null under the frozen strata; part follows n_rows (depth/richness inseparable); a small residual
  excess remains with finer n_rows strata (post-hoc, nominal). No small super-carrier subset; no contamination or exact-public-
  sharing signature. HVVW: scan maximum, 25/298 vs 8/610 (8.4% vs 1.3%), FW p 0.36 (S-A), S-B and decile (0.083, post-hoc)
  values; selected on the same data (winner's curse); carriers show a descriptive, non-significant tendency to be DR3/DQ2-positive."
- H8 (D14): "Frozen category 'statistically detectable, negligible' (dAUC +0.0001, nominal p=0.039, CI includes 0); M3 never beats
  the no-k-mer baseline; the nominal p most plausibly reflects shrinkage/tuning behaviour, not HLA-restricted structure. Not
  evidence for H8. In a constructed strong genotype interaction (PC-B), detection ~95% at median dAUC 0.115, 60% at 0.027; sensitivity
  to weak/diffuse disease signals in the full fine-HLA design not directly established."
- H9 (D14): "The HLA class II association with TRB composition is largely shared between germline-usage (V/J/length) and central-
  composition representations; each adds a modest non-redundant increment (deep-central beyond germline summaries +0.018..+0.027;
  germline beyond deep-central +0.012..+0.045; CIs optimistic). An in-fold k-mer HLA-imprint score accounts for most of the marginal
  T1D 3-mer gain (share ~1.0, CI 0.78-1.26). Interpret as HLA-TRB association, not proven HLA-driven selection: ancestry and shared
  family germline remain alternatives."

## 5. Delegation and decision record (this run)
- DEC-10 (reconciliation + sequencing; protocol 5.1/6/8.1): Priority 1 = complete the missing reviews of D08, D09, D13, D14,
  because four executed analyses and one Coordinator override (DEC-06) remain unreviewed and the final report cannot rely on
  them otherwise. Two prior review attempts were lost (D12 turn limit; D15-D18 interruption). Mitigation: four FOCUSED
  reviewer delegations with explicit short file lists, dispatched as their OWN parallel batch (no long Statistics job in the
  same batch, so their reports return and are archived immediately). Cycle-4 Statistics (H10/H7b) dispatched AFTER the reviews,
  so any reviewer-required corrections can be folded into the same delegation (saves attempts; avoids building on an engine
  with an undetected error). Biology interpretation of cycles 3-4 after Statistics returns.
  Planned use this run: 4 reviews + 1 Statistics + 1 review + 1 Biology = 7 (-> 26/35), leaving 9 for corrections / cycle 5.

| ID | Role | Cycle | Objective / deliverable | Status |
|----|------|-------|-------------------------|--------|
| D20 | tcr-ma-reviewer | 3 | Focused review of D14 (H8 DEV-1 corrected kernel, null design, primary interpretation, posctrls; H9 anatomy + imprint-score leakage/claims) | DISPATCHED (attempt 20) |
| D21 | tcr-ma-reviewer | 3 | Focused review of D13 (maxT validity w/ discrete stats, exchangeability, coverage of D09 selection space, post-hoc labelling, verdicts i-iv, HVVW wording) | DISPATCHED (attempt 21) |
| D22 | tcr-ma-reviewer | 2 | Focused review of D09 (frozen H3 statistic bias claim, DEC-06 override legitimacy, DV-1 cross-fit validity, marginal claims) | DISPATCHED (attempt 22) |
| D23 | tcr-ma-reviewer | 2 | Focused review of D08 (shared engine d08_common.py incl. E1 fix, H6 design/primary, depth-matched singletons, A1-A4 claims) | DISPATCHED (attempt 23; remaining after batch: 12) |
| D20-D23 outcome | | | | ALL COMPLETED (~3-4 min each, 18-20 tool uses); archived verbatim results/coordination/D20..D23_reviewer_report_*.md. Cycles 2 and 3 now REVIEWED (revise: wording + 2 cheap checks; no redo). |

- DEC-11 (cycle-4 content after reviews; protocol 5.1). Options compared:
  (a) H7b HLA-linkage of the rare-4-mer upper-tail excess: UPGRADED in priority - D21 showed the tail excess is real under the
      frozen strata (not just noise), so it is the only residual T1D-associated motif-level signal; whether it survives HLA
      background is the decisive open T1D question at the motif level. Cheap (reuses D13 arrays). Post-hoc/exploratory label.
  (b) H10 V-gene-fixed central 3-mer HLA imprint: label-free mechanistic dissection of the robust positive finding (H9: imprint
      shared between germline usage and central composition). Moderate cost (raw pass). No adaptive real-label risk.
  (c) Reduced-alphabet 3-mers: linear functions of contiguous 3-mer counts -> spanned by the linear dense-3-mer kernel already
      tested; low gain. Gapped/positional/nonlinear 3-mers: same family, predictive refinement; low gain given four HLA-
      conditional nulls with characterised sensitivity. NOT selected.
  (d) Antigen-informed k-mer similarity (TCRMatch-style, offline Chronister 2021) to literature-specified islet-antigen CDR3b vs
      control-specificity CDR3b: genuinely distinct (specificity rather than composition), pre-specifiable (low multiplicity,
      no data-driven selection). Feasibility hinges on traceable reference sequences -> Biology to assess now (D26) for cycle 5.
  Decision: cycle 4 = D24 Statistics (review corrections M-a E18, M-b pboot calibration, missing-age check, optional D20
  shrinkage check + H7b) and D25 Statistics (H10), run in parallel (artifacts persist on disk; split limits loss on interruption).
  D26 Biology in parallel: interpretation of REVIEWED cycles 2-3 + HLA-CDR3 literature + feasibility/assessment of cycle-5 options
  incl. (d). Each Statistics arm writes a frozen plan (or addendum) before any new real-label computation.

| D24 | tcr-ma-statistics | 4 | Review corrections (E18 marginal singleton model; pboot calibration; missing ages; optional H8 shrinkage check) + H7b HLA-linkage of rare-4-mer tail excess; frozen plan first | DISPATCHED (attempt 24) |
| D25 | tcr-ma-statistics | 4 | H10: does HLA class II association with central 3-mers persist within fixed TRBV genes (label-free; negatives); frozen plan first | DISPATCHED (attempt 25) |
| D26 | tcr-ma-biology | 2-4 | Interpretation of reviewed cycles 2-3; HLA-TRB CDR3 literature (Europe PMC <=3 queries); feasibility of literature-specified islet-antigen CDR3b reference for a pre-specified cycle-5 test + other cycle-5 options | DISPATCHED (attempt 26; remaining after batch: 9) |

## 6. Open questions and next action
- Next: dispatch D20-D23 (reviews). Then decide cycle-4 content (H10/H7b re-assessed against alternatives) + corrections.
- Open: HLA decoding unverified; no family/batch IDs; templates semantics; ancestry confounding of HLA imprint untestable.

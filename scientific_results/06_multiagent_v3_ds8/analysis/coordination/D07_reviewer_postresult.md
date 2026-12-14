# D07 — tcr-ma-reviewer — post-result review of D05 (returned text; saved in substance by coordinator)

Cycle 1, session 2. Read-only reviewer; no computation reproduced.

## Recommendation
ACCEPT the WEAKENS verdict as correctly obtained; REVISE wording before adopting the cycle-1 conclusion. No blocking
error; no null-manufacturing bug found. All required corrections are post hoc from saved outputs (no re-run).

## Inspected
Protocol; D02 §1–6; D06; D05 report. Code in full: d02_core.py, d02_build_index.py, d03_common.py, d03_null.py, all d05_*.py.
Grep only: d02_profile_pass.py, d03_real.py. Outputs in full: check.json, s1_real.json, primary_summary.json. Partial:
real_extra.json (fold_info), real_metrics.json (M|0.001|oe), real_oof_scores_primary.tsv (24 rows), null_within.jsonl (b=3);
grep of d05_out for NaN/Infinity/n_pos.

## Verified
- d05 code differs from d03 only as claimed. d05_summarize: p=(1+#null≥obs)/(B+1); Holm reproduces 0.495/0.647; effect
  = obs − null mean; C2 p from permutation LRT; S3–S5 masks applied to nulls; literal decision evaluation OK.
- S1 label-free (seed SEED+55, metadata order, 934,179 rows); O/E ≡ raw ranks there (ncanon constant) — acceptable.
- Misalignment REFUTED (code: index and covariates both in metadata.csv order; data: within-cell vs unrestricted selection
  excess, α=1e-3 marginal AUC, D1 age ρ, D02 TCR-sharing pairs coincide with metadata HLA identity).
- No other null-manufacturing bug (keys, signs, test-index writes, covered==1 assertion, raw-score C1 also null).
- Integrity: 200/100/100 nulls, unique b, n_pos=298 in all 400; no NaN/Inf; fold balance 59–60 pos/~181.

## Issues
- MATERIAL-1 (confirmed): "α=1e-3 marginal AUC 0.60 vanishes under conditioning" overstated; cited C1-analog is Arm C.
  Relevant unreported readout: within-cell sAUC of M|0.001|oe = 0.525, 0.501, 0.570, 0.533, 0.539 (all ≥0.50); C2 score_M
  OR 1.10 p 0.42. Wording: "attenuated; residual not significant". Fix post hoc: perm p for M|0.001|oe sauc_all; within-null
  distribution of marginal M|0.001|oe AUC as covariate-linked reference; label post hoc/unadjusted.
- MATERIAL-2 (confirmed): power statement optimistic. Null q95 0.553, q975 0.570 → critical effects ≈0.05 (α .05),
  ≈0.068 (Holm .025); 0.06–0.07 ≈ 50% power; 80% needs ≈0.08–0.10 (shift model). Supportable: pipeline effect ≥0.06
  unlikely given 0.489 (one-sided ≈0.02); effects ≲0.04 not excluded.
- MATERIAL-3 (confirmed): verdict scope too broad ("marginally" true only at α=1e-4; at 1e-3 marginal AUC 0.575–0.602 above
  all unrestricted nulls). Narrow to exact TCRβ public-clonotype presence burden at this threshold beyond 108 coarse cells
  + C2 set.
- MATERIAL-4 (sensitivity limit): Arm C selects 43.9/fold vs 42.3 within-null — no excess conditional discovery; score_C
  rests on ~0–4 hits/repertoire. Within-null record b=3 marginal score_M AUC 0.504 at 1e-4 despite covariate-linked labels.
  Fix post hoc: summarise marginal AUC over all 200 within-null records (M keys, 1e-4 and 1e-3) = free quasi-positive control.
- MINOR m-1: S6 depth explanation → "depth (entangled with age)"; check vs within-null M|0.0001|raw AUC (0.547 in b=3).
  m-2: selection excess 90.6/fold over unrestricted, 70.1 (77%) reproduced within-cell — descriptive OK; dispersion in nsel.
  m-3: score_C H2 offset plausibly Jensen effect, winner's-curse attribution unverified.
  m-4: do not cite descriptive_perm_p for C4/M2 (true group × permuted labels); report null mean/SD only.
  m-5: no code hash for chunked null; S1 seeds chosen post-freeze but disclosed; BH includes unreachable low-incidence rows.

## D06 issues after negative result
Moot: I-1 (anti-conservative only), I-2, I-3, I-6 (primary p far from thresholds). Resolved: I-4, I-5 (S1 run), I-8 (except
code hash). Still relevant (biased toward null): I-7 — 77% of within-cell pairs are T1D–FDR (overmatching); T1D–CTRL low power.

## Supportable cycle-1 conclusion (reviewer wording, abbreviated)
Pre-specified, executed, reviewed. Held-out burden of exact public TCRβ junctions selected at α=1e-4 showed no detectable T1D
association conditional on age band × DR/DQ risk stratum × depth tertile (C1 0.489 vs null 0.502±0.035, Holm p 0.65; C2 OR
0.98, p 0.84; concordant S1, S3–S5). Pre-specified marginal readout also n.s. (0.524; Holm p 0.50). WEAKENS for this
representation/procedure only. Conditional effects ≳0.06 unlikely; smaller not excluded. Secondary unadjusted α=1e-3:
marginal 0.58–0.60 above all unrestricted nulls, attenuated and n.s. after adjustment (consistent with age/HLA/depth-linked
marginal associations). No clonotype passed FDR. Mostly FDR comparators. Does not exclude signal in other representations.

## Open questions
1. Pipeline sensitivity: within-null marginal AUC summary (free), then true positive control (HLA allele carriage).
2. Whether α=1e-4 permits any conditional discovery (Arm C excess ≈0); any threshold change must be newly pre-specified.
3. Comparator overmatching to FDR; low-power T1D–CTRL. 4. Similarity-aware representations untested.

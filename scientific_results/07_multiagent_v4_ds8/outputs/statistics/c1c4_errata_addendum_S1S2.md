# Addendum to c1c4_errata_D14_D16.md: D16 reporting checks S1 and S2

Statistics, delegation D20 (cumulative), V4 DS8 investigation 20261205T005502Z_ma_scientific_20929, continuation run
20261206T014503Z_ma_scientific_35916. Written 2026-12-06 (UTC, about 02:15Z).

- **What this is.** The content of section 4 of /workspace/results/statistics/c1c4_errata_D14_D16.md. That section
  says "Pending" and is not edited (inherited file). This addendum supersedes it, together with items C3-S1 and
  C3-S2 of that file's section 3.
- **Reporting only.** Neither check can change a frozen category. H1-C stays WEAKENED (frozen label "informative
  null"; weakly informative). CSAS.LNEKLFF stays an exploratory, non-FWER family.
- **Inputs.** /workspace/work/statistics/c3r_cache/ was read only; nothing was written there. c3r_screen.py and
  c3r_build.py were NOT re-run. The original TSVs were read only.
- **Scripts and outputs.** All exited normally ("DONE" as the last log line).

| Script (/workspace/work/statistics/) | Log | Output (/workspace/results/statistics/) |
|---|---|---|
| c1c4err2_s1.py | c1c4err2_s1.log | c1c4err2_s1.json |
| c1c4err2_s1b.py | c1c4err2_s1b.log | c1c4err2_s1b.json |
| c1c4err2_s2.py | c1c4err2_s2.log | c1c4err2_s2.json |
| c1c4err2_s2b.py | c1c4err2_s2b.log | c1c4err2_s2b.json |
| c1c4err2_s2c.py | c1c4err2_s2c.log | c1c4err2_s2c.json |

c1c4err2_npzinfo.py only listed array sizes.

## S1. Replicate-level shocks in the cycle-3 H1-C conditional (Bernoulli) null

### S1.1 Regeneration and verification (exact)
| Check | Result |
|---|---|
| Z rebuilt as c3r_screen.py:43-90 vs stored Z (c3r_screen_final.npz) | identical (array_equal); 34 column names identical |
| Null refit vs stored null_beta (c3r_screen_meta.json) | max abs diff 2.0e-13; converged |
| p_hat vs stored p_null | max abs diff 1.9e-14 |
| Y* regenerated as c3r_screen.py:153-154 (default_rng(SEED+3300).random((908, 500)) < p_hat) | 500 replicates; positives per replicate mean 297.9, SD 11.6 |
| Independent recomputation of the H1-C block over all 2,332,205 families (float32 as in the screen, 1 BLAS thread) vs stored acc_C_* | FAM_CONV: 500/501 count rows identical; one cell of one row differs by 1 (not the primary up-count cell). Loose-only: 501/501 identical. max/min within 2e-6 / 1.5e-5; sum z^2 rel. diff 1.6e-9; observed z_C vs stored max diff 1.3e-5 |

**Y\* regeneration is verified.** The recomputation pass took 74 s with peak RSS 661 MB. It also stored a quantity the
screen had not kept: the per-replicate mean of z over FAM_CONV.

### S1.2 Tabulation requested by D16
Shock summary: n05 = number of y\* = 1 draws among the 129 repertoires with p_hat < 0.05.
- Expected 2.71 per replicate; in the real labels it is 5.
- 36 repertoires have p_hat < 0.01: expected 0.19 draws, real 1.
- Across the 500 replicates n05 ranges 0-8: {0: 27, 1: 86, 2: 133, 3: 114, 4: 76, 5: 39, 6: 16, 7: 4, 8: 5}.

Stored H1-C up-count (t = 3.719, FAM_CONV; the frozen primary statistic) by n05:
| n05 | replicates | up-count mean (SD) | median | dn-count mean | mean z^2 | mean z |
|---|---|---|---|---|---|---|
| 0 | 27 | 225.7 (78.7) | 213 | 43.9 | 0.977 | +0.0015 |
| 1 | 86 | 255.8 (84.1) | 236 | 49.7 | 0.989 | -0.0007 |
| 2 | 133 | 261.9 (78.0) | 245 | 53.4 | 0.994 | -0.0007 |
| 3 | 114 | 281.4 (87.0) | 268 | 54.4 | 0.999 | +0.0003 |
| 4 | 76 | 300.2 (79.4) | 300 | 51.2 | 1.002 | +0.0002 |
| >= 5 | 64 | 341.5 (91.5) | 340 | 57.9 | 1.018 | +0.0005 |
- All replicates: mean 279.4, SD 88.0. H1-M permutation null: 328.5, SD 32.1.
- **Association.** Spearman(n05, up-count) = **+0.32 [+0.24, +0.41]** (p 1e-13). Slope about +19 up-families per
  additional low-p y\* = 1 draw. R^2 = 0.12.
  - Using p_hat < 0.01 instead: Spearman +0.11 [+0.02, +0.21].
  - FAM_CONV-burden-weighted projected residual: Spearman +0.11.
- After removing n05 (quadratic), the up-count SD is still 82.8, i.e. 2.58x the permutation SD.

### S1.3 Form of the shock (follow-up, descriptive; c1c4err2_s1b)
| Replicate summary used to explain the up-count | Variance explained | Residual SD (x permutation SD 32.1) |
|---|---|---|
| n05 (low-p y\*=1 draws; function of Y\* only) | 0.12 | 82.8 (x2.58) |
| Pearson residual norm sum (y\*-p)^2/w (function of Y\* only) | 0.44 | 66.1 (x2.06) |
| n05 + Pearson norm | 0.46 | 65.0 (x2.02) |
| Location: replicate mean z over FAM_CONV | 0.03 | 87.0 (x2.71) |
| Scale: replicate dispersion of z across FAM_CONV families (log var_z) | 0.77-0.79 | 40-42 (x1.26-1.31) |
| Scale + location | 0.80 | 39.7 (x1.23) |
- **Replicate mean z^2 varies far more under the bootstrap.**
  - Bootstrap: SD 0.044, central 95% 0.913-1.081.
  - Permutation: SD 0.0031, central 95% 0.995-1.007. This is a 14-fold ratio.
- **Up- and down-counts move together.**
  - Bootstrap: Spearman +0.58. Permutation: -0.42.
  - The common shock is a scale shock: it widens or narrows both tails at once. It is not an upward shift.
  - The mean z across families barely moves (SD 0.0055), and the observed mean z (+0.0045) lies within the
    replicates (108/500 replicates are >= it).
- **Caveat.** var_z is computed from the same z values as the up-count, so it identifies the *form* of the shock; it
  is not an independent cause. The causal inputs, which are functions of Y\* alone, explain 12% (n05) and 44% (the
  Pearson norm).

### S1.4 Reading (replaces the "Quantified in section 4" pointer in errata item C3-S1)
- D16's general mechanism is **confirmed**. The Bernoulli bootstrap does not fix the residual norm, and replicate-level
  shocks make the H1-C null about 2.75x wider than the permutation null.
- D16's specific pathway, y\* = 1 draws in repertoires with p_hat near 0, is **present but a minor part**.
  - It is clearly associated with the up-count: Spearman +0.32, and the mean rises from 226 to 342 across n05 0 to
    >= 5.
  - It explains about 12% of the replicate variance.
- The dominant form is a **replicate-wide dispersion (scale) shock**.
  - The spread of z across families varies by about +/-8% between replicates.
  - The tail counts at t = 3.719 are very sensitive to that spread.
  - It explains about 80% of the up-count variance. It is tied to the replicate's Pearson residual norm (44%), to
    which low-p draws contribute.
  - After removing it, the up-count SD is about 1.25x the permutation SD.
- **Validity.** Unchanged: if the y|Z model is adequate, the null has the correct unconditional size. Part of H1-C's
  insensitivity therefore comes from the null construction (the unconditioned scale), not from the conditional
  estimand.
- **Not done.** A scale-conditional H1-C comparison was not computed. A true signal would itself inflate the observed
  dispersion, so conditioning on dispersion is not a valid post hoc test. It would also be a new label test after
  seeing results.
- D16's suspicion that the one-step linearisation overstates residuals in the quasi-separated region remains
  unverified, because checking it requires per-replicate refits (errata section 3a item 4).
- **Frozen readout:** H1-C WEAKENED, unchanged. Suggested wording for c3_results.md:52-53 and :280-285, in addition to
  C3-S1: "The H1-C conditional null is wider than the permutation null mainly because replicate-level dispersion of
  the score varies (unfixed residual norm). Low-p y\* = 1 draws contribute modestly."

## S2. CSAS.LNEKLFF: V resolution and the putative batch flag (reporting; no re-test)

### S2.1 Reproduction
- Exact c3s_s4.py retrieval was used: motif CSAS[A-Z]LNEKLFF; rarefaction to T\* = 55,901 templates with
  default_rng([SEED+3100, i]).
- Result: 29 member rows in 28 carriers; V calls 16 "TCRBV20" (family-level) and 13 "TCRBV20-01". This is identical to
  c3_s4_families_EXPLORATORY.json.
- Batch flag: frac_nonproductive_like > 0.01, i.e. 128/908 = 14.1%.

### S2.2 Cross-tabulations (rarefied, i.e. the cycle-3 representation)
Member rows by V-resolution status and batch flag:
| | batch | non-batch | total |
|---|---|---|---|
| TCRBV20 (family-level) | 2 | 14 | 16 |
| TCRBV20-01 (gene-level) | 2 | 11 | 13 |

Carriers (28) by status, batch flag and label (label is display only):
| Status | batch T1D | batch NEG | non-batch T1D | non-batch NEG |
|---|---|---|---|---|
| family-level only | 1 | 1 | 7 | 6 |
| gene-level only | 1 | 1 | 10 | 1 |
- Carriers in batch: **4/28 (14.3%) vs 14.1% dataset-wide**. Fisher OR 1.02, p 1.0 (descriptive).
- Label display, already reported: CTRL 2/131, FDR 7/433, SDR 0/46, T1D 19/298.
  - By batch: batch T1D 2/43, NEG 2/85; non-batch T1D 17/255, NEG 7/525.
- Unrarefied (all rows): 65 member rows in 62 carriers (39 family-level, 25 gene-level, 1 TCRBV29-01). 9/62 carriers
  are in batch (14.5%), Fisher OR 1.04, p 0.85.
- **Label-free baseline.** Family-level "TCRBV20" is the usual call for TRBV20 rows in every repertoire.
  - Mean fraction 0.878 in batch vs 0.880 in non-batch; MWU p 0.004, a 0.2-percentage-point difference.
  - frac_v_family_only over all V is 0.156 in both groups.
  - So TRBV20 resolution is essentially not batch-dependent. Within this family the gene-level share is *higher*
    than the repertoire baseline: 16 family-level rows observed vs 25.5 expected from the carriers' own repertoire
    fractions. That is a junction-specific annotation pattern, not batch-related.

### S2.3 Reading (requested statement)
- **CSAS.LNEKLFF is not plausibly a batch marker.** Carriage is not concentrated in batch-flagged repertoires
  (4/28 vs 14.1%). Its V-resolution split is the same in batch and non-batch repertoires. The repertoire-level
  family-level TRBV20 resolution barely differs by batch flag.
- The batch flag is only a proxy, and the true processing batches are unknown. Batch confounding through an
  unmeasured factor cannot be excluded.
- It is **not an annotation (V-resolution) artefact of the batch type** either. Two descriptive observations remain.

### S2.4 Post hoc descriptive observations (not requested; label display; unadjusted; no test of record)
1. **V status x label among carriers.**
   - Rarefied: gene-level-only carriers T1D 11 vs NEG 2; family-level-only T1D 8 vs NEG 7 (Fisher OR 4.8, p 0.11).
   - Unrarefied: gene-level-only T1D 13/298 vs NEG 10/610; family-level-only T1D 10/298 vs NEG 27/610 (OR 3.5, p 0.03).
   - The T1D excess sits in rows annotated "TCRBV20-01".
   - Repertoire-level TRBV20 resolution does not differ by label (0.879 vs 0.880), and member-row template counts do
     not differ by V status (MWU p 0.76).
   - Possible readings, untested: chance (post hoc, small counts); or different nucleotide-level rearrangements or
     TRBV20-1 alleles behind the same amino-acid junction, which gene-level resolution may track.
2. **Dependence on the single rarefaction draw (material for interpretation; c1c4err2_s2c).**
   - 89% of member rows have templates = 1, so rarefied presence is close to a Bernoulli(p about 0.4) draw per row.
   - Template counts do not differ by label (T1D vs NEG rows, MWU p 0.55).
   - Retention in the realised draw: T1D 20 rows retained vs 12.9 expected; NEG 9 vs 16.2 expected.
   - Carriers:
     - Unrarefied: T1D 24/298 (8.1%) vs NEG 38/610 (6.2%).
     - Draw-averaged expected rarefied: T1D 12.5 (4.2%) vs NEG 16.2 (2.7%).
     - Realised rarefied draw: T1D 19 (6.4%) vs NEG 9 (1.5%).
   - **The family's top H1-C rank (z_C 5.76) and much of its apparent T1D enrichment reflect a favourable realisation
     of the rarefaction draw.** This is a selection (winner's curse) effect among about 1.7 M families. It does not
     bias the null, because rarefaction noise is independent of the label.
   - The draw-averaged contrast is still in the T1D direction but much weaker.
   - **Recommendation:** do not name CSAS.LNEKLFF as a T1D-associated candidate. If cited at all, cite it with this
     caveat. It was already non-FWER (H1-C maxT p 0.052) and exploratory.

## Status summary
| Check | Execution | Reading | Frozen readout changed |
|---|---|---|---|
| S1 | Completed; Y\* regeneration exactly verified | Mechanism confirmed. The low-p y\*=1 pathway is minor (12% of variance); the dominant shock is replicate-level dispersion (about 80%). | No (H1-C WEAKENED) |
| S2 | Completed; S4 retrieval reproduced exactly | Not a batch marker. Post hoc: the T1D excess is in TCRBV20-01-annotated rows, and the family's rank depends strongly on one rarefaction draw. | No (exploratory family) |

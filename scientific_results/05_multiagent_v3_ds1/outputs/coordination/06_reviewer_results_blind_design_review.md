# Delegation 6: Reviewer results-blind design/code review (saved verbatim by the coordinator)

Agent: tcr-ma-reviewer (read-only tools). Continuation of the interrupted parent Delegation 5.

Timing: completed BEFORE any real-label execution in this continuation run. No real-label artifacts existed when it was performed.

Verdict: **GO** (execute the frozen code unchanged). No amendment is required for the validity of the primary inference. A pre-observation addendum of interpretation rules and reporting fixes is recommended.

---

## 1. Files inspected (Reviewer's statement)
- protocol v3 (full)
- design_preregistration.md (lines 1-410)
- 01_h1_h3_pipeline.py (lines 1-1204, in five parts)
- feasibility_timing.json (full)
- power_simulation_random_labels.json (lines 1-70, 905-934, and a per-scenario power search)
- random_label_timing_run/results.json (random labels, B = 30)
- 01b_inspect_random_run.py
- Biology 01 report
- Data audit report
- continuation_provenance.json

The Reviewer also checked:
- Where `label_positive` is read: only in 00_data_audit.py (lines 104 and 270) and in load_labels_real (lines 204-211, called only at line 1191).
- That 02_cycle1_primary/ and checkpoint_real.npz are absent.

## 2. Confirmed errors (none affects the validity of the primary p-values)
- **C1: candidate backgrounds** (lines 969-970, 985)
  - bg_strong is the strong-pair density over ALL pairs (0.163), not an incidence-matched background. Holder pairs of a shared sequence should be enriched for strong pairs by construction, which biases the comparison toward apparent partner concentration.
  - Design §4 promises an incidence-matched background for length and the canonical flag. No code implements it.
  - Fix: a label-free, incidence-matched background, computed post-run and declared now.
- **C2: MC CI for two-sided P3** (lines 693-698, 887)
  - mc_ci assumes p = (c+1)/(B+1), but P3 is a doubled two-sided p.
  - Fix: Clopper-Pearson interval on the smaller-tail exceedance count, bounds doubled and capped at 1, computed from saved H3all. Reporting only.
- **C3: FDR mismatch** (lines 847, 976-977)
  - fdr_hat is not capped at 1.
  - Each candidate is given the set-level FDR of {p2 <= grid}, which is not the FDR of the selected list (selection freq >= 0.5). Under random labels, about 180 stable sequences are expected.
  - Fix: report mean(null stable total) / observed stable total from null_stab, capped at 1.
- **C4: hash seed** (lines 174-176)
  - The column order depends on PYTHONHASHSEED. The effect is about 1e-7 float32 rounding and the order of tied candidates; counts, rank AUCs and p-values are practically unaffected.
  - Fix: PYTHONHASHSEED=0, or document.
- **C5: checkpoint** (lines 793-795)
  - The checkpoint is not resumable because no loader exists. A re-run is deterministic (about 15 min).
  - Document this; do not call it a recoverable checkpoint.

## 3. Suspected issues and judgement calls
- **S1:** the partner-analysis random-removal control is not class-matched (lines 527-529). Under homophily, the partner-minus-random delta mixes class imbalance with partner dependence. A class-matched control (training labels only, leakage-free) is optional and would need a separately identified script.
- **S2:** a null publicness5 does not exclude a publicness explanation. P1 and P2 can respond to a dense publicness class difference, and the sentinel's sensitivity was never simulated.
- **S3:** P3 interpretation.
  - T is insensitive to additive class main effects but not to non-additive ones.
  - A positive T is also expected under a diffuse rare disease signal.
  - Read the PP/NN/PN decomposition before applying any label.
  - "T < 0 = likely artefact" presumes too much; reword as "unexpected; possible construction/pairing effect".
- **S4:** gaps in the interpretation rules. There are no rules for:
  - a raw p <= 0.05 that fails Holm;
  - H1 support together with significant P3;
  - operationalising "not confined to 41-80" and "small partner-minus-random difference";
  - a significant lower tail of P1;
  - a Holm decision inside the MC interval.
  There is also no ban on increasing B after results are seen.
- **S5:** LOO_partner_label_auc_primary is transductive. It is valid as a permutation-tested association statistic but is NOT predictive accuracy.
- **S6:** not yet exercised at full scale.
  - Full B = 1999 has not been run (only B = 30).
  - The partner-shortcut worst case (kmin = 3) is untested numerically; it rests on an analytical argument, which the Reviewer checked.
  - fit_quasi_independence has no convergence warning (label-free and fixed, so validity is unaffected).
- **S7:** what the parent D4 did is unverifiable. Reassuring points: the frozen script prints only timings before completion (statistics appear only at line 1198), and no real-label output exists.

## 4. Validity and leakage (Reviewer's findings)
- **No label use outside training folds.**
  - h1_full zeroes test labels via yf*trm.
  - H4 is fitted on F[tr] and y[tr].
  - The partner analysis is fitted on training minus partners.
- **Whole-pipeline permutation is correctly implemented**, with folds re-stratified per permutation (lines 787, 367-369, 802, 940).
- **What is tested:** all of P1, P2, P3 and H4 test the global null of label exchangeability. Attribution is interpretive. Exchangeability also presumes no label-linked donor or batch non-independence.
- **Sidedness:** P1 upper-tail is swap-invariant; H4 is swap-invariant; TPM is symmetric; P3 is two-sided. All appropriate.
- **Formulas and code checked correct:**
  - p_upper/p_lower, _col_p, minP (per-hypothesis and joint) and Holm.
  - Hypergeometric tables (scipy arguments correct), two-sided p, TPM and FDR counts.
  - The H3 _T algebra; the pooled OOF AUC formula.
- **Universe pre-filter and per-fold shortcut are exact.** The asserted conditions are sufficient: monotonic minimum-p, only selected features enter, removal can only lower incidence, and the assertion covers n1, n0 in [19, 40].
- **Transductive label-free steps** (universe, H3 O/E, partner graph, publicness5, canonical flags) are fixed across permutations, so exchangeability is preserved.
- **Prior label exposure:** the audit compared nuisance covariates with labels. This touches only H4's length and non-canonical features, which are secondary.
- **Feasibility:** about 12-14 min (worst case about 17 min) against a 40-min timeout. B = 1999 gives MC SE of about 0.0029 at p = 0.0167. B = 99 for the partner null is adequate for a descriptive analysis.

## 5. Pre-freeze changes
They do not compromise the preregistration:
- The statistic was chosen from data and implants with random labels only, so the permutation remains exact. The Reviewer confirmed that simulate() and timing use random labels only.
- The scenarios are researcher-chosen and the implants independent, and the weighting gain is modest and scenario-dependent. The unweighted variant stays in the minP family.
- The simulation values spot-checked by the Reviewer match the design table.

## 6. Claims supported / not supported
**Can support, if significant:**
- Exploratory within-partition rejection of label exchangeability.
- Within-partition OOF discrimination (null-centred AUC).
- An aggregate excess of skewed exact sequences.
- Label alignment of rare sharing, with sign and decomposition.
- Descriptive stratum/direction localisation with minP.
- Candidates as hypotheses, with a set-level FDR (after C3).

**Cannot support:**
- Independent validation or generalisation.
- Specificity, mechanism or disease specificity versus HLA, ancestry, batch or construction.
- Per-sequence significance.
- Attribution of P1/P2 to sparse signal versus a dense publicness shift (S2).
- "Absence of signal".
- Anything about abundance.
- Distinguishing biological from confounded sharing via the partner analysis.

## 7. Verdict
**GO.** No amendment is required for validity.

Recommended pre-observation addendum:
1. Interpretation rules (S4).
2. Reporting fixes computable post hoc from saved outputs or label-free data: C1, C3, C2, the S2 diagnostics, and the S3 rewording.

Optional:
- PYTHONHASHSEED=0 (C4).
- A class-matched random-removal control (S1).
- Documenting the deterministic re-run (C5).

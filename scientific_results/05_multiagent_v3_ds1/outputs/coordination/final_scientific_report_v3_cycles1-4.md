# V3 final scientific report, Cycles 1-4

**Author:** tcr-ma-coordinator, V3 Scientific Continuation 6.

**Investigation:**
- original run 20261127T152217Z_ma_scientific_4509;
- continued across several researcher-authorised continuations;
- this session's source run is 20261129T133609Z_ma_scientific_2446.

This report supersedes the INTERIM `results/coordination/final_scientific_report.md`. That file is preserved unchanged.

**Status.**
- Four investigation cycles were completed on the fixed Benchmark-100 discovery partition.
- The researcher authorised a hard stop after Cycle 4. No Cycle 5 was started.
- All results are **exploratory**: the 100 repertoires had been explored before this investigation, and every hypothesis after Cycle 1 was chosen adaptively.
- **No independent validation was performed.** The reserved holdout and other historical runs were never accessed.

---

## 0. Bottom line
- **Six pre-declared primary permutation tests** (P1-P6) were run over four cycles on the same 100 balanced repertoires, using junction_aa only.
- **None survives cumulative Holm correction (m = 6).** The smallest adjusted p is 0.27 (P3).
- **No disease-associated TCR signature, sequence, family or motif has been confirmed.**
- **Each null is specific to its statistic and its simulated scope.** None shows that disease-associated structure is absent.
- **Cycle 4 (H7)** tested cross-repertoire near-identity family occupancy:
  - a pre-declared, label-free gate passed;
  - a results-blind review approved the frozen design;
  - one frozen real-label run gave **P6 = 0.1474** (MC 95% CI 0.1425-0.1523): **no H7 association detected**;
  - a post-results review accepted the result, with wording corrections that are applied here.

---

## 1. Data contract (verified at the D1 audit; unchanged)
**Available:**
- 100 repertoires, labelled `label_positive` at the repertoire level (50/50).
- gzip `.tsv.gz` files with a single column, `junction_aa`.
- Exactly 25,000 rows per repertoire, of which 24,977-24,994 are unique.
- 2,116,819 unique strings overall; 92.95% are private (incidence 1).
- Rare sharing is strongly overdispersed: degree-corrected dispersion 29.3, with 38 residual eigenvalues above the null.
- Nuisance covariates show no label difference (Holm p ≥ 0.886).

**Unavailable:**
- abundance (duplication is negligible);
- V/D/J calls, HLA, alpha chain, nucleotide sequences or UMIs;
- age, sex, clinical data, batch or run, donor or timepoint identity;
- the meaning of the label and the origin of the data.

**Statistical unit:** the repertoire. No junction is a labelled observation.

---

## 2. Hypotheses investigated and analyses actually executed

| Cycle | Hypothesis (Biology) | Primary test (Statistics) | Executed on real labels | Raw p | Cumulative Holm (m = 6) |
|---|---|---|---|---|---|
| 1 | H1: exact-sequence differential incidence | P1: out-of-fold burden AUC (0.522) | Yes, once (frozen, B = 1999) | 0.333 | 0.6875 |
| 1 | H1 (aggregate) | P2: truncated product of Fisher p | Yes (same run) | 0.1375 | 0.6875 |
| 1 | H3: rare-sharing (incidence 2-5) label homophily | P3: T(2-5) = 0.034; MC CI [0.032, 0.059] | Yes (same run) | 0.045 | 0.27 |
| 2 | H2′: class-wide central 3-5-mers in private junctions | P4: max/top-25 k-mer statistic | Yes, once (frozen, B = 9999) | 0.2207 | 0.6875 |
| 3 | H6: within-repertoire convergence | P5: minP over g_ind1, g_tail, l5_tail; MC CI [0.143, 0.157] | Yes, once (frozen) | 0.1499 | 0.6875 |
| 4 | H7: cross-repertoire near-identity family occupancy | P6: minP over ball1 and red8 family occupancy ("odd" tail asymmetry, two-sided); MC CI [0.1425, 0.1523] | Yes, once (frozen, B = 19,999) | 0.1474 | 0.6875 |

- **Holm arithmetic,** checked by the coordinator and the D31 Reviewer: 6 × 0.045 = 0.27, then 5 × 0.1375 = 0.6875. The running maximum carries 0.6875 to P6, P5, P4 and P1.
- **Within-cycle decisions:**
  - P3 was nominally ≤ 0.05 within Cycle 1. That is not a finding after multiplicity.
  - Every other test was > 0.05.
- **Cycle 1 sentinel H4** (dense composition): null.

---

## 3. Cycle 4 in detail (this session's work)

### 3.1 Hypothesis and motivation (Biology D25; completed in Continuation 5)
**H7:** aggregated over label-free families of near-identical junction_aa strings, family occupancy differs between positive and negative repertoires beyond exchangeable labels.
- Families may include private, rare and public members.
- The test aggregates over families that are each present in only part of a class.

**Motivation:**
- **The Cycle 3 blind spot.** D23 F5 found that P5's leave-one-out centring absorbs clusters that have cross-repertoire neighbours. The researcher's external F9 decomposition located that blind spot (descriptive only).
- **Literature, retrieved through Europe PMC in D25** and read at abstract level:
  - M1, Mayer-Blackwell 2021, PMID 34845983: meta-clonotypes were detected more often than exact matches, and were HLA-enriched.
  - M2, Zhang 2021, PMID 34349111: cluster-level classification.
  - M3, Johnson 2021, PMID 34460826: HLA, age and CMV effects on TCRβ sharing; shared CMV exposure was associated with *fewer* shared clones.
  - M4, Ishigaki 2022, PMID 35332318: HLA restricts CDR3 composition.
  - M5, Kayser 1996, PMID 8640870: HLA and germline determinants of CDR3 length.
- These are precedents, not evidence about this dataset. M1 and M2 used V-gene context and external references, which are unavailable here.
- **Correction recorded by Biology:** its earlier (D19) claim that reading the label as CMV status "predicts the opposite direction" was withdrawn in the light of M3.

### 3.2 Design, simulation and gate (Statistics D26 → D27)
**D26 was interrupted** (HTTP 429) and left no report. Its immutable outputs were inspected and reused, not rerun:
- the design code `h7_core.py`;
- `sim_partA.json`: N0 = 2000 random label vectors; CC-POP at ×1 and ×2, 200 vectors each;
- `sim_partB.json`: 14 implant scenarios × 60 replicates, B = 499;
- `a1_results.json`: frozen P5 on the same implants, 8 scenarios × 40 replicates, B = 999.

**Design:**
- Two label-free, transductive family geometries:
  - **ball1:** the Hamming-1 ball around every string with incidence ≥ 2;
  - **red8:** identity in an 8-letter reduced alphabet.
- Occupancy universe: n_f in [5, 95], giving F = 69,188 (ball1) and 54,870 (red8).
- Sharedness normalisation uses an independence expectation from per-repertoire occupied-family totals.
- Per-family exact-permutation z.
- Primary aggregation, declared in the code before the simulations: T = Σ sign(z)·max(|z| − 2, 0)², two-sided via |T|.
- P6 = single-step minP over the two geometries.

**D27 stopped at its turn limit without a hand-back.** It nevertheless produced, and the coordinator verified the existence and content of:
- an audit of the D26 outputs (bit-for-bit spot recomputations);
- the mechanical gate (`gate_cycle4_d27.json`);
- the preregistration (`design_preregistration_cycle4.md`);
- the frozen label-free structure (`label_free_structure_cycle4.npz` plus sidecar);
- the runner `h7_run.py`, whose hash gate runs before any label read;
- the freeze manifest (27 SHA-256 entries);
- a random-label rehearsal (191 s);
- six hash-gate tamper tests, all of which aborted as expected;
- a post-freeze verification (0 mismatches).

Its planned `cycle4_gate_report.md` was **never written**. The gate evidence is in `gate_cycle4_d27.json`, `power_simulation_cycle4_d27.json`, `d27_postfreeze_record.json` and `d27_hashgate_test.json`.

**Gate:** the binding Biology 05 §4.6 conditions, applied as written. Verdict: **GO**.

| Gate condition | Result |
|---|---|
| G0 (budget allows the run and a post-results review) | Holds (re-confirmed after D28 failed: run D30, review D31, reserve D32) |
| G1 (N0 calibration) | 101/2000 = 0.0505, CP95 [0.041, 0.061]; KS p 0.233 |
| G2 (H7 ≥ 0.8; not class-wide; witness ≤ 0.4%; frozen P5 ≤ 0.5) | Holds. Qualifying: SM-F1 π = 0.5 at 0.04/0.1/0.4% (H7 0.95/1.0/1.0; P5 0.05/0.10/0.40) and SM-F4 π = 0.5 at 0.1/0.4% (H7 0.93/1.0; P5 0.025/0.10). SMF1 at 0.04% and 0.1% qualify even on CP bounds |
| G2: redundant | SM-F2 5×10 at 0.4% (H7 1.0, but P5 also 1.0) |
| G3 (specificity < 0.5; 0.2-0.5 needs a qualifier) | Holds, no qualifier. CC-POP ×1 0.040; CC1(a) m160 0.033; CC1(b) m160 0.033; CC3 (m = 288) 0.017 |
| G4 (reported without a threshold) | SM-F3 0.42 at 0.05 and 0.18 at 0.0083. The "at most nominal" statement was not triggered |

**H7 power profile** (primary odd aggregation, α = 0.05; 60 replicates; B = 499):

| Scenario | Power |
|---|---|
| SM-F1 π = 0.5 | 0.95-1.0 |
| SM-F4 π = 0.5 | 0.93-1.0 |
| SM-F2 5×10 at 0.4% | 1.0 |
| SM-F1 π = 0.2 at 0.4% | 0.28 |
| SM-F2 10×5 at 0.4% | 0.12 |
| SM-F2 5×10 at 0.1% | 0.33 |
| SM-F3 (hub prevalence shift) | 0.42 |
| Ref SM1 (novel private clusters; P5's domain) | 0.05 |

The non-primary, logged and non-selectable "even" variant was not used on real labels.

### 3.3 Results-blind review
- **D28 failed:** it stopped at its turn limit with no output. A coordinator prompt error contributed: the prompt asked the read-only Reviewer to write a file.
- **D29 (retry): GO WITH NON-BLOCKING CORRECTIONS.** There were no blocking findings. Its key points:
  - F3: the pre-declaration of odd is suspected but not blocking, since unlogged D26 iterations cannot be excluded.
  - F4: odd cancels symmetric two-class enrichment, so CC-POP specificity holds largely by construction.
  - F5: the G2 implant shape is favourable.
  - F6: CC3 inserts into private junctions only, and its magnitude has no rationale.
  - F7: the runner is correct; if an exception occurred after the label read, P6 would have been lost.
- The before-execution corrections were implemented in `cycle4_preexecution_record_and_contingency.md`, before any label read:
  - an updated G0;
  - a manifest-hash pre-check;
  - a deterministic failure contingency;
  - pre-declared reporting additions.

### 3.4 Execution (Statistics D30)
- A thin wrapper verified the manifest SHA-256 (b9dbba15…) and that the output directory was absent.
- It then launched the frozen command **once**: `h7_run.py --labels real`. Exit status 0, 208 s.
- The runner's hash gate passed.
- The output directory holds only `cycle4_results.json` and `label_vector.json`. No candidates file was written, which is correct because P6 > 0.05. The contingency was not used.
- The coordinator checked the numbers below against the JSON and the console log.

| Quantity | Value |
|---|---|
| **P6** | **0.1474**, MC 95% CI [0.1425, 0.1523]. Not borderline at 0.05 or at 0.0083 |
| ball1 | T = +12.49 (z of T +0.48), raw two-sided p 0.620 |
| red8 | T = −29.88 (z of T −1.73), raw two-sided p 0.082. Not a finding: no secondary p is a finding |
| Within cycle (α = 0.05) | Not significant |
| Cumulative Holm (m = 6) | Adjusted P6 = 0.6875. Does not survive. No test survives |
| Reading category | "No H7 association was detected" |
| Diagnostics | Computed but **not interpreted**, as pre-declared for P6 > 0.05 |

### 3.5 Post-results review (D31): ACCEPTED WITH WORDING CORRECTIONS
- Execution followed the freeze and the contingency. The reported numbers match the artifacts, and Holm was recomputed.
- **Corrections applied here.** These are coordinator wording; the D30 report is preserved as the original record.
  - **Original wording** (D30 report §4 and §7.3, adopted from D29): "less likely" applies to "about 25 carriers per family"; the null does not exclude "families carried by about 10 or fewer repertoires".
  - **Corrected (W1-W3):** see the reading in §3.6.
  - **W4 (optional; applied):** the component direction phrases are not reported as results.

### 3.6 Cycle 4 reading (preregistration §6, with the D31-corrected qualifiers)
**"No H7 association was detected."**
- The following scenarios are **"less likely at the simulated parameters"** (never "excluded"):
  - SM-F1 at π = 0.5 at 0.04%, 0.1% and 0.4%;
  - SM-F4 at π = 0.5 at 0.1% and 0.4%;
  - SM-F2 5×10 at 0.4%.
- **W1:** this applies only to the simulated shapes:
  - about 25 carriers per family in one class (SM-F1/SM-F4, π = 0.5), or 5 disjoint groups of 10 carriers at 0.4% (SM-F2);
  - every carrier in a group carries all of that group's seed families (seed incidence 3-15);
  - implants replace random rows; 60 replicates; B = 499.

**The null does NOT exclude:**
- scenarios with power < 0.8. **W2:** these include label-associated families carried by about 5 repertoires each, by about 10 at ≤ 0.1% witness, or by about 10 repertoires in total (powers 0.12-0.33). They also include SM-F3 (0.42) and depletion (SM-F5), which was not simulated;
- symmetric two-class family enrichment, which the odd aggregation cancels;
- exact public signals (P1's domain);
- novel private within-repertoire clusters (P5's domain);
- families definable only with V/J, CDR1/2 or alpha context;
- HLA-restricted families carried by fewer repertoires than simulated;
- abundance-defined responses;
- largely private responses;
- single or dissimilar clonotypes;
- "no disease-associated structure".

### 3.7 A1: post hoc scope calibration of the frozen P5 (label-free; random labels only)
- **Method:** the unchanged Cycle 3 P5 pipeline was applied to the same implant replicates as H7 (40 replicates, B = 999).
- **P5 power at α = 0.05:**

  | Scenario | Frozen P5 power |
  |---|---|
  | SM-F1 π = 0.5 at 0.04% | 0.05 |
  | SM-F1 π = 0.5 at 0.1% | 0.10 |
  | SM-F1 π = 0.5 at 0.4% | 0.40 [0.25, 0.57] |
  | SM-F4 at 0.1% | 0.025 |
  | SM-F4 at 0.4% | 0.10 |
  | SM-F3 | 0.05 |
  | SM-F2 5×10 at 0.4% | 1.0 |
  | CC3 (descriptive confounder response) | 0.10 |

- **What it shows:** the Cycle 3 null was largely uninformative about cross-repertoire and degenerate family shapes. This measures what D23 F5 suspected.
- **Limits:**
  - It does not alter P5, its p value or the R3-3 reading.
  - D23 F5 and F6 remain binding.
  - SM-F4 mixes F5 (cross-repertoire members) with F6 (degeneracy), so it does not isolate degeneracy.
  - 40 replicates give wide intervals.

---

## 4. Cycles 1-3 summary (from the reviewed reports; not re-analysed here)

### Cycle 1 (H1, H3; review D8: ACCEPTED WITH CORRECTIONS)
- **Results:** P1 AUC 0.522 (null 0.497 ± 0.059); P2 0.1375; P3 0.045 (nominal only).
- **Sensitivity:** exact sequences only. The H1 universe covers about 12% of each repertoire's unique sequences. Power was 0.60 for 30 class-exclusive witnesses at 16% prevalence.
- **Candidates:** 206 "stable" sequences, with set-level FDR about 0.89. They are consistent with an entirely null list and are not interpreted.
- **D8 corrections:**
  - the partner-removal contrast is confounded by class composition;
  - the publicness diagnostics are non-significant and compositional.

### Cycle 2 (H2′; review D17 plus erratum)
- **Result:** P4 = 0.2207 (MC CI 0.2125-0.2289). No H2′ association was detected.
- **Power:** 0.80-1.00 for homogeneous whole-class motifs at 0.02-0.05% witness (30 replicates; optimistic).
- **Nominal, unadjusted, mutually dependent secondaries and sentinels:** C2 flank/length 0.0152; B0 private fraction 0.029; ρ_Z lower tail 0.0173 (Cycle 2 report line 10).

### Cycle 3 (H6; review D23)
**R3-3, verbatim from design_preregistration_cycle3.md §9 as quoted in the Cycle 3 report §5.3:**
> **R3-3 Null.** If P5 > 0.05: "No H6 association was detected." The assumptions behind the following figures are:
>   - members novel and private, replacing random rows;
>   - 60 replicates;
>   - B = 999 per replicate.
>
>   Under those assumptions, estimated P5 power was 1.00 (60/60; lower 95% bound 0.94) for:
>   - one private cluster per carrier in all 50 members of one class at ≥ 0.04% witness;
>   - the same in 25 members at ≥ 0.1%;
>   - the same in 10 members at ≥ 0.4%;
>   - many small (2-5 member) clusters in ≥ 25 members at ≥ 0.1%;
>   - a per-carrier local 5-mer in all 50 members at ≥ 0.1%.
>
>   It was also 0.95 (57/60; lower bound 0.86) for 10 HLA-like groups of 5 carriers at 0.1%, and 0.83 (50/60; lower bound 0.72) for 5 groups of 10 at 0.1%.
>   - These shapes are "less likely at the simulated parameters", not excluded.
>   - The null is uninformative about:
>     - signals at 0.02% witness (power 0.02-0.52);
>     - 10-carrier subsets below 0.4%;
>     - homogeneous class-wide motifs below 1% (P4's domain);
>     - single or mutually dissimilar clonotypes;
>     - V/J-, abundance-, alpha- or HLA-dependent signals.
>   - It is not evidence of "no disease-associated structure". The words "bounds" and "power ≥ 0.8" are not used.

**D23 F5 (required wording), as stated in the researcher's closure note:**
> These powers assume novel, private implants, i.e. the regime in which the leave-one-out expectation is zero and the score is most sensitive. Clusters involving sequences with neighbours in other repertoires (e.g. around shared or generation-favoured junctions) were not simulated; power for them is expected to be lower (SM3 already showed reduced power), so the null is uninformative about them.

- **Cycle 4 A1 (§3.7) now quantifies F5:** frozen P5 power is 0.05-0.40 for SM-F1-type cross-repertoire families.

**D23 F6 (required wording):**
- The SM2 simulation used **exact per-carrier 5-mers**. Degenerate (e.g. BLOSUM) motifs were not simulated in Cycle 3.
- Cycle 4 A1 for SM-F4 (P5 power 0.025-0.10) is confounded with F5 (shared seeds), so it does not isolate degeneracy.

**D23 F9 and Cycle 3 closure:**
- The numerical reproducibility gap was closed **externally by the researcher** (an offline recomputation gave EXACTLY_EQUAL), not by an agent.
- The coordinator did not inspect the evidence file, which lies outside /workspace.

---

## 5. Cumulative evidence assessment (incorporating D23 §5 and D31 §5)
- **What can be claimed:**
  - Across six pre-declared primary tests, no label association was detected that survives correction over the declared primary family (minimum Holm-adjusted p 0.27).
  - Execution discipline was strong throughout: preregistration, label-free construction, hash gates, single frozen runs and MC intervals.
- **P3 (0.045)** is nominal only. It shaped later designs, including the Cycle 4 CC-POP sizing.
- **Nominal secondaries and sentinels are not findings:**
  - Cycle 2: C2 0.0152, B0 0.029, ρ_Z 0.0173;
  - Cycle 3: private_frac 0.0278 and c2_pc3 0.0058, which are the same quantities on the same data, not replication;
  - Cycle 4: red8 raw 0.082.
  - At most, these hint at a label-aligned composition or privateness difference of unknown origin: population/HLA, age, batch or processing, construction, or chance. M3-M5 show that HLA, age and exposure all act on sharing, composition and length. The same data cannot confirm them.
- **Adaptive multiplicity:**
  - Hypotheses, statistics, control magnitudes and gates were chosen after earlier cycles had been seen on the same data.
  - Blinding was procedural, not informational: earlier label vectors exist on disk.
  - Implicit selections (Biology's option set, the odd/even choice, possible unlogged D26 iterations) are not counted in m = 6, so even the Holm values are optimistic.
  - Because nothing survives, the conclusion is unchanged.
- **Blind spots that remain after Cycles 1-4:**
  - signals at ≤ 0.02% witness;
  - families carried by about 5-10 repertoires at low witness;
  - symmetric two-class family structure;
  - depletion (not simulated);
  - asymmetric population structure;
  - degenerate motifs in isolation;
  - single or dissimilar clonotypes;
  - V/J-, CDR1/2-, alpha-, HLA- or abundance-dependent signals;
  - largely private responses outside the simulated cluster shapes.
- **Not claimed:**
  - any disease association, antigen specificity, HLA restriction, mechanism or disease-specific receptor;
  - any candidate sequence or family; none was produced in Cycle 4, and the Cycle 1-3 candidates are uninterpreted hypotheses;
  - any predictive claim;
  - independent validation;
  - "bounds" or "power ≥ 0.8" phrasing for nulls.

---

## 6. Reviewer coverage and corrections (all cycles)

| Cycle | Reviews | Outcome |
|---|---|---|
| 1 | D6 results-blind design review; D8 results review | GO; ACCEPTED WITH CORRECTIONS (erratum D8 applied) |
| 2 | D14 preregistration review; D17 results review | Corrections (amendment C2-A); erratum D17 applied |
| 3 | D23 review | F5/F6 required wording (applied in §4); F9 closed externally by the researcher |
| 4 | D28 (failed, no output); D29 results-blind review; D31 post-results review | GO WITH NON-BLOCKING CORRECTIONS (implemented before execution); ACCEPTED WITH WORDING CORRECTIONS (W1-W4 applied in §3.5-3.6) |

**Corrected versus original in Cycle 4:**
- The D30 report retains the original shape-qualifier wording.
- §3.6 of this report gives the D31-corrected wording.
- The test, its numbers and its decision did not change.

---

## 7. Incomplete, failed or unverified items (honest record)
- **D26 (Statistics):** interrupted by HTTP 429. It left outputs but no report. Unlogged design iterations before the final `h7_core.py` cannot be excluded.
- **D27 (Statistics):** partial; it stopped at its turn limit with no hand-back.
  - `cycle4_gate_report.md` does not exist, although the frozen preregistration cites it. The preregistration was deliberately not edited, because that would have tripped the hash gate.
- **D28 (Reviewer):** failed; turn limit, no output. A coordinator prompt error contributed.
- **CC3:** magnitude m = 288 has no recorded rationale, and it probes length shifts only in private junctions.
- **Not simulated:** SM-F5 (depletion), CC4 (contamination), CC1 at m = 320, asymmetric population structure.
- **G2(ii) detail:** SMF4_p50_w100 had a realised witness of 0.4006% against the nominal 0.4%. G2 holds through other scenarios regardless.
- **Hashes:** no hash was recomputed by the coordinator or the Reviewer, neither of whom has a shell. Hash integrity rests on the Statistics scripts (D27 post-freeze, the D30 wrapper and the runner gate) and on the launcher's checkpoint verification.
- **Unpersisted checks:** the output of `d30_verify_outputs.py` was not saved, and the claim of "no permission denials" cannot be checked from the artifacts.
- **Wall clock:** the coordinator could only estimate it (about 60-70 min used before D30, of the 180-min limit).
- **External actions** (not agent work):
  - the researcher's Cycle 3 closure note and F9 verification;
  - the extension of the delegation ceiling from 25 to 32;
  - checkpoint restoration and hash verification by the launcher.

---

## 8. Delegation accounting
- **Ceiling:** 32 cumulative specialist attempts, as authorised by the researcher. **Used: 31 (D1-D31). D32 was not used**, because there was no material error and no scientifically necessary correction remained.
- **This session (D27-D31):**

  | Delegation | Status |
  |---|---|
  | D27 Statistics | Partial |
  | D28 Reviewer | Failed |
  | D29 Reviewer | Completed |
  | D30 Statistics | Completed |
  | D31 Reviewer | Completed |

- **Earlier Cycle 4 delegations:** D25 Biology, completed; D26 Statistics, interrupted.
- **Session log:** `work/coordination/continuation6_log.md`.

---

## 9. Scientifically motivated next steps (not performed; the investigation stops here)
1. **Independent cohort with untouched labels.** Preregister single-run tests of:
   - the composition and privateness pattern (directional B0, a column-restricted C2, P3 replication);
   - a family-occupancy test that is sensitive to symmetric structure (e.g. the "even" aggregation), declared in advance.
2. **Metadata.** Batch or run, sequencing depth, age, HLA, CMV status, V/J and abundance, plus nucleotide/UMI data. These would separate technical, population and biological explanations, and HLA-stratified family tests could address restricted, subset-prevalent responses (M1, M3).
3. **Generation-probability-aware convergence** (ALICE/TCRNET-type) on nucleotide data, to tell selection apart from recombination bias.
4. **Simulation extensions**, which are label-free and could be run on any cohort:
   - depletion (SM-F5);
   - small-family subset shapes (about 5 carriers);
   - asymmetric population structure;
   - contamination (CC4);
   - degenerate motifs with private seeds, to isolate F6.

---

## 10. Artifact index (this session, all new files)
- **Coordination:**
  - `work/coordination/continuation6_log.md`
  - `results/coordination/29_reviewer_cycle4_preexecution_review.md`
  - `results/coordination/cycle4_preexecution_record_and_contingency.md`
  - `results/coordination/31_reviewer_cycle4_postresults_review.md`
  - this report
- **Statistics (D27):**
  - `results/statistics/08_cycle4_design/{power_simulation_cycle4_d27.json, gate_cycle4_d27.json, design_preregistration_cycle4.md, freeze_manifest_cycle4.json, label_free_structure_cycle4.npz(+.sha256, _info.json)}`
  - `work/statistics/08_cycle4_d27/` (audit, reproduction checks, `h7_run.py`, rehearsal, hash-gate tests, post-freeze record)
- **Statistics (D30):**
  - `results/statistics/09_cycle4_primary/{cycle4_results.json, label_vector.json}`
  - `work/statistics/09_cycle4_exec/` (wrapper, pre-run provenance, post-run record, console log, output hashes, verification script)
  - `results/statistics/09b_cycle4_report/cycle4_results_report.md`
- **Inherited:** all 146 checkpoint files were used read-only, including the D25 Biology report and the D26 code and simulation outputs.
  - The coordinator wrote only new files.
  - D27's post-freeze check found the 9 inherited Cycle 4 files unchanged, and D30 found the gated files matching the manifest.
  - Full verification of all 146 hashes rests with the launcher.

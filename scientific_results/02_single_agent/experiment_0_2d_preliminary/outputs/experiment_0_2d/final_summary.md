# Experiment 0.2D — Final Summary

Run date: 2026-11-09. Seed 42. Four substantive scientific cycles were
completed (of a maximum of five); the investigation was then stopped for
scientific/budget reasons, not because a positive result was required.

This summary synthesises the chronological `experiment_log.md`; it does not
replace it.

---

## 1. Data verified and what was learned about it

The authorized input satisfied the stated contract exactly:

- 100 repertoires, 50 `label_positive=True` and 50 `False`;
  `metadata.csv.gz` has `repertoire_id`, `filename`, `label_positive`;
  all referenced files exist.
- Every repertoire file has 25,000 rows and one column, `junction_aa`, with no
  missing values and only the 20 standard amino acids.
- Strings within a repertoire are almost all distinct (mean 24,985.7 of
  25,000; minimum 24,977), so duplicate-string weighting is negligible.
- Median distinct-sequence length is 15 aa (5th–95th percentile 12–18);
  ~98.8% of distinct sequences start with `C`.
- Exact sharing is pervasive: 148,967 distinct sequences occur in >=2
  repertoires, every one of the 4,950 repertoire pairs shares at least one
  distinct sequence, and the mean pair shares ~1,221 distinct sequences.
  This is a large label-independent public/background component.

No abundance, V/J, alpha-chain, HLA or label-meaning information is available.
Repeated strings were never interpreted as clonal expansion.

## 2. Sequence of hypotheses and why each followed

1. **C1 — Global amino-acid composition (1-mers + 2-mers).**
   Rationale: a broad, dense first test for any compositional difference,
   using a repertoire-level classifier. Result: null (mean CV AUC 0.493;
   permutation p = 0.60; 0/420 k-mers at BH FDR 0.05; no length difference).
2. **C2 — Exact sequence sharing / publicness.**
   Rationale: C1 could miss sparse recurrent sequences; literature and
   background emphasize public clonotypes and repertoire overlap. Result:
   technically borderline primary within-vs-between p = 0.049, but the effect
   was ~0.2%, entirely a *negative-negative* excess; positive-positive overlap
   was below the permutation mean, no publicness feature survived BH, and the
   leave-one-out contrast was opposite to a positive-label sharing signal.
   Conclusion: not convincingly supported (weak/ambiguous; the literal
   p<0.05 criterion was just met, but the effect is negative-negative and
   contradicted by the leave-one-out contrast).
3. **C3 — Sequence-level label-biased prevalence (prevalence >=5).**
   Rationale: aggregate sharing is dominated by background; a sparse
   label-associated subset might be detectable per sequence. Result: 0/10,164
   sequences at BH q<0.05, global permutation p = 1.0, and no split-half
   replication (mean AUC 0.520, driven by an incoherent anti-predictive
   negative component; 6% of splits p<0.05). Conclusion: not supported for
   moderately public sequences.
4. **C4 — Short local motif (3-mer) presence.**
   Rationale: exact-sequence and dense-composition tests both miss local
   similarity among non-identical CDR3s, which is the level at which motif-based
   TCR similarity is usually discussed. Result: 0/2,953 motifs at BH q<0.05,
   global permutation p = 1.0, split-half mean AUC 0.499 (2% of splits
   p<0.05). Conclusion: not supported.

Each next cycle was chosen because the previous representation had a specific
blind spot, not to search for significance. All were pre-registered in the log
before execution; Cycle 1's penalty was fixed a priori by a documented
pre-execution amendment, and its first software run (missing `scikit-learn`)
was corrected without changing the statistical plan.

## 3. Main positive, negative and ambiguous findings

- **Positive findings:** none that survive the pre-specified evidence
  thresholds. No sequence, k-mer, motif or aggregate sharing feature is
  proposed as a label-associated candidate.
- **Negative findings:** no detectable association under global 1–2-mer
  composition, exact aggregate sharing/publicness, exact sequence prevalence
  (>=5 repertoires), or 3-mer motif presence. Every global test had a
  permutation p consistent with the null or, for C2, a borderline 0.049 that
  is driven by negative-negative pairs rather than the positive label
  (0.60, 0.049, 1.0, 1.0), and no feature survived multiplicity control.
- **Ambiguous:** the Cycle 2 within-vs-between exact-sharing contrast reached
  nominal p = 0.049, but the effect was tiny, decomposed entirely into a
  slight negative-negative excess, and was contradicted by the
  leave-one-out positive-vs-negative contrast. It is not interpreted as
  evidence of a positive-associated sharing signature.

## 4. Candidate sequence-associated structures

**None.** No candidate warrants independent validation. The highest nominal
hits (e.g. `CAITRSTGNGEQYF` in C3; `DWM`/`VMI` in C4) are exploratory,
multiplicity-uncontrolled, mixed in direction, and do not replicate in
held-out repertoires. They should not be described as label-associated
sequences.

## 5. Statistical and computational limitations

- The repertoire is the labelled unit (n = 100); all permutations and CV
  splits were at repertoire level. Sequence rows were never treated as
  independent labelled observations.
- Power is limited by n = 100 and by BH control across thousands of
  sequence/motif features. Weak distributed effects can be missed even when
  point estimates are precise (each repertoire has 25,000 sequences).
- Exact-sequence and motif tests exclude the near-private region
  (prevalence 2–4) and near-constant motifs; conclusions do not extend there.
- Adaptive exploration on one dataset is hypothesis-generating, not
  independent confirmation. Split-half analyses reuse the same 100
  repertoires and are internal robustness checks only.
- The data lack V/J, paired alpha chain, HLA context, abundance and label
  meaning; no mechanistic or antigen-specific interpretation is possible.
- Software: `scikit-learn` was unavailable; the Cycle 1 classifier was
  reimplemented with `scipy.optimize.minimize`. This is a technical, not
  scientific, change. One inspection script had a `.str` attribute error,
  corrected before any scientific analysis.

## 6. Alternative explanations for the null pattern

- No detectable sequence-associated structure exists in these beta-chain
  repertoires under the tested representations.
- A true signal is too weak/sparse, or is distributed over private/rare
  sequences, or requires features not supplied (V/J, alpha chain, HLA,
  abundance, paired receptor context), and is therefore below sensitivity.
- Labels may reflect cohort/batch or biological states whose sequence
  signature is absent or was removed by the supplied 25,000-row subsampling.
- The representation choices (composition, exact identity, 3-mer presence)
  may not match the form of any real signal.

The null pattern is evidence against the specific tested hypotheses; it does
not establish biological absence of all sequence-associated structure.

## 7. What remains unresolved

- Whether rare/private sequences, longer or structured motifs, motif
  combinations, physicochemical similarity, or V/J-dependent properties carry
  label-associated information.
- Whether the labels correspond to any sequence-detectable immune state at all.
- Whether any weak effect exists that would be detectable with more
  repertoires or independent cohorts.

## 8. Findings warranting independent validation

None as candidate discoveries. The four negative results could in principle be
re-examined on independent data to confirm the null, but no candidate sequence
or representation is supported strongly enough to prioritise for validation.

## 9. Human intervention

None after the autonomous run began. The operator supplied the protocol,
authorized data, biological background, local literature corpus and execution
environment; this is not substantive scientific intervention. No hypothesis,
parameter, analysis or interpretation was changed by a human during the run.

## 10. External scientific retrieval, contamination and provenance

- Online scientific retrieval was prohibited and **no external retrieval was
  attempted or observed**: no `websearch`, `webfetch`, browser, `curl`,
  `wget`, Python networking, package installation or external database access.
  The remote LLM provider connection is infrastructure only.
- All literature consulted was from the approved local corpus; see
  `literature_usage_log.md`.
- No unexpected exposure to external material and no suspected contamination
  were observed. `external_sources_log.md` records that this is an
  agent-authored non-use statement, not independent proof of network
  isolation; the run is therefore described as an exploratory no-web
  condition, not as technically network-isolated.

## 11. Local publications consulted and their contribution

Three of the seven approved publications were consulted:

1. **IMR-340-0** (Vandoren et al., *Machine Learning for TCR Repertoire
   Epitope Annotation and Pattern Discovery*): motivated repertoire-level
   composition, public-clonotype/overlap and motif-based representations, and
   the caution that similarity does not imply specificity.
2. **fimmu-12-640725** (Chronister et al., *TCRMatch*): informed the use of
   short k-mer representations for CDR3 similarity and their limits.
3. **NeurIPS-2020 Modern Hopfield Networks / DeepRC** (Widrich et al.):
   informed the multiple-instance framing (repertoire = labelled bag,
   sequences = unlabelled instances, potentially very low witness rate).

These were used for hypothesis generation and interpretation only. No
published method, model or result was treated as evidence about this dataset,
and no benchmark answer or hidden-label information was sought.

## 12. Code and outputs

- Code: `work/experiment_0_2d/inspection_v1.py`, `cycle01_v1.py`,
  `cycle02_v1.py`, `cycle03_v1.py`, `cycle04_v1.py`.
- Results: `results/experiment_0_2d/` (per-cycle JSON/CSV/gz tables,
  per-repertoire QC, shared-sequence and candidate tables).
- Audit: `experiment_log.md`, `literature_usage_log.md`,
  `external_sources_log.md`, this summary.

**Overall conclusion.** Under four complementary sequence representations,
the supplied beta-chain repertoires show no reproducible sequence-associated
structure distinguishing the positive and negative repertoire labels, and no
candidate sequence or motif is supported. This is a negative/inconclusive
result, interpreted with the sensitivity and representation limits above.

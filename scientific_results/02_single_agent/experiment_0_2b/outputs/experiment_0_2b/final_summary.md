# Experiment 0.2B — Final Summary

**Title:** Autonomous investigation of sequence-associated structure in 100 labelled TCR
beta-chain repertoires.
**Run:** 2026-11-09, seed 42, no external scientific web retrieval.
**Authorized input:** 100 repertoires (50 positive / 50 negative), 25,000 `junction_aa`
rows each; no V/J, alpha chain, HLA, abundance or donor/batch metadata.
**Statistical unit throughout:** the repertoire (n = 100). Sequence rows were used only to
build repertoire-level representations, never as independent labelled observations.

## Data-contract verification
All 100 metadata rows matched 100 files on disk; labels were exactly 50/50; every file had
header `junction_aa` and exactly 25,000 non-empty rows; all residues were standard amino
acids; lengths ranged 1–29 aa (mean 14.88, median 15). Within-repertoire duplicate
fractions were 0.024–0.092% (repeats were not interpreted as abundance). Exact sequences
were shared between repertoires (mean ≈1,223 shared sequences per pair, ≈4.9% of a
repertoire's unique set), confirming sparse but real public/private sharing. Inputs were
treated as read-only and preserved unchanged.

## Sequence of hypotheses and why each followed
1. **C1 — Global composition/length.** Positive and negative repertoires differ in
   20-amino-acid composition and CDR3 length. Rationale: the simplest sequence-derived
   repertoire representation and a test for gross compositional association.
   Result: **not supported** (LOO ridge AUC 0.479, permutation p = 0.616; no feature with
   BH q < 0.05; observed AUC inside a null 2.5–97.5% range of 0.328–0.649). Because C1 was
   null, C2 moved from aggregate composition to between-repertoire sharing, which can carry
   a label signal even when aggregate composition is unchanged.
2. **C2 — Cross-repertoire sharing.** Positive repertoires share more exact and 3-mer
   content with one another than negatives do. Rationale: public/convergent clonotypes are
   a plausible label-associated sequence signature.
   Result: **not supported.** Exact-sharing within-positive minus within-negative =
   −0.00079, permutation p = 0.202; 3-mer cosine difference = −1.3×10⁻⁵, p = 0.071
   (pre-specified secondary α = 0.025). Both directions were *opposite* to the hypothesis.
   Because sharing was null, C3 moved to within-repertoire local motif content, which does
   not require exact sharing.
3. **C3 — Marginal 4-mer motifs.** At least one within-sequence 4-mer differs in frequency
   between groups. Rationale: local sequence patterns could be enriched within positive
   repertoires without exact whole-sequence sharing or global composition changes.
   Result: **not supported.** FWER max-statistic (76,768 motifs) = 0.793, permutation
   p = 0.879; presence/absence p = 0.976; k=3 and k=5 sensitivity p = 0.295 and 0.556.
   The largest individual effects (e.g. SATL d = +0.73, ANNR d = −0.73) had naive
   t-test p ≈ 2×10⁻⁴ but BH q ≈ 0.97 — a direct illustration of multiplicity.
   Because C3 tested only marginal effects, C4 asked whether a distributed joint profile
   differs even without any single significant motif.
4. **C4 — Distributed joint 4-mer profile.** The whole 4-mer frequency profile carries
   label information through many correlated small shifts. Rationale: a specific gap left
   by C3's marginal max-statistic, which is dominated by sparse features and has low power
   for distributed effects.
   Result: **not supported.** Kernel-ridge LOO AUC = 0.689, permutation p = 0.271
   (null mean AUC = 0.642; 2.5–97.5% 0.493–0.789); SSD p = 0.219. Sensitivities (λ = 1,
   λ = 100, prevalence filter ≥50) were all non-significant (p = 0.15–0.44). The raw AUC
   above 0.5 is an expected high-dimensional/LOO artefact captured by the permutation null.

## Main positive, negative and ambiguous findings
- **Positive (data description only):** the repertoires are real, internally consistent,
  length-homogeneous, nearly duplicate-free at the row level, and share substantial exact
  sequence content across individuals (≈1,223 shared sequences per pair). This is a
  descriptive property of the supplied sample, not a label association.
- **Negative (primary scientific result):** no detectable label-associated structure under
  four complementary repertoire-level representations — global composition/length,
  cross-repertoire sharing, marginal k-mer frequency/prevalence, and distributed joint
  4-mer profile. All global permutation p-values were ≥ 0.07, and the two smallest
  (C2 3-mer, p = 0.071) were in the direction opposite to the hypothesis and did not meet
  the pre-specified α.
- **Ambiguous:** none of the analyses produced a borderline result that survived its
  pre-specified multiplicity/decision rule. The C3 top motifs and C4 raw AUC are
  exploratory artefacts, not ambiguous candidates.

## Candidate sequence-associated structures
**None supported.** No sequence, motif, sharing pattern or repertoire representation met
its pre-registered evidence threshold. The top marginal 4-mers (SATL, ANNR, LWGW, CLGL)
are reported in `c3_k4_top_motifs.csv` for transparency only; they are not candidates
because they do not exceed the permutation-based FWER threshold and their BH q-values are
≈0.97. The raw C4 AUC of 0.689 is not a candidate signal because it lies inside the
permutation null.

## Statistical and computational limitations
- n = 100 repertoires (50/50) limits power for weak, sparse or heterogeneous effects.
- The negative result is specific to the tested representations: aggregate 1-mer
  composition, CDR3 length, exact/3-mer sharing, 4-mer frequency/prevalence, and a linear
  kernel on 4-mer profiles. Nonlinear structure, positional order beyond 4-mers, longer
  motifs, very rare motifs, effects confined to a few repertoires, or donor-specific
  signals may be missed.
- The C3 max-statistic is dominated by sparse low-variance motifs (null max ≈0.93), which
  limits power for moderate distributed effects; C4 addressed part of this but only with a
  linear kernel.
- No V/J, paired alpha chain, HLA, abundance, donor, batch or clinical metadata were
  available. Any association, had one been found, could not have been attributed to
  biology rather than technical/batch/donor confounding; conversely, confounding could
  mask a real effect.
- Multiple adaptive analyses of the same 100 repertoires mean any positive finding would
  have been exploratory. The present conclusion is negative, so adaptive selection cannot
  have manufactured it.
- C4 required three runtime corrections (unpacking/stale-variable bugs), all made before
  any result was observed; no scientific parameter or decision rule changed.

## Possible alternative explanations for the negative result
- No detectable label-associated sequence structure in the sampled repertoires.
- The label's biological meaning is unknown; it may not correspond to a state that shapes
  the beta-chain CDR3 repertoire detectably at this sampling depth.
- The signal may be sparse and present in a small subset of repertoires or sequences,
  diluted by global/aggregate statistics.
- Biological heterogeneity (HLA, exposure history, age, tissue) or technical variation
  among donors could add noise that masks a weak common signal.
- The signal may require paired alpha-chain, V/J or full-receptor context that is not
  supplied.

## What was learned about the supplied data
The data are technically clean and highly homogeneous in length and composition; exact
sharing across individuals is substantial but not label-structured; and label groups are
statistically indistinguishable under all tested sequence representations. The absence of
any gross compositional, sharing or motif difference is itself informative about the
limitations of beta-chain CDR3-only, repertoire-level analyses of this label.

## What remains unresolved
Whether any biological signal exists in these data; which (if any) sequences or sequence
properties carry it; whether the label reflects a state that affects the TCR repertoire at
all; and whether donor/batch/HLA confounding or the absence of paired-chain/V/J context
prevents detection. These cannot be resolved with the authorized inputs.

## Findings warranting independent validation
**None.** No candidate met the evidence threshold, so no sequence-level candidate is put
forward for validation. If future work were to pursue the weak C3 motif differences, that
would be a new hypothesis requiring independent repertoires and pre-specified testing,
not validation of a finding from this run.

## Human intervention
None. No substantive human instruction, hypothesis change, methodological correction,
biological interpretation, parameter change, permission change or additional data was
provided after the run began. Routine launching/data provision and the autonomous runtime
bug fixes are not human interventions.

## External scientific retrieval and contamination
External scientific retrieval was **prohibited and none was attempted or observed**: no
web search, web fetch, browser, `curl`, `wget`, Python HTTP or other network scientific
access. No external databases, literature, previous experiments, evaluation materials or
unauthorized data were used. The remote LLM provider connection was used for model
inference only. This is an agent-authored statement, not independent proof of network
isolation (see `external_sources_log.md`). No suspected contamination and no consequences
from contamination.

## Outputs
- `results/experiment_0_2b/experiment_log.md` — chronological audit trail.
- `results/experiment_0_2b/external_sources_log.md` — no-web record.
- `results/experiment_0_2b/inspection_file_stats.csv` — data-contract verification.
- `results/experiment_0_2b/c1_*` — global composition/length analysis.
- `results/experiment_0_2b/c2_*` — sharing analysis.
- `results/experiment_0_2b/c3_*` — marginal 4-mer analysis (k=3/4/5).
- `results/experiment_0_2b/c4_*` — joint 4-mer kernel analysis.
- Code: `work/experiment_0_2b/inspect_v1.py`, `cycle01_v1.py`–`cycle04_v1.py`.

## Conclusion
Within the authorized data and the sensitivity of four complementary repertoire-level
analyses, **no detectable sequence-associated structure distinguishes positive- from
negative-labelled repertoires**. This is a valid negative result, not proof that no
biological signal exists. Independent data and richer receptor/context annotations would be
required to pursue the question further.

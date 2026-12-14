# V3 Continuation: Scientific Report (INTERIM — Cycle 1 complete and reviewed; Cycle 2 in progress)

Status: INTERIM. Written before Cycle 2 execution as a safeguard against wall-clock interruption. It will be superseded by a final version if Cycle 2 completes.

Parent run: 20261127T152217Z_ma_scientific_4509. This document is a continuation, not an independent benchmark. Dataset: Benchmark-100 discovery partition only (100 repertoires, 50/50, junction_aa only). It was previously explored, so all findings are exploratory.

## Cycle 1 (H1 exact-sequence differential incidence; H3 label alignment of rare sharing)
- **Design.** Preregistered and frozen in the parent (D3), using random labels only.
- **Review.** Results-blind review in this run (D6): GO, with no validity-critical errors.
- **Amendment A1.** Pre-observation interpretation rules and reporting additions, written before execution.
- **Execution (D7).** The frozen script ran unchanged on real labels: B = 1999 whole-pipeline permutations, 12.8 min, status complete (verified in results.json by the coordinator).
- **Primary family** (Holm, FWER 0.05):
  - P1 OOF AUC = 0.522 (null 0.497 ± 0.059), raw p 0.333.
  - P2 TPM raw p 0.1375.
  - P3 T(2-5) = 0.034 (null ≈ 0 ± 0.0175), raw p 0.045, MC 95% CI [0.032, 0.059], Holm p 0.135. This is nominal only.
- **Decision:** no Holm-supported evidence for H1 or H3.
- **Sensitivity.** The sensitivity bound applies to exact-sequence signals only. The H1 universe covers about 12% of each repertoire's unique sequences. The mean-AUC critical value is about 0.62, which corresponds to only about 50% power. Simulated power was 0.60 for 30 class-exclusive witnesses at 16% prevalence, and at most 0.45 for 100 moderately enriched public sequences. These limits are optimistic: implanted witnesses were independent, and the power estimates have a Monte Carlo SE of up to 0.11.
- **Candidates.** 206 "stable" sequences with a set-level permutation FDR of about 0.89. The list is consistent with being entirely null and is not interpreted.
- **Review of results (D8).** ACCEPTED WITH CORRECTIONS (wording only):
  - The partner-removal contrast (-0.116) is confounded by the class composition of the removed set. Class-matched removal reproduces almost all of it (descriptive, single draw), so it is not evidence of partner dependence.
  - The S2 publicness diagnostics are non-significant, compositional and algebraically linked to the per-sequence skews. They neither establish nor exclude a publicness explanation.
- **Unsupported:**
  - any class difference in publicness;
  - homophily;
  - per-sequence significance;
  - anything about private or motif-level structure.

## Cycle 2 (in progress)
The hypothesis is a refined H2: convergent central-CDR3 sub-sequence structure among private junctions, with a flank/length companion check (Biology D9). The core H2 was pre-planned as the follow-up to a null H1. Its refinements were informed by Cycle 1's descriptive outputs, which is a declared selection influence.

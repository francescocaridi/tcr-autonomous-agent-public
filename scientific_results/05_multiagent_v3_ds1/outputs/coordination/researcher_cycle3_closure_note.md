# V3 Cycle 3: D23 corrections and offline F9 verification

## Status and provenance

This note was prepared externally after the Claude Code V3 Continuation 4
run `20261128T214412Z_ma_scientific_12141` terminated at its five-hour
usage limit. It is not an agent-generated D24 deliverable or an
independent D25 review.

The original scientific run artifacts remain unchanged.

## Required interpretation correction F5

The final synthesis must include the following qualification immediately
after reproducing the preregistered R3-3 reading:

> These powers assume novel, private implants, i.e. the regime in which
> the leave-one-out expectation is zero and the score is most sensitive.
> Clusters involving sequences with neighbours in other repertoires
> (e.g. around shared or generation-favoured junctions) were not
> simulated; power for them is expected to be lower (SM3 already showed
> reduced power), so the null is uninformative about them.

This qualification limits the scope of the negative H6/P5 finding.

## Required interpretation correction F6

The SM2 simulation used **exact per-carrier 5-mers**.
Degenerate motifs (e.g. BLOSUM-defined motifs) were not simulated.
The negative result must not be extended to these untested alternatives.

## D24(a): F9 offline verification

The script prepared during delegation D24 was executed externally in
an isolated, label-free environment after the agentic run terminated.

- Core S/covariates/diagnostics: EXACTLY_EQUAL.
- All frozen NPZ arrays: EXACTLY_EQUAL.
- Summary JSON quantities: EXACTLY_EQUAL.
- Maximum absolute score-matrix difference: 0.
- Pre/post integrity checks: PASS.
- No changes to frozen inputs or scientific artifacts.
- Evidence: `/home/francesco/tcr_opencode_audit/benchmark_evaluation/d24_f9_offline_12141/recompute_check.json`
- Evidence SHA-256: `303a0cc867bd63b9d068b2bc3dfd6e340659b101400d37a61ce3e46b6e80db52`.

This closes the numerical reproducibility gap identified by D23 F9.
It does not reconstruct the historical source bytes that originally
generated the frozen score matrix.

## Scientific interpretation

Across P1-P5, no primary hypothesis remains significant after Holm
correction. The smallest Holm-adjusted p-value is 0.225 (P3).
No disease-associated TCR signature has been confirmed.

These findings do not exclude untested association structures.

## Remaining workflow status

- D23 agent review: completed.
- D24(a) numerical verification: completed externally, not autonomously.
- D24(b) wording corrections: documented here for the final synthesis.
- New Coordinator final report: not produced by the run.
- D25 final agent review: not performed.

No additional scientific cycle or real-label test is warranted by
these corrections.

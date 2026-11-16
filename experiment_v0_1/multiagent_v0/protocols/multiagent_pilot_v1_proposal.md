# Multi-Agent Scientific Pilot V1 - Design Proposal

Status: Proposed; not implemented or approved.
Basis: Retrospective audit of the 2026-11-16 pilot.

## Objective

Evaluate whether a controlled review-correction-re-review
cycle improves the scientific reliability of autonomous
TCR repertoire investigations.

## Observed limitations

1. The four-delegation budget was exhausted before
   post-review correction could occur.
2. The Reviewer reached its eight-step limit before
   inspecting all critical code and intermediate artifacts.
3. Material metric-reporting inconsistencies survived.
4. Operational completion did not guarantee complete
   scientific verification.

## Candidate budgets

- Coordinator: 24 steps
- Biology: 12 steps
- Statistics: 24 steps per delegation
- Reviewer: 20 steps per delegation
- Delegations: up to 6
- Overall wall-clock safety limit: initially 90 minutes

These are experimental choices, not validated optima.

## Proposed workflow

1. Scientific hypothesis generation.
2. Analysis design and execution.
3. Independent methodological and code review.
4. Targeted correction of material findings.
5. Independent verification of corrections.
6. Final evidence-calibrated scientific report.

## Reviewer requirements

Report:
- Components inspected.
- Checks actually performed.
- Findings, supporting evidence, and severity.
- Components not inspected.
- Required corrections and unresolved issues.

Prioritize statistical validity, leakage, alignment,
inference, and result-report consistency.

## Stopping rules

Stop when:
- No material findings remain unresolved; or
- Time, steps, or delegation budget is exhausted.

Budget exhaustion must be reported as incomplete review
or incomplete correction, never as scientific validation.

## Evaluation

Compare against frozen previous pilots using:
- Scientific validity and methodological errors.
- Critical error detection and correction.
- Review coverage.
- Autonomous completion.
- Computational cost and delegation usage.
- Strength of scientific evidence and calibration.

Multiple changes in V1 prevent attributing any improvement
to one individual configuration change.

## Constraints

Do not prescribe particular scientific discoveries.
Do not modify frozen historical runs.
Do not expose the protected holdout during development.
Do not launch a new pilot before protocol review.

## Refinements after agent-instruction audit

The current Coordinator already requires correction of
methodological errors identified by Reviewer.

The current Reviewer already requires:
- Inspection of actual evidence.
- Explicit identification of inspected artifacts.
- Separation of confirmed errors from suspected risks.
- Concrete corrective recommendations.

These instructions should be preserved, not duplicated.

### Main operational changes proposed

1. Increase Reviewer from 8 to approximately 20 steps.
2. Allow up to 6 delegations initially.
3. Keep Coordinator at 24, Biology at 12, and
   Statistics at 24 steps per delegation initially.
4. Preserve the 90-minute wall-clock safety timeout
   unless subsequent evidence justifies changing it.
5. Permit targeted correction and re-review where
   material findings justify further delegation.

### Scientific completion criteria

The Coordinator must distinguish:
- Analysis completed.
- Review completed with adequate critical-path coverage.
- Review incomplete due to budget or missing evidence.
- Material findings corrected and verified.
- Material findings unresolved.

Review coverage must be adapted to the analysis actually
performed, rather than imposing a fixed scientific method.

An agent returning successfully does not establish that
its scientific task was completed.

### Reviewer verification capabilities

The current Reviewer can read, search, and inspect files
but cannot execute independent computational checks.

Increasing steps improves possible inspection coverage,
not computational verification capability.

Options for later evaluation:
- Preserve read-only static review.
- Add narrow deterministic verification outside the
  agent workflow.
- Evaluate tightly sandboxed computational review.

Do not broaden Reviewer execution permissions without
a separate security and methodology review.

### Experimental interpretation

V1 changes more than one operational parameter.
A better result would not establish which specific
change caused the improvement.

Budget consumption, actual review coverage, corrected
errors, and unresolved issues should be documented.

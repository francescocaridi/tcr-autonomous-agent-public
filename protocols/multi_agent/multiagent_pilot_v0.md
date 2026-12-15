# Multi-Agent TCR Scientific Discovery Pilot v0

Status: Proposed protocol - not yet executed.

## 1. Scientific objective

Investigate whether a lightweight multi-agent system can
autonomously generate, test, critique, and iteratively refine
scientific hypotheses about disease-associated sequence-level
structure in TCR repertoires.

Scientific discovery is the primary objective.
Agent collaboration and critical review are mechanisms intended
to improve the quality and reliability of this investigation.

Negative and inconclusive findings are valid outcomes.

## 2. Proposed architecture

- Coordinator: scientific coordination, delegation, integration,
  iteration decisions, and budget management.
- Biology/Literature Specialist: biological hypotheses,
  interpretation, and scientific literature research.
- ML/Statistics Specialist: experimental design, implementation,
  statistical analysis, and computational evaluation.
- Reviewer: independent assessment of methods, implementation,
  evidence, limitations, and conclusions.

The architecture should support iterative collaboration,
not only a fixed sequence of tasks.

## 3. Biological background and literature

Provide a concise initial biological background.

The Biology Specialist must be explicitly encouraged to
search for additional relevant literature using Europe PMC.

At least one focused literature search should be attempted
during initial hypothesis generation, unless prevented by a
documented technical or scientific reason.

Additional searches should be motivated by scientific needs,
including unexpected results and competing explanations.

Literature-derived claims must be traceable to sources.
Literature access must not expose historical experiment results.

## 4. Scientific autonomy

Agents should autonomously select hypotheses, representations,
statistical methods, and follow-up analyses.

Do not prescribe specific analyses solely to reproduce
previous experiments or obtain significant results.

Require explicit hypotheses, appropriate statistical reasoning,
reproducible computation, and critical interpretation.

## 5. Dataset and information boundaries

Initial diagnostic discovery pilot:
the historical AIRR-ML-25 subset of 100 repertoires
(50 positive, 50 negative).

Existing results and reviews must not be provided to
the discovery agents.

Previous runs and their artifacts remain unchanged.

The separately proposed 80-discovery / 20-holdout split
must not be used for development or debugging.

Findings on previously explored repertoires remain exploratory,
not independent biological validation.

## 6. Pilot structure

Target one complete scientific investigation cycle.
A second cycle is optional if resources permit.

Each cycle should contain:
- Hypothesis and scientific rationale.
- Analysis design.
- Executable implementation and results.
- Biological and statistical interpretation.
- Independent critical review.
- Decision: revise, continue, or stop.

Reserve resources for review and final reporting.

## 7. Preliminary evaluation

Primary:
- Scientific relevance and informativeness.
- Validity of generated hypotheses and analyses.
- Quality of evidence and biological interpretation.
- Scientifically justified progression between hypotheses.

Secondary:
- Error detection and correction.
- Collaboration and handoff quality.
- Computational and step-budget efficiency.
- Reporting completeness and reproducibility.

A reviewer replay on frozen historical artifacts is a
separate diagnostic exercise, not a discovery result.

## 8. Decisions pending technical verification

- Exact runtime agent configuration.
- Tool access and permission enforcement.
- Europe PMC integration for the Biology Specialist.
- Step and token budgets for coordinator and subagents.
- Handoff format and audit capture.
- Exact stopping rules and operational go/no-go criteria.

No scientific pilot may start before these are specified
and the required technical checks have passed.

## Scientific evidence and interpretation policy

Statistically valid and robust disease-label associations
are scientifically valuable even without a known
biological or mechanistic explanation.

Repertoire similarity, sequence-associated patterns,
and other representations must not be excluded solely
because their biological interpretation is difficult.

Distinguish:
- Statistical association.
- Robustness and independent generalization.
- Identification of contributing sequences or features.
- Biological and mechanistic explanation.

Do not claim a stronger level of evidence than
the analysis supports.

Sequence-level signature discovery remains an important
objective, but scientifically meaningful repertoire-level
findings must also be reported.

Do not prescribe a primary analytical method before
the agents have examined the authorized data contract.

## Verified pilot data contract

Dataset: AIRR-ML-25, historical Experiment 0.2 subset.

Authorized input path:
`/workspace/data/experiment_0_2_input/`

Verified structure:
- 100 repertoires: 50 positive and 50 negative.
- 25,000 sequence rows per repertoire.
- 2,500,000 sequence rows in total.
- Metadata: repertoire_id, filename, label_positive.
- Sequence files: junction_aa (amino-acid sequences).
- All expected files exist and passed structural checks.

Scientific constraints:
- Labels are assigned to repertoires, not individual sequences.
- Equal row counts do not establish equal biological sampling
  depth or remove confounding.
- Do not interpret repeated rows as reliable clonal abundance.
- Do not assume V/J annotations, paired alpha chains,
  HLA, clinical covariates or phenotype data are available.
- The biological meaning of the label must not be invented.
- Repertoire IDs must not automatically be treated as
  independently sampled donors.

Scientific investigation:
- Agent-selected hypotheses and methods are encouraged.
- Repertoire similarity, motifs, sequence properties and
  other statistically justified representations are eligible.
- Mechanistic interpretability is not a prerequisite for
  a statistically valid association.
- Distinguish repertoire-level association from
  identification of contributing sequences.
- Robustness, leakage prevention and uncertainty matter.
- This subset was explored in historical runs; new findings
  on it remain exploratory rather than independently confirmed.

Information boundaries:
- Historical results and reviews are excluded from agent inputs.
- The separately prepared holdout is unavailable.
- Original datasets and historical artifacts remain unchanged.

The Coordinator must communicate this contract to specialists
before asking them to propose executable analyses.

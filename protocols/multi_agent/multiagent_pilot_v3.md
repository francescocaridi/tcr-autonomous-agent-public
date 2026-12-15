# Multi-Agent TCR Scientific Discovery Protocol v3 (Benchmark-100)

Status: Proposed; not yet executed.

## 1. Scientific objective

Investigate disease-label-associated sequence-level and repertoire-level
structure in TCR repertoires using an autonomous, critically reviewed
multi-agent scientific investigation.

Scientific discovery is the primary objective. Agent orchestration,
predictive accuracy, and task completion are not sufficient measures
of scientific success.

Statistically valid associations can be valuable without a known
biological or mechanistic explanation. Negative and inconclusive
findings are valid outcomes.

## 2. Agent roles

- Coordinator: scientific strategy, delegation, evidence integration,
  iteration decisions, and reporting.
- Biology: literature research, hypothesis generation, biological
  reasoning, and interpretation.
- Statistics: experimental design, implementation, computation,
  statistical inference, and reproducibility.
- Reviewer: independent assessment of design, implementation,
  evidence, uncertainty, and conclusions.

The four-agent architecture is retained from V1.

## 3. Scientific autonomy

Agents select hypotheses, representations, methods, and justified
follow-up investigations autonomously.

Do not prescribe a particular method, representation, motif length,
classifier, clustering strategy, or expected positive result.

Consider evidence for associations at repertoire, sequence,
sequence-family, motif, or other defensible levels.

Distinguish:
- Predictive discrimination.
- Statistical association.
- Robustness and generalization.
- Identification of contributing sequences or features.
- Biological or mechanistic explanation.

No single category automatically establishes the others.

## Verified pilot data contract

Dataset: AIRR-ML-25 train_dataset_1, fixed Benchmark-100 partition (50 positive, 50 negative).

Authorized input:
  /workspace/data/benchmark_100/

Verified partition metadata:
- 100 repertoires.
- 50 positive and 50 negative labels.
- Metadata fields: repertoire_id, filename, label_positive.
- Repertoire sequence field: junction_aa only.
- All 100 referenced repertoire files exist and passed
  initial gzip/header/readability checks.
- All 100 benchmark repertoires were explored previously.

Do not assume:
- V or J gene annotations.
- Paired alpha chains, HLA, clinical metadata, or batch covariates.
- Reliable clonotype abundance from repeated rows.
- Independently sampled donors based solely on repertoire IDs.
- A particular disease mechanism or antigen specificity.

Labels are repertoire-level, not sequence-level.

The total number of sequence rows and scientific independence
of samples have not yet been comprehensively verified.

Prior exploration of 100 discovery repertoires means findings
from this partition are exploratory, not independent validation.

## 4. Data boundaries

Only the discovery partition is authorized for agent analyses.

The separate 80-repertoire holdout must not be mounted,
inspected, summarized, used for debugging, or consulted
during development or hypothesis selection.

Do not access historical run artifacts or post-run reviews.
Do not modify previous experiments.

Input data are read-only.
All analytical outputs must be written to the authorized
work/results directories.

Do not send sequences, sample identifiers, or experimental
results to external literature services.

## 5. Scientific investigation

Aim for one complete, scientifically meaningful primary
investigation, with optional justified refinement.

Before expensive computation:
- Specify the hypothesis and statistical unit.
- Identify the relevant available data.
- Define the principal evaluation or inferential method.
- Identify likely leakage and confounding risks.
- Estimate computational feasibility and resource needs.
- Define what evidence would support or weaken the hypothesis.

Biology should conduct a focused Europe PMC literature search
when available. Literature-derived claims require traceable
references; the literature does not prove an association
in the current dataset.

Statistics should prefer efficient, reproducible implementations
suited to the 100-repertoire scale.

Use suitable training/validation separation. Learned
preprocessing, feature selection, and model tuning must
not use evaluation labels or improperly inspect test data.

Account for multiple testing and adaptive selection.
Document the actual statistical procedure and its limitations.

## 6. Review and iteration

The Reviewer may critique a substantive analysis plan
before expensive execution when this would prevent a
material methodological error.

The Reviewer must critically examine available results
and the corresponding implementation.

Report:
- Files and evidence actually inspected.
- Confirmed versus suspected errors.
- Unverified computations.
- Unsupported claims.
- Minimum necessary corrections.

The Reviewer has read-only tools and must not claim
independent computational reproduction.

The Coordinator should prioritize targeted correction
and re-review when scientifically necessary and feasible.

Do not exhaust the budget on formal review steps when
there is no meaningful scientific evidence to review.

## 7. Computational discipline

Current execution uses Claude Code on WSL with Bubblewrap
filesystem mounts. Do not assume that legacy Docker agent
memory or CPU limits remain enforced.

The V3 benchmark launcher has a 180-minute wall-clock safety limit
unless explicitly configured otherwise.

Before running expensive procedures, assess their cost.
Avoid naive exhaustive computation when scalable
alternatives answer the same scientific question.

For long or repeated scientific computations:
- Inspect the implemented loops for unnecessary repeated
  expensive calls across variants, folds, seeds, or summaries.
- Time a representative complete unit of work and estimate
  total cost from the actual implemented number of executions,
  including nested selection and validation.
- Prefer recoverable incremental checkpoints when feasible;
  explicitly identify partial outputs as incomplete.
- Reassess feasibility before optional follow-up investigations,
  preserving capacity for critical review and final synthesis.

Prefer a completed primary analysis with critical review
to several incomplete investigations.

Record execution status, random seeds, parameter choices,
code, results, and unresolved limitations.

## 8. Delegation budget

For V3, use at most 25 specialist delegations across up to five
scientifically motivated investigation cycles. These are ceilings,
not targets. A cycle should produce substantive evidence or a
justified negative or inconclusive result, receive appropriate
critical review, and inform the next scientific decision.

The Coordinator may stop before five cycles if further work is not
scientifically justified, repeated failures prevent progress, or
the available run budget is insufficient. Prioritize completing
and reviewing meaningful investigations over maximizing the
number of cycles or delegations.

Reserve sufficient capacity for:
- Biological hypothesis development.
- Statistical planning and execution.
- Critical review.
- Targeted correction when warranted.
- Coordinator synthesis.

A preliminary Reviewer consultation is optional, not a
mandatory additional delegation.

Per-agent model-turn limits and resource restrictions
are configured separately by the runtime.

## 9. Scientific reporting

The final report must describe:

1. Hypotheses and scientific rationale.
2. Analyses actually executed.
3. Evidence and quantitative results.
4. Statistical validity, robustness, and uncertainty.
5. Candidate sequences or features, if supported.
6. Reviewer coverage and corrections.
7. Incomplete or unverified analyses.
8. Alternative explanations and limitations.
9. Scientifically justified next investigations.

Never claim that an analysis completed because its
script exists or a specialist said it completed.

Never claim independent biological validation from
the discovery partition alone.

## V3 computational execution guidance

The Benchmark-100 repertoire files have .tsv.gz names and are
gzip-compressed. Read them with gzip.open, not plain open,
head, or wc -l.
Do not infer sequence counts from compressed file line counts.

For Python scripts:
- Use the Write tool to create files in work/statistics/.
- Do not create scripts using Bash heredocs or shell redirection.
- Execute saved scripts using a simple Bash command, for example:
  "$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/analysis.py
- Avoid unnecessary compound Bash commands, pipelines, shell loops,
  directory changes, and dynamic path discovery.
- Do not attempt to circumvent permission denials.

The V2 environment provides numpy, scipy, and scikit-learn.
Pandas is not guaranteed to be installed and is not required.

Test essential libraries individually if imports fail.
Distinguish missing packages from permission errors.
If a simple authorized script execution is denied, report
the exact failure rather than trying increasingly complex
shell commands.

Prioritize actual scientific execution over environment
exploration, while respecting all sandbox restrictions.

## V3 investigation completion and coordination

The Coordinator must prioritize completing and critically reviewing
one substantive scientific investigation before expanding into
additional hypotheses.

Scientific iteration and stopping:
- Aim to conduct up to five scientifically meaningful investigation
  cycles rather than stopping after the first completed analysis.
- After each cycle, assess whether a methodological correction,
  robustness check, alternative hypothesis, or further investigation
  could provide meaningful new scientific evidence.
- Continue when a concrete, scientifically justified next step exists.
- Stop early only when no worthwhile next step can be identified,
  or operational limits prevent further reliable investigation.
- Do not pursue additional cycles merely to improve predictive
  performance or obtain statistical significance.
- Prioritize reviewing and correcting existing results before
  expanding the investigation.
- Document the number of completed cycles and the scientific
  rationale for continuing or stopping.
- Repeated analyses on discovery data are exploratory and do not
  constitute independent validation.

When the Reviewer requests material corrections:
- Delegate targeted corrections to the appropriate specialist.
- Prefer a follow-up Reviewer assessment of corrected evidence
  before starting an optional new investigation, when feasible.
- If re-review cannot be completed, explicitly classify the
  corrected results as not independently re-reviewed.

For asynchronous specialist delegations:
- Use only supported completion notifications and tools.
- Do not attempt to use unavailable Monitor functionality.
- Do not poll internal task files using shell sleep/tail commands.
- Distinguish agent launch acknowledgements from completed work.

For scientific computations in non-interactive Claude Code (-p):
- Execute scientific Python scripts in the foreground.
- Never leave a required computation running when a specialist
  returns to the Coordinator or ends its turn.
- For lengthy computations, request an appropriate Bash timeout
  within the configured runtime limits.
- Do not use artificial sleep commands or polling to wait.
- Verify exit status and output integrity before reporting completion.
- If a computation times out, report it as incomplete and preserve
  existing artifacts rather than claiming successful execution.

For scientific literature retrieval:
- After two consecutive HTTP 502 or equivalent gateway failures,
  stop retrying the literature service during that investigation.
- Continue with supplied biological background where appropriate.
- Never present unverified literature references as retrieved evidence.

Scientific autonomy remains unchanged:
- Agents select hypotheses, methods, and analyses.
- Do not require H2, Hamming-distance methods, or any predetermined
  positive finding.
- Prefer a complete reviewed investigation over several unfinished
  analyses.

## V3 offline scientific literature

Three reference papers are available as read-only text files:

- `/workspace/background/literature/IMR-340-0.txt`
  (Vandoren et al., 2026: TCR repertoire analysis and pattern discovery).
- `/workspace/background/literature/fimmu-12-640725.txt`
  (Chronister et al., 2021: TCRMatch and sequence similarity).
- `/workspace/background/literature/NeurIPS-2020-modern-hopfield-networks-and-attention-for-immune-repertoire-classification-Paper.txt`
  (Widrich et al., 2020: DeepRC and repertoire classification).

Biology may consult these references when scientifically useful,
including when Europe PMC is available. If online literature
retrieval fails, use relevant offline references rather than
repeatedly retrying the unavailable service.

Do not read all papers by default or treat their methods as
mandatory. Hypothesis selection remains autonomous.

Distinguish offline references from publications actually
retrieved through Europe PMC. Cite only evidence supported
by the consulted source. Literature does not establish
findings in the current dataset.

Statistics and Reviewer may consult the same references
when needed for methodological decisions or critical review.

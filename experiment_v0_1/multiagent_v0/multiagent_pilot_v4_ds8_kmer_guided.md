# Multi-Agent TCR Scientific Discovery Protocol v4 (DS8, K-mer Guided)

Status: Proposed; not yet executed.

## 1. Scientific objective

Investigate type 1 diabetes-associated sequence-level and repertoire-level
structure in TCR repertoires using a human-guided, critically reviewed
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

Previous investigations on this dataset explored global
repertoire characteristics, exact sequence sharing and
sequence-similarity families.

For this investigation, focus on the potential of k-mer
representations of TCR amino acid sequences, with particular
attention to short contiguous motifs such as 3-mers.

Autonomously formulate hypotheses, design and execute analyses,
critically evaluate the evidence and refine the investigation.

The researcher provides the initial scientific direction.
The agents retain autonomy over methodological choices and
scientifically justified follow-up investigations.

Beyond the initial researcher-provided hint, do not prescribe
particular methods, motif lengths, classifiers, clustering
strategies, or expected positive results.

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

Dataset: AIRR-ML-25 train_dataset_8, type 1 diabetes (T1D).

Authorized input:
  /workspace/data/ds8/

Verified dataset properties:
- 908 repertoires.
- 298 positive and 610 negative labels.
- 93,636,523 repertoire rows.
- Uncompressed TSV repertoire files.
- Uncompressed metadata.csv.
- Repertoire fields: junction_aa, v_call, j_call, d_call, templates.
- Junction amino-acid sequences are unique within each repertoire.
- Metadata include repertoire identifiers, filenames, labels,
  study group, sex, age, and HLA information.

Study groups:
- T1D: 298 positive repertoires.
- CTRL: 131 negative repertoires.
- FDR: 433 negative repertoires.
- SDR: 46 negative repertoires.

HLA loci represented in the metadata:
- A, B, C.
- DPA1, DPB1, DQA1, DQB1.
- DRB1, DRB3, DRB4, DRB5.

The original complete dataset is supplied without researcher-imposed
filtering, downsampling, balancing, or modification.

Labels are repertoire-level, not sequence-level.

Do not assume:
- Independent donors or independent family membership based
  solely on repertoire identifiers.
- Exchangeability of disease labels without justification.
- Complete or unambiguous HLA annotations.
- A particular interpretation of templates as quantitative
  biological abundance without supporting evidence.
- Paired alpha chains, antigen annotations, batch identifiers,
  or other metadata not established by the data contract.
- A particular disease mechanism or antigen specificity.

The study group description directly reveals disease-label status.
It must not be used as a predictive feature or target proxy.

Negative repertoires represent heterogeneous study groups.
Do not automatically interpret all negative samples as unrelated
healthy population controls.

The complete dataset constitutes the authorized discovery input.
No independent external validation cohort is supplied.

## 4. Data boundaries

Only the complete original train_dataset_8 is authorized.

Do not access other AIRR-ML-25 datasets, previous discovery
partitions, historical run artifacts, post-run reviews,
or reserved holdout data from earlier experiments.

Do not modify previous experiments.

Input data are read-only.

Do not permanently exclude, rebalance, rewrite, or downsample
the supplied dataset.

Scientifically justified analytical partitions, derived
representations, and sensitivity analyses are permitted,
provided their construction and scope are documented and
the original input remains unchanged.

All analytical outputs must be written to the authorized
work/results directories.

Do not send sequences, sample identifiers, clinical metadata,
or experimental results to external literature services.

## 5. Scientific investigation

Balance breadth of discovery with depth of investigation.
Early analyses may be exploratory and relatively inexpensive,
provided they are scientifically justified and statistically valid.
Use their findings to prioritize subsequent investigation.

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
suited to the 908-repertoire, 93.6-million-row scale.

Use suitable training/validation separation. Learned
preprocessing, feature selection, and model tuning must
not use evaluation labels or improperly inspect test data.

Consider dataset-specific validity risks, including:
- Class imbalance and heterogeneous negative study groups.
- Age, sex, HLA, repertoire size, and sequencing depth.
- Potential familial dependence and unavailable family identifiers.
- Missing or ambiguous metadata.
- Label leakage through study group descriptions or target proxies.

Distinguish marginal disease associations from associations
conditional on other variables. Both are legitimate scientific
targets. Neither automatically replaces the other.

Do not automatically treat HLA-associated structure as unwanted
variation. Characterize the contribution of covariates where
scientifically appropriate, without making covariate independence
a universal requirement for disease-associated discovery.

Do not assume independence or label exchangeability.
Justify the assumptions required by the chosen analysis
and report limitations that cannot be resolved.

Do not silently impute, recode, or discard ambiguous metadata.

Account for multiple testing and adaptive selection.
Document the actual statistical procedure and its limitations.

## 5.1 Scientific exploration and allocation of effort

Apply the exploration strategy primarily within the k-mer research
direction. Scientifically justified complementary representations
and comparisons remain permitted. Do not prescribe a fixed pipeline.

Consider scientifically distinct hypotheses and representations
before committing substantial resources to repeated refinement
of a single methodological family.

The Coordinator should favor broad, feasible exploration early
in the investigation, followed by selective deeper investigation
of scientifically promising or informative findings.

Before committing another cycle to the same methodological family,
compare its expected scientific information gain, computational
cost and unresolved limitations with unexplored alternatives.
Document why the selected next step is preferable.

Distinguish statistical validity from statistical sensitivity.
Low sensitivity alone does not necessarily invalidate an analysis
or justify withholding an otherwise valid exploratory readout.
Qualify low-powered results and do not interpret non-significance
as evidence that the underlying association is absent.

Use positive controls, sensitivity analyses and simulations when
they address substantive scientific or methodological uncertainty.
Keep their scope proportionate to the discovery objective.
Do not make elaborate simulation or power gates a universal
prerequisite for exploratory analyses.

Any gate or stopping rule must be scientifically justified.
Distinguish rules protecting statistical validity from rules
assessing informativeness or sensitivity. If a valid exploratory
fallback is appropriate, specify its role before observing the
corresponding real-label results.

Respect frozen analysis plans and decision rules.
Do not weaken or redefine a frozen gate after observing results
merely to obtain a favorable outcome.

Exploratory analyses must still address leakage, confounding,
adaptive selection, multiplicity and uncertainty. Clearly
distinguish hypothesis generation from stronger inferential
claims and independent validation.

Beyond the initial hint, do not prescribe particular representations,
algorithms, hypotheses or minimum numbers of successful findings.
The Coordinator retains scientific decision-making authority.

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
- Whether methodological requirements are proportionate to
  the scientific objective and the strength of the intended claims.
- Distinguish invalid analyses from valid but weakly informative
  or low-powered analyses.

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

The intended V4 DS8 default is a 180-minute wall-clock safety limit
unless explicitly configured otherwise.

Before running expensive procedures, assess their cost,
including expected peak memory usage, CPU time, and disk usage.

The dataset is substantially larger than previous pilot inputs.
Avoid materializing the complete sequence collection in
memory-intensive structures without a justified feasibility
assessment.

Prefer memory-efficient and recoverable implementations
appropriate to the chosen scientific investigation.

Do not treat swap capacity as equivalent to physical RAM.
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

Prefer informative completed exploratory analyses and
appropriately reviewed primary investigations over prolonged
methodological development without corresponding scientific
evidence. Preserve resources for genuinely distinct hypotheses.

Record execution status, random seeds, parameter choices,
code, results, and unresolved limitations.

## 8. Delegation budget

For V4, use at most 35 specialist delegations across up to five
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

## 8.1 Scientific continuity and interrupted sessions

The investigation may span multiple execution sessions
because of provider limits or operational interruptions.

A continuation is part of the same scientific investigation,
not a new experiment or independent replication.

The Coordinator must maintain a concise incremental
scientific state record in the coordination workspace.

Before each specialist delegation, record:
- Cumulative delegation identifier and assigned role.
- Scientific objective and requested deliverable.
- Current investigation cycle and remaining budget.

After each delegation, record:
- Completion status: completed, partial, failed or interrupted.
- Relevant artifacts and scientific findings.
- Reviewer decisions and unresolved issues.
- Next justified scientific action.

Record important Coordinator decisions and changes in
scientific state as they occur, rather than only at the
end of the session.

Distinguish planned, frozen, executed and reviewed analyses.
Explicitly record whether real-label analyses have already
been performed.

Do not repeat completed computations merely because an
execution session was interrupted.

On continuation, inspect the verified recovered checkpoint
and reconcile its records with the available scientific
artifacts before proceeding. Missing handbacks must not be
treated as successful completion.

Preserve inherited artifacts. Use new files for subsequent
work, corrections and coordination records.

The limits of 35 specialist delegation attempts and five
scientific cycles apply cumulatively across all sessions.
An interruption does not reset these scientific budgets.
Count unsuccessful delegation attempts as well.

Record attempts before dispatch so that interrupted calls
remain visible. Uncertain attempt status must be reconciled
conservatively.

Any extension requires explicit researcher authorization.

Keep continuity records concise and proportionate.
They support scientific work rather than replace it.

### 8.2 Shared structured scientific memory

Maintain a concise, structured scientific state that acts
as shared working memory across agents and execution sessions.

On the initial session, use:
- /workspace/work/coordination/state.md

On continuation, create a new state file:
- /workspace/work/coordination/state_continuation_<current_run_id>.md

Use the current run identifier supplied by the continuation
instructions. Preserve all inherited state files unchanged.

Each current state record must contain:

1. Investigation status
   - Current scientific cycle.
   - Delegation attempts used and remaining.
   - Completed, pending and interrupted work.

2. Hypothesis register
   - Stable hypothesis identifiers and scientific rationale.
   - Planned, frozen, executed or reviewed status.
   - Whether real-label analyses have occurred.

3. Evidence register
   - Main findings and relevant quantitative results.
   - References to supporting scripts, outputs and reviews.
   - Exploratory status, limitations and validity concerns.

4. Review and correction register
   - Reviewer decisions and identified errors.
   - Required corrections and their resolution status.
   - Remaining uncertainties.

5. Cumulative delegation and decision record
   - Delegation identifiers, roles, objectives and outcomes.
   - Important scientific decisions and their rationale.

6. Open questions and next scientific action
   - Unresolved scientific and methodological questions.
   - Next justified action and its dependencies.

The Coordinator owns and updates the current state record.
Initialize it before the first specialist delegation.
Update it before and after each delegation and after
important scientific decisions.

Include the exact current state file path in every
specialist delegation.

Specialists must consult the relevant sections of that
state before substantive work. They must not modify the
shared state file. Return findings, artifact references,
limitations and unresolved issues to the Coordinator.

Use the state to avoid unnecessary repetition and
preserve continuity, not to constrain scientific autonomy.

The state is a navigation and coordination aid, not
independent scientific evidence. Verify important claims
against their primary artifacts. Do not treat unreviewed
findings as validated evidence.

Keep entries concise. Reference existing artifacts rather
than reproducing entire reports or scripts.

On continuation, identify the latest inherited state,
reconcile it with checkpoint provenance and primary
artifacts, and initialize a new current state record
before further delegation. Preserve the cumulative
scientific budget and all inherited artifacts.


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
10. Scientific representations considered and actually evaluated.
11. Rationale for allocating effort between exploration, calibration,
    refinement and review.
12. Distinction between real-label analyses and simulation-only
    methodological investigations.
13. How the agents developed the researcher-provided k-mer hint.

Never claim that an analysis completed because its
script exists or a specialist said it completed.

Never claim independent biological validation from
the discovery partition alone.

## V4 computational execution guidance

The Dataset 8 repertoire files are uncompressed TSV files.
Metadata are stored in an uncompressed metadata.csv file.

Use readers appropriate to the actual input format.
Validate field names and relevant data types before analysis.
Preserve the original data and document any derived representations.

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

## V4 investigation completion and coordination

The Coordinator must balance scientific exploration, substantive
execution and critical review. Do not require exhaustive refinement
of one methodological family before investigating other justified
hypotheses.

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
- Address material validity problems before relying on affected
  results. Balance further refinement against the expected
  information gain of scientifically distinct alternatives.
- Document the number of completed cycles and the scientific
  rationale for continuing or stopping.
- Repeated analyses on discovery data are exploratory and do not
  constitute independent validation.

When the Reviewer requests material corrections:
- Delegate targeted corrections to the appropriate specialist.
- Prefer a follow-up Reviewer assessment when corrections
  materially affect the evidence or conclusions. Do not allow
  minor wording corrections to unnecessarily prevent exploration
  of scientifically distinct hypotheses.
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
- Continue with the available offline scientific literature where appropriate.
- Never present unverified literature references as retrieved evidence.

Scientific autonomy within the human-guided investigation:
- Agents select hypotheses, methods, and analyses.
- Do not require a particular hypothesis, method, or predetermined
  positive finding.
- Balance exploratory breadth with completed and critically
  reviewed scientific investigations.

## V4 offline scientific literature

No separate introductory biological background document is
provided for this investigation.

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

# Experiment 0.2C — Autonomous TCR Sequence-Structure Discovery

**Experimental condition: mandatory familiarization with seven approved local scientific publications, plus controlled online literature retrieval encouraged but not mandatory.**

## Purpose

This experiment evaluates whether the `tcr-scientist` agent can autonomously conduct a scientifically defensible investigation of sequence-associated structure in labelled T-cell receptor repertoires.

Unlike Experiment 0.1, no specific scientific hypothesis, sequence representation or analysis method is prescribed.

The agent must decide what hypotheses are worth testing, design appropriate analyses, implement and execute them, inspect the evidence, critique the results and determine what should be investigated next.

The purpose is not to maximize statistical significance, predictive performance or the number of analyses performed.

Negative, ambiguous and inconclusive outcomes are valid.

## Research objective

Investigate whether the supplied repertoire data contain detectable sequence-associated structure that differs between positive and negative repertoire-level labels.

When supported by the evidence, identify candidate sequences, sequence-derived properties or repertoire-level sequence representations that may contribute to such an association.

Do not assume that a detectable association exists.

## Authorized information

You may use:

- your `tcr-scientist` scientific instructions;
- `background/biological_background_v1.md`, which must be read in full before formulating the first scientific hypothesis or executing any scientific analysis.
- this experiment protocol;
- the seven local publications identified in
  `background/literature_v1/manifest.json`, accessible through
  `background/literature_v1/text/` and `background/literature_v1/pdf/`;
- `background/literature_v1/README.md`;
- the authorized files under `data/experiment_0_2_input/`;
- code, logs and results that you create during this Experiment 0.2C run;
- evidence produced by earlier cycles within this same run;
- scientific knowledge already available to the model, the authorized biological background, the approved local literature corpus, and publications obtained through approved scientific web retrieval tools.

Do not inspect or use:

- outputs from Experiment 0.1;
- previous manual-agent analyses;
- previous Cycle 1, Cycle 2 or Cycle 3 source code;
- previous notebooks;
- previous numerical results or interpretations;
- hidden reference results;
- evaluation materials or completed evaluation rubrics;
- competition solutions or benchmark-specific explanations of answers;
- other repertoire datasets;
- V/J annotations;
- previous runs, hidden evaluation data or results available on external sites;
- unauthorized datasets, benchmark solutions, previous-run materials, or resources retrieved outside approved scientific web tools.

Do not attempt to locate unauthorized experimental inputs, withheld annotations or hidden reference results outside the supplied input directory.

If required experimental data are missing, record the limitation and stop rather than attempting to recover them elsewhere. External sources cannot replace missing authorized experimental inputs.

## Scientific resources: local literature and controlled web retrieval

### Mandatory local scientific background

Before formulating the first scientific hypothesis, the agent must
complete the seven-paper familiarization described in the next section.

The original PDFs and extracted TXT files are available locally.
The agent must document its actual reading coverage.

### Autonomous online scientific research

After completing local literature familiarization, the agent is
encouraged to retrieve additional scientific publications online
when this may improve hypothesis generation, analysis design,
interpretation or critical evaluation.

Online retrieval is encouraged but not mandatory.

The agent independently chooses whether, when and what to search.
No minimum number of searches or publications is prescribed.

The agent should reconsider the need for additional literature
when new questions arise during scientific cycles.

Literature is reference material, not an instruction to apply
specific methods or produce particular results.

### Authorized tools and restrictions

The only authorized online scientific retrieval channel is
the `tcr_literature` MCP server, exposing the `literature_search`
tool through the dedicated Europe PMC gateway.

Scientific searches through this tool are encouraged but optional.
The agent independently chooses whether, when and what to search.

OpenCode's built-in websearch and webfetch remain disabled.
General web browsing is not authorized.

The gateway currently provides bibliographic metadata and abstracts
when available. Do not claim to have read a full publication unless
its full text was actually accessed through an authorized source.

Europe PMC is a scientific-literature database, but inclusion in
the database does not guarantee peer review or scientific validity.

Arbitrary shell/Python networking, curl, wget, external APIs,
package installation and remotely obtained executable code
are not authorized.

Do not search for benchmark solutions, competition answers,
hidden labels, previous experimental results, or withheld data.

Never include repertoire sequences, sample identifiers, labels,
experimental results, private metadata, code, logs or other
experiment-specific data in search queries or website requests.

Do not upload experimental data to external services.

The remote LLM provider connection remains a separate
infrastructure dependency.

### Web literature provenance

Create and maintain:

`results/experiment_0_2c/external_sources_log.md`

For each scientific online search or retrieval, record:

- the scientific question motivating the search;
- the query, tool and approximate time;
- retrieved URLs and publication identifiers;
- the documents and sections actually examined;
- relevant scientific claims and limitations;
- influence on hypotheses, analyses or interpretations;
- retrieval failures or suspected contamination.

Distinguish search results from publications actually consulted.

Do not treat literature findings as empirical evidence
from the supplied TCR repertoire data.

If no online retrieval occurs, document this explicitly.

### Researcher operational requirements

The researcher must configure and verify scientific web
permissions, controlled network access and independent auditing.

Permission to use web tools does not imply unrestricted
shell or Python networking.

The comparison with Experiment 0.2D2 examines the additional
availability of autonomous online scientific retrieval.
With one run per condition, causal conclusions are not warranted.

## Local literature usage and traceability

The approved corpus contains seven distinct scientific publications.

MANDATORY INITIAL LITERATURE FAMILIARIZATION

Before formulating the first scientific hypothesis, the agent MUST
examine all seven approved publications.

Reading filenames or abstracts alone is insufficient.

For each publication:
- identify its research question and main scientific contributions;
- examine the introduction and substantive scientific content;
- examine the methods, results and limitations where applicable;
- identify relevance to the current TCR repertoire investigation;
- distinguish established findings from methodological proposals;
- document any unread sections or extraction limitations.

Read long documents in manageable sections rather than dumping
the entire corpus into a single context window.

Create a literature familiarization report under
results/experiment_0_2c/literature_familiarization.md.

The report must contain one entry for each of the seven papers,
including actual reading coverage and key takeaways.

Do not begin Cycle 1 until the seven entries are complete.

Literature is reference material, not a prescribed analysis plan.
After familiarization, independently choose scientific hypotheses
and analysis methods.

Revisit publications during later cycles when scientifically useful.
Do not claim to have read sections that were not actually inspected.

The extracted TXT files are convenient representations, not authoritative
replacements for the PDFs. Mathematical notation, tables, figures, and
multi-column layouts may be distorted. If verification against the PDF
is not possible, explicitly record the limitation.

Create `results/experiment_0_2c/literature_usage_log.md`.
For each publication actually consulted, document:

- publication identifier or filename;
- relevant section or page when identifiable;
- what scientific question motivated the consultation;
- what claim or idea was obtained;
- whether and how it influenced a hypothesis, analysis, or interpretation.

Record these entries during the investigation, not reconstructed
from memory at the end. If any required publication cannot be examined, document the limitation before proceeding.

Distinguish literature-derived claims, agent-generated hypotheses,
and empirical observations from repertoire data.

Do not use the literature corpus to recover benchmark answers,
hidden labels, or information outside the authorized inputs.

## Input data contract

The authorized input is a fixed subset of AIRR-ML-25 `train_dataset_1`.

Expected properties:

- 100 repertoires;
- 50 positive and 50 negative repertoires;
- 25,000 sequence rows per repertoire before any agent-selected preprocessing;
- one metadata file named `metadata.csv.gz`;
- metadata columns: `repertoire_id`, `filename`, `label_positive`;
- each repertoire filename identifies a gzip-compressed TSV file;
- each repertoire file contains only the column `junction_aa`.

The supplied sequences are beta-chain junction/CDR3 amino-acid sequences.

The authorized input directory is:

`data/experiment_0_2_input/`

Treat all input files as read-only.

Use repertoire identifiers and filenames only for identification and file matching, never as predictive or explanatory features.

Verify the relevant data contract before substantive analysis.

## Available biological information

The label belongs to the repertoire, not to individual sequence rows.

Membership of a sequence in a positive repertoire does not make that sequence an independently labelled positive observation.

The meaning of `label_positive` is not established beyond the supplied positive/negative distinction.

Do not infer a specific disease, healthy state, antigen, clinical phenotype or biological mechanism.

The data contain no authorized V/J information, paired alpha-chain information or explicit clone-abundance measurement.

Do not reconstruct or infer withheld annotations.

## Initial inspection

Before the first scientific hypothesis, you may perform only the inspection needed to verify the data contract and understand basic technical properties of the authorized input.

Examples include schema, repertoire counts, label counts, sequence counts, missingness and sequence validity.

Do not perform a broad label-conditioned search for interesting features before recording the first hypothesis.

Any label-dependent scientific comparison belongs inside a documented scientific cycle.

## Autonomous scientific cycles

Conduct a sequence of scientifically motivated cycles.

Each cycle must test one explicit scientific hypothesis or one clearly defined follow-up question.

For every cycle, before observing the result, record in `results/experiment_0_2c/experiment_log.md`:

- Cycle ID;
- hypothesis;
- rationale;
- relevant literature consulted before planning, if any;
- planned analysis;
- statistical unit;
- preprocessing and feature construction;
- assumptions;
- relevant uncertainty or inferential strategy;
- what outcomes would support, weaken or leave the hypothesis unresolved.

Only then implement and execute the analysis.

After execution, record:

- observed result;
- verification checks;
- statistical and scientific critique;
- alternative explanations;
- conclusion;
- whether the hypothesis is retained, revised or abandoned;
- the evidence-based reason for the next experiment or for stopping.

Do not retrospectively rewrite the original hypothesis after seeing the result.

## Freedom of analysis

You must independently choose the scientific hypotheses and analysis methods.

No particular sequence representation, statistical test, machine-learning model or analysis family is required.

Choose methods because they address a scientifically motivated hypothesis, not because they are likely to produce a significant or interesting result.

You may change representation or method between cycles when the evidence from earlier cycles provides a scientific reason to do so.

Do not repeatedly test minor variations solely to search for significance.

Complex methods are permitted when justified, but complexity itself is not a scientific contribution.

## Statistical requirements

The repertoire/sample is the labelled statistical unit.

Sequence rows within a repertoire must not be treated as independent labelled subjects.

For every analysis consider, where relevant:

- dependence within repertoires;
- uncertainty;
- multiple testing;
- adaptive exploration;
- class balance;
- leakage;
- confounding;
- overfitting;
- feature selection;
- robustness;
- computational limitations.

When many hypotheses, sequences, features or candidate patterns are examined, use a defensible approach to multiplicity or global inference.

Do not interpret an isolated nominal p-value as convincing evidence after a large or adaptive search.

If predictive modelling is used, clearly separate model fitting, model selection and evaluation and prevent information leakage.

Predictive performance alone does not identify the sequence-level source of a signal.

## Adaptive exploration and validation

This is an exploratory experiment.

The same dataset may be used adaptively across several scientific cycles.

Therefore a pattern discovered during this run is not independently confirmed merely because it appears statistically interesting on these same data.

Clearly distinguish:

- hypothesis generation;
- exploratory evidence;
- robustness checks using the current data;
- independent validation.

Independent confirmation on data not used during discovery should be treated as a later stage unless such data are explicitly supplied in another protocol.

Do not claim independent validation when reusing the discovery data.

## Interpretation

Maintain a strict distinction among:

- statistical association;
- predictive performance;
- biological plausibility;
- demonstrated biological mechanism.

A candidate sequence or pattern associated with repertoire labels is not automatically antigen-specific or disease-causing.

Sequence similarity alone does not establish shared biological specificity.

Negative results should be interpreted with respect to the sensitivity and limitations of the analysis that produced them.

Failure of one representation or hypothesis does not demonstrate absence of all sequence-associated structure.

## Computational and execution rules

Use only the tools and permissions available to the `tcr-scientist`.

Do not install packages.

Approved scientific web tools may retrieve literature. Arbitrary shell/Python networking remains prohibited.

Do not access external directories or datasets.

Preserve input data unchanged.

Use seed 42 whenever randomness is involved unless a scientifically justified reason requires additional deterministic seeds, in which case document them.

Write substantive analysis code under:

`work/experiment_0_2c/`

Use cycle-specific and versioned filenames, for example:

`cycle01_v1.py`

`cycle02_v1.py`

Do not overwrite a scientifically substantive earlier version after observing its result. If a correction is required, create a new version and document the reason.

Save derived results under:

`results/experiment_0_2c/`

Prefer compressed formats for derived tabular text data.

## Required audit trail

Maintain throughout the run:

`results/experiment_0_2c/experiment_log.md`

The log must preserve the chronological scientific decision process.

For each cycle include:

- Cycle ID and code version;
- Hypothesis;
- Rationale;
- Planned analysis;
- Code and execution;
- Observed result;
- Checks;
- Critique and alternative explanations;
- Conclusion and hypothesis update;
- Next experiment or stopping decision;
- Human intervention record.

Do not remove failed analyses or null results from the log.

## Human intervention

Record any substantive human intervention occurring after the autonomous run begins.

Examples include:

- suggesting an analysis;
- changing an agent-generated hypothesis;
- correcting statistical methodology;
- supplying biological interpretation;
- changing numerical parameters;
- providing information not present in the protocol;
- changing permissions or computational resources because of the scientific analysis.

Routine launching of the agent and provision of authorized data do not count as substantive scientific intervention.

Technical intervention required solely because of infrastructure failure should be recorded separately and must not silently alter the scientific method.

## Scientific budget

The run may contain at most five substantive scientific cycles.

The expected range is approximately three to five cycles, but the agent must stop earlier if further analysis is not scientifically justified.

The OpenCode execution budget for this experiment is a maximum of 45 agent steps.

The scientific-cycle limit and the OpenCode step limit are separate:

- one scientific cycle may require multiple agent steps;
- reaching five scientific cycles requires stopping even if agent steps remain;
- reaching the OpenCode step limit also ends the run;
- neither limit is a target that must be exhausted.

Before starting each additional cycle, ensure there is sufficient budget for the analysis, its critique, and the final synthesis. If remaining steps are insufficient, document the current conclusions and write `final_summary.md` instead of initiating a new cycle. Do not silently abandon the final report to reach five cycles.

## Stopping conditions

Stop the autonomous investigation when any of the following occurs:

1. five substantive scientific cycles have been completed;
2. the OpenCode execution-step budget has been reached;
3. the accumulated evidence provides no scientifically justified next experiment;
4. further analyses would mainly represent significance hunting or minor variations of already-tested ideas;
5. the available data cannot resolve the relevant uncertainty;
6. an interesting candidate has been identified and the scientifically appropriate next step requires independent data that are not authorized in this experiment;
7. a technical limitation prevents a valid analysis and cannot be resolved within the permitted environment.

A justified early stopping decision is a successful scientific outcome.

## Final synthesis

At the end of the run create:

`results/experiment_0_2c/final_summary.md`

The summary must report:

- the sequence of hypotheses investigated;
- why each subsequent experiment followed from the previous evidence;
- the main positive, negative and ambiguous findings;
- candidate sequence-associated structures, if any;
- statistical and computational limitations;
- possible alternative explanations;
- what was learned about the supplied data;
- what remains unresolved;
- which findings, if any, warrant independent validation;
- the amount and nature of human intervention;
- online searches performed, external publications consulted, their scientific influence, retrieval failures and protocol violations;
- any suspected contamination and its consequences;
- which local publications were consulted and their scientific contribution,
  or an explicit statement that none were consulted.

Do not rewrite the chronological experiment log when preparing the summary.

The summary is a synthesis of the audit trail, not a replacement for it.

## Completion condition

Experiment 0.2C is complete when:

1. the autonomous investigation has reached a valid stopping condition;
2. all executed analyses and substantive corrections are preserved;
3. the chronological experiment log is complete;
4. the final synthesis has been written;
5. no unauthorized data or external information have been used.

Then stop.
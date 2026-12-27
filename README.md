# Autonomous AI Agents for TCR Research

This research project develops and evaluates an autonomous AI
framework for investigating disease-associated patterns in T-cell
receptor (TCR) repertoires.

The framework evolved from a single scientific agent into a
multi-agent system with dedicated Coordinator, Biology, Statistics
and Reviewer roles. It supports iterative scientific investigation,
code execution, critical review, methodological correction and
checkpoint-based recovery.

The focus is on scientific autonomy, statistical validity,
traceability and responsible interpretation of results, rather
than predictive performance alone.

## Research context

- Institution: Technical University of Denmark (DTU)
- Project: Autonomous AI Agents for Disease-Signature Discovery
  in T-cell Repertoires
- Supervisor: Leon Eyrich Jessen
- Special Course: 5 ECTS
- Period: September-December 2026
- Dataset source: AIRR-ML-25

The original research idea and project design were
conceived by Leon Eyrich Jessen (DTU, ImmunomicsLab).

The framework was developed, implemented and
experimentally evaluated by Francesco Caridi
under his supervision.

The project investigates whether AI agents can autonomously
formulate scientific hypotheses, design and execute analyses,
critically evaluate evidence and identify scientifically
justified next steps.

## Framework architecture

The final implementation uses Claude Code with four specialized
agent roles:

| Agent | Responsibility |
|---|---|
| Coordinator | Scientific planning, delegation, prioritization and synthesis |
| Biology | Biological reasoning, hypothesis development and literature retrieval |
| Statistics | Experimental design, Python implementation, statistical analysis and validation checks |
| Reviewer | Read-only critical assessment of methods, code, evidence and scientific claims |

The researcher defines the scientific objective, protocol,
available resources and operational constraints. The agents
retain autonomy over methodological choices within those
boundaries.

## Scientific investigation workflow

1. Formulate scientifically motivated hypotheses.
2. Select informative and computationally feasible analyses.
3. Record the analysis design and decision criteria.
4. Implement and execute the analysis.
5. Critically review methods, results and interpretations.
6. Correct material problems where feasible.
7. Refine the investigation or stop with a justified conclusion.

Scientific plans are documented before execution where required
by the protocol. Deviations, incomplete analyses and unresolved
limitations must be explicitly reported.

## Technical implementation

- OpenCode for the original single-agent and early multi-agent
  implementations.
- Claude Code for the later multi-agent investigations.
- Python for scientific computation, using NumPy, SciPy and
  scikit-learn.
- WSL and Bubblewrap for the final execution environment.
- Docker sidecar services for controlled provider connectivity
  and literature retrieval.
- Europe PMC through a dedicated MCP literature interface.
- Role-specific tool configurations and sandbox restrictions.
- Host-side structured event capture and process monitoring.
- SHA256 manifests and verified checkpoint restoration.
- Persistent, Markdown-based shared scientific memory.

These controls support constrained execution and traceability.
They do not constitute a formal security or reproducibility
guarantee.

## Experimental development

| Stage | Main purpose |
|---|---|
| Manual pilot | Establish initial scientific analyses |
| Experiment 0.1 | Autonomous reproduction of a prescribed analysis |
| Experiments 0.2 | Exploratory single-agent scientific investigation |
| Multi-agent V0-V1 | Role specialization and critical review |
| Multi-agent V2 | Extended scientific autonomy and computational feasibility |
| Multi-agent V3 | Evaluation on a fixed repertoire benchmark |
| V3 DS8 | Investigation on a complete real-world T1D dataset |
| V4 DS8 | Broad exploration followed by selective refinement |
| V4 DS8 K-mer Guided | Human-guided scientific direction with autonomous methodology and shared scientific memory |

The experiments represent successive prototype development
stages. They are not controlled comparisons at identical
model, dataset and resource configurations.

## Scientific findings

The final investigations used Dataset 8 of AIRR-ML-25,
containing 908 TCR repertoires:

- 298 type 1 diabetes (T1D) repertoires.
- 610 label-negative repertoires.

The agents investigated global repertoire characteristics,
exact sequence sharing, sequence-similarity families,
amino-acid composition and k-mer representations.

In the final k-mer-guided investigation, central 3-mer
composition improved internal T1D classification beyond
age, sex and repertoire depth by approximately 0.039 AUC.

Most of this incremental predictive information overlapped
with HLA-associated repertoire structure. No convincing
additional predictive contribution was established beyond
richer HLA representations.

No disease-specific sequence signature was independently
validated.

All scientific results must be interpreted in the context
of adaptive exploration, dataset-specific confounding,
unresolved family dependence and the absence of an
independent validation cohort.

## Repository structure

| Directory | Purpose |
|---|---|
| [prompts/](prompts/README.md) | Agent roles and investigation prompts |
| [protocols/](protocols/README.md) | Versioned scientific protocols |
| [framework/](framework/) | Active multi-agent framework and shared infrastructure |
| [background/](background/) | Biological background and scientific literature |
| [environment/](environment/) | Runtime environment definitions |
| [legacy/](legacy/README.md) | Historical experimental implementations |
| [tests/](tests/README.md) | Framework integration and offline tests |
| [scientific_results/](scientific_results/README.md) | Historical scientific investigation archive |
| [researcher_only/](researcher_only/) | Researcher-side evaluation and audit documents |
| [docs/](docs/) | Technical and scientific documentation |
| [presentation/](presentation/) | Final Special Course presentations |

The prompt and protocol source files have been reorganized
without altering their original contents.

The active framework is located under `framework/`.
Legacy launchers are retained separately. The original Special Course repository
snapshot is preserved by the Git tag `special-course-final`.

## Final framework configuration

The final experimental configuration is:

`v4_ds8_kmer_guided`

Key source files:

- [Final scientific protocol](protocols/multi_agent/multiagent_pilot_v4_ds8_kmer_guided.md)
- [Final investigation prompt](prompts/investigations/scientific_pilot_prompt_v4_ds8_kmer_guided.txt)
- [Agent role definitions](prompts/roles/)
- [Claude runtime adapter](framework/runtime/prepare_claude_runtime.py)
- [Runtime settings](framework/config/claude_runtime_settings.json)
- [Main scientific launcher](framework/runtime/run_scientific_pilot.sh)
- [Scientific staging](framework/runtime/stage_scientific_pilot.sh)
- [Checkpoint implementation](framework/checkpoint/ds8_checkpoint.py)

Final experimental framework commit: `4e7b64d`.

The configured scientific budget was five investigation
cycles and 35 cumulative specialist delegation attempts.

The configured model was Claude Opus 5.5 with xhigh effort.
Provider logs also contain another model attribution;
the exact attribution has not been fully reconciled.

## Execution

For installation, dataset preparation, offline checks and execution instructions, see the [Quickstart guide](docs/quickstart.md).

The final launcher is:

```bash
framework/runtime/run_scientific_pilot.sh
```

Supported execution modes:

- `--check`: offline staging and configuration checks.
- `--run`: start a new scientific investigation.
- `--resume`: continue a compatible checkpointed investigation.

Both `--run` and `--resume` invoke the model and may consume
provider quota.

Dataset 8 configurations require `TCR_DS8_INPUT` to point
to the original dataset directory.

The final runtime also requires the dedicated scientific
Python environment, Claude Code, Bubblewrap, Docker and
the associated local runtime dependencies.

This repository is a research prototype, not a fully
portable one-command installation. Local environment
configuration and dataset preparation are required.

## Research data and experimental artifacts

Raw datasets are excluded from Git and mounted read-only
during scientific execution.

Generated analysis scripts and scientific outputs are stored
in local run-specific directories:

```text
experiment_v0_1/multiagent_v0/work/runs/
experiment_v0_1/multiagent_v0/results/runs/
```

Host-side audit artifacts are stored separately, by default in:

```text
~/tcr_opencode_audit/
```

These directories contain the evidence required for detailed
experimental reconstruction, including generated scripts,
numerical results, reviewer reports, runtime configurations,
event logs, provenance records and checkpoint manifests.

The repository does not contain every artifact required to
reproduce the historical experiments.

## Limitations

- No independently validated disease-specific signature.
- No controlled demonstration of multi-agent superiority.
- No isolated measurement of the benefit of shared memory.
- Reviewer assessments are primarily static inspections,
  not independent computational reproductions.
- Provider rate limits interrupted several investigations.
- Session recovery required researcher intervention.
- Dataset confounding and unknown family relationships
  limit statistical inference.

## Project status

The experimental phase was concluded on 12 December 2026.

The final k-mer-guided investigation completed five reviewed
scientific cycles, produced a final report and preserved
its final checkpoint.

The framework remains a research prototype for studying
autonomous scientific investigation and its limitations.

## Scientific results

The [scientific investigation archive](scientific_results/README.md)
contains selected original analysis scripts, notebooks,
scientific reports, reviewer reports and numerical results.

## Post-course validation

A researcher-led follow-up evaluated the frozen
38-member sequence family discovered autonomously
during V2 on the original reserved DS1 holdout.

The association was significant (8/40 positive carriers
versus 0/40 negative carriers; one-sided Fisher
p = 0.00265).

This provides an example of a scientifically useful
candidate generated by the framework, without establishing
biological disease specificity or general autonomous
discovery performance.

The validation and supplementary analyses are archived
in [researcher_only/post_course/](researcher_only/post_course/README.md).
They are distinct from the autonomous investigations
conducted during the Special Course.

## Final presentation

- Final Special Course presentation: [PDF](presentation/final_presentation.pdf) | [PowerPoint](presentation/final_presentation.pptx)
- Extended presentation with additional details on the HLA investigation: [PDF](presentation/final_presentation_hla_extended.pdf) | [PowerPoint](presentation/final_presentation_hla_extended.pptx)


## Run storage

Set `TCR_RUN_ROOT` to configure the directory containing
`work/runs/` and `results/runs/`.

For compatibility with existing local investigations, the
default remains `experiment_v0_1/multiagent_v0/`.

This setting changes storage paths, not the scientific
workspace paths visible to the agents.

Historical DS8 checkpoints remain subject to the original
framework-commit and dataset-integrity checks.

## Dataset attribution

The experiments use data from the AIRR-ML-25
community challenge, including training datasets
1 and 8.

Kanduri, C. (2026). AIRR-ML-25 Phase-1 datasets
[Data set]. NIRD RDA.
https://doi.org/10.11582/2026.x86nnbwt

The official dataset archive identifies its license
as Creative Commons Attribution 4.0 (CC BY 4.0):
https://creativecommons.org/licenses/by/4.0/

Competition source:
https://www.kaggle.com/competitions/adaptive-immune-profiling-challenge-2025

Challenge protocol:
https://doi.org/10.6084/m9.figshare.31680751

The archived experimental outputs include analyses,
selected features and results derived from these data.
Obtain the original datasets from their official sources.

## Public repository and reproducibility

This public edition preserves the development history
and original scientific outputs of the Special Course,
while excluding third-party publications and their
extracted full texts from Git history.

Historical commit identifiers have therefore changed.

The literature corpus must be obtained locally as
described in [the corpus documentation](background/literature_v1/README.md).

Original file hashes are retained for reproducibility.

The offline regression checks verify historical staging
equivalence when the exact original literature inputs
are supplied.

# TCR Agent-Facing Package

This directory structure defines the information intentionally made available
to the autonomous `tcr-scientist` agent.

## Stable scientific-agent configuration

Agent definition:

`.opencode/agents/tcr-scientist.md`

This file defines the agent's persistent scientific behavior, including:

- biological and inferential background;
- repertoire-level statistical reasoning;
- scientific-cycle structure;
- statistical validity requirements;
- interpretation rules;
- reproducibility requirements;
- experiment logging;
- stopping behavior;
- autonomous execution behavior.

It does not define the scientific task of a specific experimental run.

## Biological background

File:

`background/biological_background_v1.md`

This document provides the biological and immunological context
originally supplied during the manual-agent pilot.

It is authorized for both Experiment 0.1 and Experiment 0.2.

The agent must read the document in full before planning or
executing scientific analyses.

The document provides domain knowledge without prescribing
specific computational methods or revealing previous results.

## Experiment-specific protocols

Controlled reproduction:

`protocols/experiment_0_1.md`

Autonomous discovery:

`protocols/experiment_0_2.md`

Each protocol defines the scientific objective, authorized information,
data contract, experiment-specific constraints, computational budget and
stopping conditions for that run.

## Logging

Common logging structure:

`protocols/experiment_log_template.md`

The chronological experiment log produced during a run must preserve the
distinction between pre-result planning and post-result interpretation.

## Authorized input data

Experiment 0.1:

`data/experiment_0_1_input/`

Experiment 0.2:

`data/experiment_0_2_input/`

Only files intentionally placed in the corresponding authorized input
directory belong to the agent-facing dataset for that run.

Input data must be treated as read-only.

## Generated analysis files

Experiment 0.1:

`work/experiment_0_1/`

Experiment 0.2:

`work/experiment_0_2/`

## Generated scientific results

Experiment 0.1:

`results/experiment_0_1/`

Experiment 0.2:

`results/experiment_0_2/`

## Information intentionally excluded

The agent-facing package must not contain:

- previous manual-agent outputs;
- previous Cycle 1/2/3 implementations;
- hidden reference results;
- completed evaluation rubrics;
- researcher-only assessments;
- unauthorized data or annotations;
- V/J annotations;
- external datasets;
- competition solutions.

Researcher-only evaluation material is maintained outside the OpenCode
experiment workspace.

## Data-access status

AIRR-ML-25 `train_dataset_1` is a publicly available
Kaggle dataset.

### Experiment 0.1

The input files have been transferred to the local
OpenCode workspace:

`data/experiment_0_1_input/`

The directory is intended to contain:
- 100 compressed TCR repertoire files (`.tsv.gz`);
- `metadata.csv.gz`;
- 50 positive and 50 negative repertoires.

The original subset was verified on the DTU server.
A SHA-256 manifest is available for checking transfer
integrity. Local hash comparison remains pending.

### Experiment 0.2

The input directory `data/experiment_0_2_input/`
has not yet been populated.

### Data governance

Input data must remain read-only and excluded from Git.

Only explicitly authorized data may be used.

Compliance with applicable DTU research data management
requirements and authorization for remote LLM processing
must be confirmed before executing experiments with
the remote model.

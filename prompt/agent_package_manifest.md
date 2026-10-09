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

The experiment protocols and workspace structure may be prepared locally.

Real DTU project data must not be copied into the local agent-facing input
directories until an RDM-compliant method of access or transfer has been
established.

# Scientific protocols

This directory preserves the original experimental protocols.
It documents the scientific objectives, experimental conditions
and constraints supplied to the agents.

## Multi-agent protocols

| Version | Purpose | Protocol | Historical results |
|---|---|---|---|
| `v0` | Initial multi-agent pilot | [Protocol](multi_agent/multiagent_pilot_v0.md) | [Archive](../scientific_results/03_multiagent_v0_v1/v0/) |
| `v1` | Review and correction workflow | [Protocol](multi_agent/multiagent_pilot_v1.md) | [Archive](../scientific_results/03_multiagent_v0_v1/v1/) |
| `v2` | Extended DS1 investigation | [Protocol](multi_agent/multiagent_pilot_v2.md) | [Archive](../scientific_results/04_multiagent_v2_ds1/) |
| `v3` | DS1 fixed benchmark of 100 repertoires | [Protocol](multi_agent/multiagent_pilot_v3.md) | [Archive](../scientific_results/05_multiagent_v3_ds1/) |
| `v3_ds8` | Full clinical DS8 investigation | [Protocol](multi_agent/multiagent_pilot_v3_ds8.md) | [Archive](../scientific_results/06_multiagent_v3_ds8/) |
| `v4_ds8` | Broad exploration and selective refinement | [Protocol](multi_agent/multiagent_pilot_v4_ds8.md) | [Archive](../scientific_results/07_multiagent_v4_ds8/) |
| `v4_ds8_kmer_guided` | Final human-guided configuration | [Protocol](multi_agent/multiagent_pilot_v4_ds8_kmer_guided.md) | [Archive](../scientific_results/08_multiagent_v4_kmer_guided/) |

The [V1 design proposal](multi_agent/multiagent_pilot_v1_proposal.md)
is a separate historical planning document.

## Single-agent protocols

| Protocol | Experimental condition |
|---|---|
| [0.1](single_agent/experiment_0_1.md) | Prescribed analysis reproduction |
| [0.2](single_agent/experiment_0_2.md) | Exploratory scientific investigation |
| [0.2 web](single_agent/experiment_0_2_web.md) | Optional web retrieval |
| [0.2A](single_agent/experiment_0_2a_web.md) | Optional scientific web retrieval |
| [0.2B](single_agent/experiment_0_2b_no_web.md) | No external scientific web retrieval |
| [0.2C](single_agent/experiment_0_2c_local_plus_web.md) | Mandatory local literature and optional controlled web retrieval |
| [0.2D](single_agent/experiment_0_2d_local_literature.md) | Local literature condition |
| [0.2D2](single_agent/experiment_0_2d2_mandatory_literature.md) | Mandatory local literature condition |
| [Historical alternative](single_agent/experiment_0_2c_web_literature.md) | Preserved file with an inconsistent internal experiment title |

The 0.2C launcher uses `experiment_0_2c_local_plus_web.md`.
The alternative historical file is retained without correction
for provenance.

See the [single-agent results archive](../scientific_results/02_single_agent/) for executed runs.

## Templates

- [Experiment log template](templates/experiment_log_template.md)

## Protocol status and provenance

The original protocol contents have been preserved unchanged.
Historical status statements such as 'Proposed; not yet executed'
describe the original planning documents, not necessarily
the final execution status.

Consult the scientific archive and its SOURCE.md files for
evidence of execution, completion, deviations and limitations.

The existence of a protocol does not establish that it was
executed completely or without deviations.

## Continuing the research

The final configuration is `v4_ds8_kmer_guided`.
For a new investigation, define a new version of the protocol
and the corresponding investigation prompt.

Record dataset selection, scientific objectives, resource
budgets, statistical constraints, review requirements and
stopping criteria before execution.

Do not overwrite historical protocols.

See the [prompt index](../prompts/README.md) and
[experimental history](../docs/experiments.md).

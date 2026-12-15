# Agent prompts

This directory contains the original source instructions
used throughout the DTU Special Course.

## Agent roles

| Agent | Source definition |
|---|---|
| Single scientific agent | [tcr-scientist](roles/tcr-scientist.md) |
| Coordinator | [tcr-ma-coordinator](roles/tcr-ma-coordinator.md) |
| Biology | [tcr-ma-biology](roles/tcr-ma-biology.md) |
| Statistics | [tcr-ma-statistics](roles/tcr-ma-statistics.md) |
| Reviewer | [tcr-ma-reviewer](roles/tcr-ma-reviewer.md) |

## Scientific investigation prompts

| Version | Purpose | Prompt | Protocol |
|---|---|---|---|
| `v0` | Initial multi-agent pilot | [Prompt](investigations/scientific_pilot_prompt.txt) | [Protocol](../protocols/multi_agent/multiagent_pilot_v0.md) |
| `v1` | Review and correction workflow | [Prompt](investigations/scientific_pilot_prompt_v1.txt) | [Protocol](../protocols/multi_agent/multiagent_pilot_v1.md) |
| `v2` | Extended DS1 investigation | [Prompt](investigations/scientific_pilot_prompt_v2.txt) | [Protocol](../protocols/multi_agent/multiagent_pilot_v2.md) |
| `v3` | DS1 fixed benchmark of 100 repertoires | [Prompt](investigations/scientific_pilot_prompt_v3.txt) | [Protocol](../protocols/multi_agent/multiagent_pilot_v3.md) |
| `v3_ds8` | Full clinical DS8 investigation | [Prompt](investigations/scientific_pilot_prompt_v3_ds8.txt) | [Protocol](../protocols/multi_agent/multiagent_pilot_v3_ds8.md) |
| `v4_ds8` | Broad exploration and selective refinement | [Prompt](investigations/scientific_pilot_prompt_v4_ds8.txt) | [Protocol](../protocols/multi_agent/multiagent_pilot_v4_ds8.md) |
| `v4_ds8_kmer_guided` | Final human-guided configuration | [Prompt](investigations/scientific_pilot_prompt_v4_ds8_kmer_guided.txt) | [Protocol](../protocols/multi_agent/multiagent_pilot_v4_ds8_kmer_guided.md) |

## Single-agent documentation

- [Agent package manifest](single_agent/agent_package_manifest.md)

## Smoke-test prompts

- [Delegation](smoke_tests/delegation_prompt.txt)
- [Collaboration](smoke_tests/collaboration_prompt.txt)

These prompts are intended for technical integration tests,
not scientific discovery.

## Source prompts versus effective runtime instructions

The source definitions retain their original OpenCode format.
The Claude runtime adapter converts these definitions and adds
version-specific instructions.

See the [runtime adapter](../experiment_v0_1/multiagent_v0/infra/prepare_claude_runtime.py)
and [scientific launcher](../experiment_v0_1/multiagent_v0/infra/run_scientific_pilot.sh).

Some continuation instructions are generated or appended by
the launcher. Consequently, these source files do not
necessarily reproduce every instruction received during a run.

Historical effective prompts should be recovered from the
corresponding run-specific audit artifacts where available.

## Recommended starting point

For further development of the final Special Course framework,
start with `v4_ds8_kmer_guided` and its matching protocol.
Earlier versions are retained for experimental provenance.

New investigations should use explicitly versioned prompts
and protocols rather than silently modifying historical files.

See also the [protocol index](../protocols/README.md) and
[scientific archive](../scientific_results/README.md).

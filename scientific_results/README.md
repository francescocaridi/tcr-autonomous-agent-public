# Scientific investigations

This directory contains selected scientific artifacts from the
Autonomous AI Agents for Disease-Signature Discovery in T-cell
Repertoires project at DTU, September-December 2026.

## Investigation archive

| Investigation | Dataset | Main focus |
|---|---|---|
| [Manual pilot](01_manual_pilot/) | DS1 | GPT-assisted exploratory analysis |
| [Single-agent experiments](02_single_agent/) | DS1 | Autonomous analysis and methodological limitations |
| [Multi-agent V0/V1](03_multiagent_v0_v1/) | DS1 | Specialist collaboration and scientific review |
| [Multi-agent V2](04_multiagent_v2_ds1/) | DS1 | Sequence-similarity families |
| [Multi-agent V3](05_multiagent_v3_ds1/) | DS1 | Fixed-benchmark scientific investigation |
| [Multi-agent V3 DS8](06_multiagent_v3_ds8/) | DS8 | Depth-first exploration; incomplete final review |
| [Multi-agent V4 DS8](07_multiagent_v4_ds8/) | DS8 | Broad scientific exploration and selective refinement |
| [Guided V4 DS8](08_multiagent_v4_kmer_guided/) | DS8 | K-mer representations and HLA-related structure |

## Directory structure

- `analysis/`: selected original scientific scripts, notebooks
  and working documents.
- `outputs/`: scientific reports, numerical results, frozen
  analysis plans and available reviewer reports.
- `SOURCE.md`: provenance of the exported artifacts.

## Interpretation

These are historical research artifacts, not validated
production pipelines. Some analyses contain methodological
errors, incomplete tests or subsequently corrected results.

No disease signature was independently confirmed.

Large intermediate matrices, most runtime logs, raw datasets
and redundant continuation snapshots are excluded from this
archive. Re-execution may require reconstructing intermediate
files and adapting paths.

For framework architecture and experimental context, see
[architecture](../docs/architecture.md) and
[experiments](../docs/experiments.md).

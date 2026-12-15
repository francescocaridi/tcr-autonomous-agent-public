# Quickstart and environment setup

## Scope

This repository contains the research prototype developed
during the DTU Special Course on autonomous AI agents for
disease-signature discovery in T-cell repertoires.

The final experimental configuration is
`v4_ds8_kmer_guided`.

The handover preserves the original scientific configurations
while reorganizing the implementation and providing reusable
installation and validation tools.

## 1. Prerequisites

The original runtime was developed using Linux under WSL2
with Docker Desktop.

Required host components:

- Git, Bash and Python 3.
- Python 3.14.4 for the scientific virtual environment.
- Docker with a working engine.
- Bubblewrap and socat.
- GNU core utilities, including timeout, realpath and sha256sum.
- Claude Code installed at `$HOME/.local/bin/claude`.
- A valid local Claude configuration and provider access.

On Debian-based systems, the host system utilities can
typically be installed using:

    sudo apt install git bubblewrap socat ripgrep

Python 3.14.4 and Docker must be installed separately
using instructions appropriate for the host system.

The observed host Claude Code version during handover was
2.1.332. The multi-agent Dockerfile specifies version
2.1.329 for its separate container installation.

The launcher currently assumes a WSL-style host layout.
Native Linux and other operating systems have not been
independently validated.

## 2. Clone and configure the repository

Clone the private repository using an authorized account.

The original Special Course snapshot is preserved by the
Git tag `special-course-final`.

Run the following commands from the repository root.

Create the scientific Python environment:

    bash scripts/setup.sh python

If necessary, specify the Python interpreter explicitly:

    TCR_BOOTSTRAP_PYTHON=/usr/bin/python3.14 bash scripts/setup.sh python

The environment is created at:

    $HOME/tcr_science_v2_env

Existing environments are not overwritten or upgraded.

Build the runtime Docker images:

    bash scripts/setup.sh docker

This builds the original single-agent base image followed
by the multi-agent image.

Authenticate Claude Code locally using the supported
authentication procedure. Do not commit credentials.

Verify the environment:

    bash scripts/check_environment.sh

On WSL2, ensure Docker Desktop is running and WSL
integration is enabled for the relevant distribution.

The environment checker does not verify provider
authentication or live sandbox execution.

## 3. Prepare the scientific datasets

Raw datasets are not included in Git.

Obtain the original AIRR-ML-25 datasets separately.

### Dataset 8

Use the original Dataset 8 directory, containing metadata.csv
and the 908 repertoire TSV files.

Configure the dataset and storage locations:

    export TCR_DS8_INPUT="/absolute/path/to/train_dataset_8"
    export TCR_RUN_ROOT="$HOME/tcr_runs"
    export TCR_AUDIT_ROOT="$HOME/tcr_audit"
    export TCR_DS8_MANIFEST="$TCR_AUDIT_ROOT/dataset_manifests/train_dataset_8.sha256"

Generate the integrity manifest once:

    python3 scripts/create_ds8_manifest.py "$TCR_DS8_INPUT" "$TCR_DS8_MANIFEST"

The manifest contains 909 SHA256 entries, covering metadata
and all repertoire files.

The generator refuses to overwrite an existing manifest.

The manifest records the contents of the supplied dataset.
It does not independently establish its authenticity.

### Dataset 1

The historical DS1 configurations require prepared
repertoire subsets rather than the complete raw dataset.

The expected subsets are:

- v0, v1 and v3: 100 repertoires, 50 positive and 50 negative.
- v2: 320 discovery repertoires, 160 positive and 160 negative.

Configure their locations using:

    export TCR_DS1_BENCHMARK_INPUT="/absolute/path/to/benchmark_100"
    export TCR_DS1_DISCOVERY_INPUT="/absolute/path/to/discovery_320"

The prepared subsets require metadata.csv.gz containing
repertoire_id, filename and label_positive.

The historical holdout must remain excluded from development
and scientific staging.

These instructions describe the required input format.
They do not reconstruct the exact historical DS1 splits.

## 4. Run offline validation

Execute the infrastructure regression tests:

    python3 tests/offline/test_handover.py
    python3 tests/offline/test_checkpoint.py

These require no scientific datasets or model calls.

Validate the scientific staging and Dataset 8 input:

    bash scripts/run.sh --check v4_ds8_kmer_guided

This checks metadata, repertoire headers, staging and
manifest availability.

Full verification of the repertoire contents against the
manifest is performed before a live DS8 investigation.

Offline checks do not start Docker containers or call models.

## 5. Start an investigation

Only after completing environment and dataset preparation:

    bash scripts/run.sh --run v4_ds8_kmer_guided

This invokes Claude Code and may consume provider quota.

The default configured wall-clock limit for the final
configuration is 10800 seconds.

An alternative timeout can be specified through
TCR_MA_MAX_RUNTIME_SECONDS.

A wall-clock timeout is not a hard token or request cap.

The DS8 launcher requires tracked framework changes to be
committed before execution.

## 6. Resume a compatible investigation

The DS8 continuation interface is:

    bash scripts/run.sh --resume VERSION INVESTIGATION_ID PARENT_RUN_ID CHECKPOINT_SHA256

Use the recorded investigation ID, parent run ID and
checkpoint hash from the audit artifacts.

The checkpoint mechanism verifies the framework commit,
dataset manifest and inherited artifact integrity.

A resumed investigation is a continuation of the original
investigation, not an independent replication.

Historical checkpoints are not automatically compatible
with the reorganized framework.

## 7. Locate outputs

With TCR_RUN_ROOT configured:

    $TCR_RUN_ROOT/work/runs/<run_id>/
    $TCR_RUN_ROOT/results/runs/<run_id>/

Audit artifacts are stored in:

    $TCR_AUDIT_ROOT/<run_id>/

Preserve the audit directory together with the generated
analysis code, scientific results and checkpoint artifacts.

If TCR_RUN_ROOT is unset, the launcher retains the original
local run storage location for compatibility.

## 8. Develop the framework

- `prompts/`: agent roles and investigation instructions.
- `protocols/`: scientific objectives and constraints.
- `framework/runtime/`: staging and execution.
- `framework/config/`: runtime configuration and permissions.
- `framework/checkpoint/`: investigation recovery.
- `framework/tools/`: shared provider and literature tools.
- `tests/`: offline regression tests and historical smoke tests.

For new scientific configurations, preserve historical
versions and introduce separately identified configurations.

The historical staging regression test is intended to
detect unintended changes during handover. It does not
prohibit intentional future scientific development.

## 9. Validation status and limitations

Verified during handover:

- Byte-identical historical scientific staging.
- Byte-identical generated Claude configurations.
- Synthetic audit capture.
- Dataset manifest generation and integrity checks.
- Synthetic checkpoint creation and restoration.
- Rejection of incompatible or altered checkpoints.
- Offline launcher validation on the original Dataset 8.

Not independently verified after reorganization:

- Installation from scratch on a different computer.
- Fresh reconstruction of the runtime Docker images.
- Live Claude authentication and model execution.
- Complete end-to-end sandbox and provider integration.
- Full execution of the relocated legacy launchers.

The project remains a research prototype. Infrastructure
checks do not establish scientific validity or independent
validation of disease signatures.

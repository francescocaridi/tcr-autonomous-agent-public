# Framework tests

## Smoke tests

The `smoke/` directory contains the historical delegation,
collaboration and reviewer-permission integration tests.

The `stage_*.sh` scripts prepare test workspaces offline.
The `run_*.sh` scripts may invoke external models and require
the corresponding historical runtime environment.

Smoke-test staging was verified after repository relocation.
Live model integration has not been revalidated.

Offline regression tests are maintained separately.


## Offline regression tests

From the repository root, execute:

    python3 tests/offline/test_handover.py
    python3 tests/offline/test_checkpoint.py

The handover regression test checks shell syntax,
historical staging equivalence, generated Claude
configurations and dataset manifest integrity.

The checkpoint test checks creation, restoration,
artifact preservation and continuation provenance
using synthetic files and custom run storage.

It also verifies rejection of incompatible framework
commits, different datasets, incorrect checkpoint
hashes, modified artifacts and non-empty destinations.

No real datasets, Docker containers, provider credentials
or model calls are required.

The handover regression requires the original Special
Course Git commit to be available locally.

Historical staging equivalence is a handover regression
criterion, not a requirement for future scientific
framework development.

These tests do not establish end-to-end live integration.

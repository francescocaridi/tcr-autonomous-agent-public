# Phase 4D — Docker Isolation and Integrity Audit

- **Project:** TCR Autonomous Scientific Agent (OpenCode)
- **Audit date:** 2026-10-26
- **Status:** Diagnostic checks completed; production readiness not yet established
- **Scope:** `experiment_v0_1`, diagnostic launcher `infra/run_agent.sh`

## 1. Purpose and Scope

This document records the Docker isolation, configuration protection, session separation, and data integrity checks performed during Phase 4D.

The objective was to verify the technical foundations of an isolated execution environment before initiating autonomous scientific experiments.

The audit distinguishes:

- Controls successfully tested.
- Observed technical limitations.
- Security properties not yet demonstrated.
- Requirements to be satisfied before autonomous experimental runs.

**No autonomous TCR analysis or model inference was performed during Phase 4D.**

## 2. Execution Environment

The following environment was used for diagnostic testing:

| Component | Configuration |
|---|---|
| Docker image | `tcr-opencode:2.0.18` |
| OpenCode | 2.0.18 |
| Python | 3.11.17 |
| NumPy | 2.2.6 |
| pandas | 2.2.3 |
| SciPy | 1.15.3 |
| Agent | `tcr-scientist` |
| Dataset | AIRR-ML-25 dataset 1, verified 50-positive/50-negative subset |
| Launcher | `experiment_v0_1/infra/run_agent.sh` |

The diagnostic containers used restrictions including:

- Non-root user (`1000:1000`).
- Read-only container root filesystem.
- Dropped Linux capabilities.
- `no-new-privileges`.
- Restricted memory and process limits.
- Temporary writable filesystems.
- Explicit bind mounts for authorized inputs and per-run outputs.
- Disabled network access (`--network none`).

The launcher prepared three experimental configurations:

| Condition | Shell permission | Web permissions | OpenCode steps |
|---|---|---|---|
| Experiment 0.1 | Allow | Allow | 80 |
| Experiment 0.2A | Allow | Allow | 30 |
| Experiment 0.2B | Allow | Deny | 30 |

These were **declared permissions**, not yet validated through autonomous agent execution. All diagnostic containers had networking disabled.

## 3. Phase 4D.1 — Filesystem Isolation

### Objective

Verify that the container can access authorized scientific materials while preventing access to selected restricted filesystem locations.

### Tests Performed

The following conditions were checked:

1. Authorized protocol, biological background, dataset metadata, and agent definition were readable.
2. The staged protocol, input metadata, and agent definition were not writable through their read-only mounts.
3. An explicit attempt to append text to the staged protocol failed.
4. Restricted paths were absent from the container:
   - `/workspace/researcher_only`
   - `/workspace/.git`
   - `/workspace/work/runs`
   - `/workspace/results/runs`
   - `/var/run/docker.sock`
5. The designated work and results directories supported file creation.

### Observed Results

The launcher reported:

- `Authorized file access: OK`
- `Filesystem restrictions: OK`
- `Mounts and basic permissions: OK`
- `Restricted paths: OK`

### Conclusion

**Status: Passed for the tested filesystem boundaries.**

The tests confirmed that the specified restricted paths were unavailable and that selected protected files could not be modified.

These checks do not constitute an exhaustive security assessment of all filesystem or container escape mechanisms.

## 4. Phase 4D.2 — Run and Session Isolation

### Objective

Verify that separate diagnostic runs use independent workspaces and that OpenCode sessions are not automatically shared between fresh containers.

### Test A — Independent Output Directories

Two consecutive diagnostic runs were launched using the Experiment 0.1 configuration.

The corresponding work and results directories were inspected.

**Observed results:**

- `Separate work directories: OK`
- `Separate results directories: OK`
- `Output persistence after container removal: OK`

The launcher generated distinct directories, and the diagnostic `mount_check` files remained available on WSL after container removal.

### Test B — Cross-Run File Isolation

Synthetic marker files were created in the work and results directories of run A.

A separate container was then started using only the work and results mounts associated with run B.

**Observed results:**

- `Own-run files accessible: OK`
- `Previous-run files inaccessible: OK`
- `Cross-run filesystem isolation: OK`

### Test C — OpenCode Session Isolation

A diagnostic OpenCode session was created in container A using the explicit project location `/workspace`.

The session was successfully retrieved within the same container.

**Observed result:**

- `Session found in container A: True`

A fresh container B was then started with a separate temporary home and no shared OpenCode session storage.

**Observed results:**

- `Sessions visible in container B: 0`
- `Fresh container session isolation: OK`

### Conclusion

**Status: Passed for the diagnostic configurations tested.**

The tests support separation of run-specific files and OpenCode session state across fresh containers.

The same properties must be reverified after implementing model authentication, persistent logging, and the final execution launcher.

## 5. Phase 4D.3 — Agent Configuration Protection

### Objective

Ensure that the experiment-specific agent definition remains protected from unauthorized modification while preserving correct discovery by OpenCode.

### Test A — Read-Only Agent Definition

The initial launcher created an additional writable copy of `tcr-scientist.md` inside `/tmp/opencode-config/agents/`.

This duplicate was removed.

The staged agent definition remained available through the read-only project mount:

`/workspace/.opencode/agents/tcr-scientist.md`

OpenCode continued to recognize the agent through its project-scoped API.

**Observed results:**

- `Staged agent definition protection: OK`
- `Custom agent tcr-scientist recognized: OK`
- `Declared agent permissions: OK`

These checks succeeded for Experiment 0.1, Experiment 0.2A, and Experiment 0.2B.

### Test B — Alternative Configuration Override

A temporary JSON configuration was created to test whether an alternative `websearch: allow` rule could override the original agent-level restriction.

**Observed result:**

`Websearch permission rules: ['allow', 'deny']`

`Last matching effect: deny`

In this specific test, the agent-level denial remained the last applicable rule.

### Conclusion

**Status: Partially passed.**

The staged agent definition is protected through its read-only mount, and the tested JSON override did not supersede its websearch restriction.

However, the writable OpenCode configuration directory remains a potential attack surface.

The following properties have not yet been established:

- Prevention of arbitrary configuration substitution.
- Prevention of unauthorized changes through other configuration paths.
- Enforcement of permissions during actual agent tool execution.
- Prevention of agent switching or alternative tool-based bypasses.

For Experiment 0.2B, scientific web retrieval must also be restricted at the network level, including attempts through shell commands and Python.

## 6. Phase 4D.4 — Input and Output Integrity

### Objective

Verify that original scientific inputs remain unchanged and that modifications to generated outputs can be detected.

### Test A — Original Input Integrity

The existing SHA-256 manifest was used to verify the original dataset subset.

The verification covered:

- 100 repertoire files.
- One metadata file.

**Observed result:**

`Original input integrity: OK`

All 101 files matched their recorded checksums.

### Test B — Output Modification Detection

A synthetic output file was created and hashed.

Its contents were then intentionally modified, and the original checksum was checked again.

**Observed results:**

- `Output integrity verification: OK`
- `Output modification detected: OK`

The checksum mismatch was expected and demonstrated successful detection of the modification.

Temporary diagnostic files were removed after the test.

### Conclusion

**Status: Passed for the tested integrity checks.**

The original dataset subset remained unchanged during the diagnostic work.

SHA-256 checks successfully detected changes to a synthetic output.

However, checksums provide modification detection, not modification prevention.

The final execution framework must generate and preserve output manifests outside agent-writable directories.

## 7. Phase 4D.5 — Repository and Git Hygiene

### Objective

Ensure that diagnostic outputs are not accidentally included in version control and identify infrastructure changes requiring documentation.

### Git Status Inspection

The repository inspection identified:

- Modified `experiment_v0_1/infra/Dockerfile`.
- New `experiment_v0_1/infra/run_agent.sh`.
- Untracked `researcher_only/agent_subset_dataset1_50pos_50neg_seed42_provenance.md`.

These were the states observed during inspection; subsequent changes or commits have not been independently verified.

### Git Ignore Verification

The following directories were confirmed as ignored by Git:

- `experiment_v0_1/work/`
- `experiment_v0_1/results/`

The staging directory was also covered by the `.gitignore` pattern:

`**/staging`

### Conclusion

**Status: Git ignore checks passed.**

Diagnostic work and results directories are excluded from ordinary Git tracking.

The final infrastructure changes and audit documentation still require a deliberate review before committing.

## 8. Remaining Requirements Before Scientific Runs

Although Phase 4D diagnostic checks were successful, the environment is not yet ready for autonomous scientific experimentation.

The following work remains:

1. **Final execution launcher:** implement the actual invocation of `tcr-scientist` with the correct experiment-specific protocol, stopping conditions, and computational budget.
2. **Runtime permission enforcement:** verify actual allowed and denied tool operations, not only the permissions reported by OpenCode.
3. **Network controls:** configure provider access for every condition while distinguishing web-enabled and no-web scientific retrieval.
4. **Session and credential isolation:** ensure that authentication does not introduce shared OpenCode histories or unauthorized state across runs.
5. **Audit trail preservation:** retain model and software versions, image identifiers, configuration hashes, prompts, tool transcripts, scientific logs, and run outputs.
6. **Independent integrity records:** create output manifests and audit snapshots outside agent-writable directories.
7. **Autonomous smoke test:** validate actual agent execution on synthetic, non-sensitive inputs before initiating scientific experiments.

In particular, the network restrictions for Experiment 0.2B remain an essential unresolved requirement.

## 9. Diagnostic Artifact Cleanup

The diagnostic tests created temporary containers and persistent per-run work/results directories.

Cleanup should follow these principles:

- Keep original datasets and their checksum manifests.
- Keep source code, protocols, and research documentation.
- Keep this technical audit report.
- Remove only directories positively identified as synthetic diagnostic runs.
- Do not delete the complete `work/` or `results/` directory trees.
- Inspect diagnostic paths before deletion.
- Do not include synthetic diagnostic outputs in ordinary Git commits.

The launcher automatically removes its per-run staging directories after execution.

## 10. Final Assessment

**Phase 4D diagnostic assessment: provisionally passed, with outstanding runtime verification requirements.**

The tests provide evidence that:

- Authorized inputs and selected restricted filesystem paths are appropriately separated.
- Distinct diagnostic runs receive independent output directories.
- Previous-run files are inaccessible through the tested mounts.
- Fresh diagnostic containers do not inherit previously created OpenCode sessions.
- Staged agent definitions can be protected while remaining discoverable.
- Original scientific inputs remain unchanged.
- Output modifications can be detected using checksums.
- Diagnostic output directories are excluded from Git tracking.

**These findings do not establish complete security or production readiness.**

The next development stage must focus on runtime configuration hardening, authentication, networking, and actual autonomous agent execution.

No scientific conclusions about TCR sequence-associated disease signatures can be drawn from the Phase 4D diagnostic tests.

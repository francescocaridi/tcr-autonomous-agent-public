# TCR Agentic Research — Audit Trail Procedure

**Version:** 0.1 (design proposal)
**Date:** 2026-10-21
**Status:** Designed, not yet implemented or validated end-to-end
**Scope:** Experiment 0.1, Experiment 0.2, and subsequent agent runs

## 1. Purpose

Establish a reproducible and independently verifiable record of each autonomous scientific-agent run.

The audit trail must allow a researcher to reconstruct:

- The exact experimental configuration and authorized inputs.
- The scientific plan formulated before execution.
- The code and commands actually executed.
- The results observed by the agent.
- The agent's subsequent interpretation, critique, and decisions.
- Any human intervention or technical failure.

The audit trail records observable decisions and actions. It does not require access to private model reasoning.

## 2. Run initialization

Before starting a run, the researcher-controlled launcher should record:

- Unique run ID and experiment ID.
- Start timestamp.
- Git commit.
- OpenCode version, agent configuration, model and provider.
- SHA-256 hashes of the agent configuration and experiment protocol.
- Input dataset manifest and relevant checksums.
- Container image identifier and relevant software versions.
- Launcher version/hash and effective execution configuration.
- Authorized input, work, and results locations.

These values must describe the actual configuration used for that run.

Each run must start with fresh OpenCode session storage, configuration state, and an isolated workspace containing only authorized information.

## 3. Plan-before-result checkpoint

For every substantive scientific analysis cycle:

1. The agent formulates its hypothesis, rationale, planned analysis, assumptions, statistical unit, and interpretation criteria.
2. Before scientific analysis execution, a trusted component outside the agent's control preserves a snapshot of this plan.
3. The checkpoint receives a cycle ID, timestamp, and cryptographic hash.
4. The execution record references the corresponding checkpoint.

**Required invariant:** Scientific analysis execution must not proceed without a successfully registered pre-execution plan checkpoint.

Later corrections or revisions must be documented as new amendments or checkpoints, never by silently overwriting the preserved plan.

Initial technical inspection required to validate the input contract may be allowed before the first scientific checkpoint. Exploratory label-conditioned analyses must not be disguised as technical preflight checks.

**Implementation status:** Not implemented. The checkpoint mechanism and execution gate must be integrated with the future containerized architecture.

## 4. Code and execution record

For each substantive execution, preserve:

- Cycle ID and plan checkpoint identifier.
- Script path and exact executed script version/hash.
- Command and relevant parameters.
- Execution start/end timestamps.
- Exit status.
- Standard output and standard error, where applicable.
- Errors, retries, and substantive code revisions.

Execution failures must be recorded rather than silently discarded.

## 5. Results and scientific interpretation

After execution, the agent records:

- Observed results and output artifact paths.
- Relevant checks and quality-control findings.
- Statistical uncertainty and limitations.
- Critique and alternative explanations.
- Conclusion and hypothesis update.
- Next scientific analysis or stopping decision.

The chronological scientific log remains the primary human-readable account.

For Experiment 0.1, the prescribed analysis comprises one scientific cycle. For Experiment 0.2, each authorized scientific cycle requires its own checkpoint.

## 6. OpenCode session transcript

The complete OpenCode session transcript must be exported after each run, including failed or interrupted runs whenever recovery is possible.

The installed OpenCode CLI provides:

`opencode session export SESSION_ID`

The full original export should be preserved as a JSON artifact in a researcher-controlled archive, together with its SHA-256 hash and associated run ID.

A sanitized copy may be prepared separately when sharing requires redaction. The sanitized copy must not silently replace the original archive.

Export and archival must occur before ephemeral container/session state is destroyed.

**Implementation status:** CLI syntax verified; end-to-end export and archival not yet tested.

## 7. Archive and access separation

Researcher-only evaluation material, hidden references, prior-run outcomes, and the accumulated audit archive must remain inaccessible to the running agent.

The archive may contain the following artifacts:

- Run metadata manifest.
- Pre-execution plan checkpoints.
- Executed code and execution records.
- Scientific log and derived results.
- Full OpenCode transcript.
- Failure and human-intervention records.

Raw transcripts and scientific outputs should not be automatically committed to GitHub. Versioned documentation and procedures may be shared through the private repository, subject to project data-governance requirements.

## 8. Audit acceptance criteria

A run is fully auditable only when a reviewer can verify:

- Which configuration, data, and code were used.
- That each required plan checkpoint preceded the corresponding execution.
- Which commands and script versions actually ran.
- Which results were available before each subsequent scientific decision.
- Whether the session transcript and required artifacts are complete.
- Whether any human intervention or execution failure occurred.

Missing artifacts, checkpoint failures, or incomplete transcript recovery must be explicitly reported.

## 9. Pending implementation and validation

The following remain open:

- Integrate OpenCode into an isolated per-run container.
- Implement the researcher-controlled launcher and metadata capture.
- Implement the trusted pre-execution checkpoint and execution gate.
- Preserve execution evidence and transcript outside the agent's accessible workspace.
- Test transcript export with an actual session.
- Verify the audit trail using a disposable end-to-end run.
- Establish recovery behavior for failed or interrupted runs.

Until these checks are completed, this document describes the intended audit process, not a demonstrated enforcement mechanism.

## 10. Phase 4D — Container isolation verification

**Date:** 2026-10-26
**Status:** Diagnostic isolation checks completed; end-to-end audit enforcement pending.

The containerized OpenCode environment underwent preliminary
filesystem isolation, run separation, session isolation,
configuration protection, and input/output integrity checks.

The diagnostic tests confirmed:

- Restricted filesystem paths were unavailable through the tested mounts.
- Separate runs used independent work and results directories.
- Previous-run files were not accessible through the tested cross-run mounts.
- Fresh containers did not inherit previous OpenCode sessions.
- The staged agent definition remained read-only and discoverable.
- Original dataset checksums remained unchanged.
- Synthetic output modifications were detectable through SHA-256 verification.

These results do not demonstrate complete security or end-to-end
auditability.

The following requirements remain open:

- Runtime enforcement of OpenCode tool permissions.
- Controlled network access and model authentication.
- Trusted pre-execution scientific plan checkpoints.
- Independent preservation of execution transcripts and audit artifacts.
- Verification of the final autonomous execution launcher.

**Detailed evidence:** `researcher_only/phase_4d_isolation_audit.md`

The existing audit-trail acceptance criteria remain unchanged.

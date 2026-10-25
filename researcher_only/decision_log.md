## Update — 2026-10-25: Experimental design after Leon meeting and Dimitrios feedback

### Experimental conditions

The following working experimental plan has been established:

**Experiment 0.1 — Controlled Cycle 1 Reproduction**

- Preserve the complete prescribed Cycle 1 methodology.
- Use the original 100-repertoire subset (50 positive, 50 negative; selection seed 42).
- Scientific Internet access is available but optional.
- The agent must independently implement and execute the prescribed analysis.
- Previous implementations, results and hidden evaluation materials remain inaccessible.
- External scientific consultations must be documented.

**Experiment 0.2A — Autonomous Discovery, Web-Enabled**

- Use the same initial 100-repertoire subset.
- Allow scientific web retrieval, subject to the protocol's safeguards.
- Let the agent autonomously formulate hypotheses, choose analyses, execute code, interpret evidence and iterate.
- Maximum five substantive scientific cycles.
- Planned maximum 30 OpenCode agent steps.
- Record external sources and their influence on scientific decisions.

**Experiment 0.2B — Autonomous Discovery, No Scientific Web Retrieval**

- Use the same dataset and scientific objective as Experiment 0.2A.
- Disable external scientific retrieval, while retaining the network access required to communicate with the remote model provider.
- Keep the model, biological background, scientific instructions, computational budget and execution environment comparable to Experiment 0.2A.
- Maximum five substantive scientific cycles and planned maximum 30 agent steps.

The comparison between 0.2A and 0.2B will initially be exploratory. A single run per condition is insufficient to establish a robust causal effect of web access.

### Scientific rationale

Experiment 0.1 evaluates execution correctness against the prescribed manual-agent Cycle 1 analysis.

Experiment 0.2 evaluates autonomous scientific investigation.

The web-enabled condition is intended to study the possible contribution of external scientific knowledge. Web access was available during the historical manual-agent pilot, but its actual use has not yet been independently verified.

Following Dimitrios' feedback, benchmark contamination, prompt injection and reproducibility are recognized as important risks.

A shuffled-label negative control is a proposed subsequent experiment, not part of the initial three runs.

The project will not prioritize duplicating baseline analyses already being performed by other students in the broader DTU project, following Leon's reported recommendation.

### Scientific evaluation

- Preserve the existing researcher-only evaluation rubric (12 dimensions, maximum 36 points).
- Assess external-source provenance and possible benchmark contamination separately, without changing the original score.
- Distinguish exploratory findings from independent validation.
- Do not expose researcher-only evaluation materials to the agent.
- Original spiking ground truth is currently unavailable.

### Implementation status

The experimental protocols have been prepared for the three conditions.

The following are not yet verified end-to-end:

- OpenCode and Python running together in a fresh container.
- ChatGPT/OpenAI authentication inside the container.
- Effective network restrictions for web-enabled and no-retrieval conditions.
- Enforcement of the planned OpenCode step limits.
- External-source logging and independent audit capture.
- Full autonomous scientific execution.

The existing OpenCode configuration previously allowed 80 agent steps. This must be reconciled with the 30-step budget for Experiment 0.2 before execution.

### Pending decisions

- Final technical policy for Internet access and source logging.
- Verification of the exact model and execution environment.
- Independent validation and holdout strategy.
- Whether further scientific controls should be added.
- Formal scientific confirmation from Leon where required.

These are working experimental decisions, not a claim that Leon has formally approved every implementation detail.

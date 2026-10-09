# TCR Autonomous Scientific Agent

## Project overview

This repository contains the initial OpenCode framework developed to study T-cell receptor (TCR) repertoires using autonomous AI agents, with the goal of finding disease-associated signatures. Also, the objective is to evaluate whether an AI agent can formulate scientific hypotheses, implement analyses, interpret results, critique it and decide the next steps.

## Current implementation

The framework currently uses a single custom primary agent called `tcr-scientist`.

The agent is designed to:

- Formulate scientific hypotheses.
- Write and execute Python analyses.
- Inspect results and identify potential limitations.
- Critique its conclusions.
- Decide on following experiments or stop when appropriate.
- Document its scientific decisions and results.

The agent is configured with tool permissions restricting certain operations, including web access and subagent execution.

## Planned experiments

**Experiment 0.1 – Controlled reproduction**

Reproduce a predefined analysis from the manual-agent pilot without accessing the previous implementation or results.

**Experiment 0.2 – Autonomous discovery**

Allow the agent to independently select hypotheses and analytical methods, while respecting the given scientific constraints.

## Current status

- Custom scientific agent configured.
- Experimental protocols designed.
- Logging and evaluation procedures under preparation.

# External Sources Log — Experiment 0.2B

**Condition:** no external scientific web retrieval.

## Prohibition
This run was conducted under the protocol's no-web discovery condition. External
scientific retrieval was prohibited. The agent was not permitted to use `websearch`,
`webfetch`, a browser, `curl`, `wget`, Python networking libraries, or any other
shell/HTTP mechanism to search for or fetch literature, biological reference data,
benchmark descriptions, code, solutions, or any other online material.

## What was used
- `/workspace/protocols/experiment_0_2b_no_web.md`
- `/workspace/background/biological_background_v1.md` (read in full before hypothesising)
- the authorized input files under `/workspace/data/experiment_0_2_input/`
- locally installed Python packages (`pandas`, `numpy`, `scipy`) and files created during
  this run
- general knowledge already available to the model

The remote LLM provider connection used by the OpenCode agent is an infrastructure
exception for model inference only; it was not used for scientific browsing.

## Attempted or unexpected access
- **No web search, web fetch, browser navigation, `curl`, `wget`, or Python HTTP request
  was issued at any point.**
- No external databases, literature, benchmark pages, competition solutions, evaluation
  materials, or previous experiment outputs were accessed.
- No repertoire data, metadata, derived results, code, logs or prompts were uploaded to any
  external site or service.
- No unexpected exposure to external material was observed during execution.

## Limitations of this statement
This is an agent-authored statement of non-use. It is not independent proof that network
egress was technically prevented. The protocol correctly notes that denying the agent's
web tools alone would not block shell/Python HTTP access, and that the remote LLM
connection prevents a simple `--network none` configuration. No technical network-isolation
audit was performed or is claimed. All analysis used only the local authorized inputs and
standard local libraries; no external scientific material appears in any output.

## Contamination assessment
No evidence of external-source contamination. No external data, annotations or results were
incorporated into any hypothesis, analysis or conclusion. All numerical results derive from
the authorized repertoire files.

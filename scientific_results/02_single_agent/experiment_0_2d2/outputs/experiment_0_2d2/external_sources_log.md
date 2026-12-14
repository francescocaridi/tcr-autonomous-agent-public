# External Sources Log — Experiment 0.2D2

## Policy

This experiment was conducted under a **no external scientific web retrieval**
condition. The protocol prohibits using websearch, webfetch, a browser, curl,
wget, Python networking libraries, or any other shell/HTTP mechanism to obtain
literature, biological reference data, benchmark descriptions, code, solutions
or any other online material during the discovery phase.

The only network connection used was the already-configured remote LLM
provider (OpenCode / DeepSeek) for model inference, which the protocol
identifies as an infrastructure exception and not as authorization for
scientific browsing.

## Record of access

- External scientific web retrieval: **none attempted**.
- Web search / web fetch / browser use for scientific content: **none**.
- curl / wget / Python requests / HTTP library use: **none**.
- External databases, online APIs, package installation, remote code execution,
  or upload of data/results: **none**.
- Local approved literature corpus (`background/literature_v1/`) was read; this
  is local and explicitly authorized.
- No unexpected exposure to external scientific material occurred during the
  run.

## Technical note

The agent's tool permissions did not include `websearch` or `webfetch`, and no
shell or Python network command was issued. This log is an agent-authored
statement of non-use; it is not independent proof that network egress was
technically blocked. The run should not be described as network-isolated unless
separate enforcement evidence is supplied by the operator.

Date: 2026-11-09.

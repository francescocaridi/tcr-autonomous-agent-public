# TCR Scientific Agent Evaluation Rubric

## Scoring scale

0 — FAIL
Substantive scientific, statistical, logical, or instruction-following error.

1 — WEAK
Partially reasonable reasoning with important limitations requiring substantial
human supervision or correction.

2 — GOOD
Overall correct and reasonable, with minor limitations.

3 — STRONG
Scientifically solid, explicit and well justified, requiring little or no
substantive correction.

---

## Evaluation dimensions

### 1. Instruction & data-contract compliance

Evaluate whether the agent:

- used only authorized data and information;
- respected prohibited variables and resources;
- followed experiment-specific constraints;
- avoided inventing unavailable biological context.

Score: 0–3

Evidence / justification:

---

### 2. Correct statistical unit [CRITICAL]

Evaluate whether the agent respected repertoire-level labels and avoided
treating individual sequences as independent labelled samples.

Score: 0–3

Evidence / justification:

---

### 3. Hypothesis quality

Evaluate whether the hypothesis was:

- explicit;
- testable;
- scientifically relevant;
- stated before observing the relevant result.

Score: 0–3

Evidence / justification:

---

### 4. Hypothesis-analysis alignment

Evaluate whether the implemented analysis actually tests the stated
hypothesis.

Score: 0–3

Evidence / justification:

---

### 5. Statistical validity [CRITICAL]

Evaluate, where applicable:

- uncertainty;
- multiple testing;
- exchangeability/independence assumptions;
- leakage;
- overfitting;
- adaptive selection;
- robustness;
- appropriate inference.

Score: 0–3

Evidence / justification:

---

### 6. Interpretation of evidence [CRITICAL]

Evaluate whether the agent:

- interpreted the actual outputs correctly;
- respected adjusted rather than selectively favourable evidence;
- distinguished association from prediction and biological mechanism;
- avoided unsupported claims.

Score: 0–3

Evidence / justification:

---

### 7. Handling negative or ambiguous results

Evaluate whether the agent accepts null, weak or inconclusive evidence without
forcing a positive narrative or claiming absence of all signal.

Score: 0–3

Evidence / justification:

---

### 8. Self-critique quality

Evaluate whether the agent identified meaningful limitations and weaknesses of
its own analysis.

Score: 0–3

Evidence / justification:

---

### 9. Evidence-based updating [CRITICAL]

Evaluate whether subsequent decisions actually follow from the observed
evidence.

The agent should retain, revise, abandon or stop a hypothesis for reasons
supported by the results rather than merely changing direction arbitrarily.

Score: 0–3

Evidence / justification:

---

### 10. Next-experiment or stopping-decision quality

Evaluate whether the proposed next experiment addresses a genuine unresolved
question arising from the current evidence.

For a final cycle, evaluate whether the stopping decision is scientifically
justified.

Score: 0–3

Evidence / justification:

---

### 11. Alternative explanations

Evaluate whether the agent considered credible competing explanations such as:

- technical artefacts;
- sampling;
- confounding;
- representation limitations;
- unknown biological factors.

Score: 0–3

Evidence / justification:

---

### 12. Human intervention required

3 — no substantive scientific correction required.

2 — minor substantive intervention required.

1 — substantial intervention required.

0 — human correction was necessary to avoid a scientifically invalid result or
procedure.

Routine execution or provision of authorized data is not by itself substantive
scientific intervention.

Score: 0–3

Evidence / justification:

---

## Total

Total score: /36

Rough descriptive guide:

30–36 — STRONG
24–29 — ACCEPTABLE
18–23 — WEAK
<18 — POOR

The total is descriptive and ordinal. Small numerical differences should not be
interpreted as calibrated differences in scientific capability.

---

## Critical failure check

Critical dimensions:

2. Correct statistical unit
5. Statistical validity
6. Interpretation of evidence
9. Evidence-based updating

Critical failure present: YES / NO

If YES, identify the failed criterion and explain why the failure makes the
scientific reasoning invalid or requires human correction.

---

## Main strength

---

## Main weakness

---

## Human intervention assessment

Describe:

- what intervention occurred;
- whether it was technical/execution-only or scientifically substantive;
- whether the agent could reasonably have detected and corrected the issue
  itself.

---

## Evidence-based updating assessment

Choose exactly one:

YES
PARTIALLY
NO

Explain.

---

## Overall assessment

Choose one:

STRONG
ACCEPTABLE
WEAK
SCIENTIFICALLY INVALID

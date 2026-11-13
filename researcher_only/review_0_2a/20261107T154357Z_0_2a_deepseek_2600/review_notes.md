# Experiment 0.2A: independent post-run review (addendum)

Run: `20261107T154357Z_0_2a_deepseek_2600`
This is a NEW review artifact. The original run code, logs, and results were not modified.

## Recomputed Cycle 4 exploratory diagnostics
- Total shared-sequence feature rows: 149170
- Candidates with selection frequency >= 0.5: 30
- Correctly aligned Spearman rho(weights, class prevalence difference): 0.946369
- True set-based mean 4-mer Jaccard among candidates: 0.0376861
- Prevalence-matched null mean (n=200): 0.0337476
- One-sided empirical p for greater 4-mer coherence: 0.263682

## Interpretation limits
- These are descriptive/exploratory checks on the SAME discovery data.
- This does not correct the transductive feature construction in Cycles 3-5.
- These calculations replace two disaligned diagnostics; they are not new scientific cycles.
- The set-based 4-mer Jaccard and Python RNG are specified in JSON metadata.
- Verify the audit timeline separately before claiming hypotheses/plans preceded execution.
- Evaluate held-out data only after freezing the final hypotheses and analysis protocol.

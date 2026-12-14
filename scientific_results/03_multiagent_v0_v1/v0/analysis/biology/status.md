# Status — Biology/Literature Specialist

Date: 2026-11-16
State: **complete for hypothesis generation (cycle 1)**. No statistical analysis run; no
results inspected. No prior artifacts modified.

## Outputs (exact paths)

- `/workspace/results/biology/hypotheses.md` — 4 competing hypotheses, rationale, per-repertoire
  observables, falsifiable predictions, confounds, primary recommendation, interpretation limits.
- `/workspace/results/biology/literature_notes.md` — 3 queries (exact strings + date), hit
  accounting, full citation table with PMID/PMCID/DOI, per-claim traceability, limitations.

## One-line summary

Recommend **H1**: labelled groups differ in the relative frequency of a *sparse minority* of
short **junctional** CDR3β k-mers (k = 3–4), tested as a single out-of-fold score per
repertoire (n = 100) with a repertoire-level permutation null. H2 (global
length/charge/hydropathy shift) and H4 (depth/duplicate/preprocessing artefact) are
**pre-specified internal controls**, not optional extras; H3 (inter-repertoire similarity /
public component) is biologically attractive but the most artefact-prone and should not be
primary.

## Things the Coordinator / Statistics Specialist must know

1. **Do not pool sequence rows.** One scalar per repertoire, n = 100. Any sequence-level
   permutation or sequence-level label claim is invalid.
2. **Primary feature weighting must be over *unique* sequences** (each distinct
   `junction_aa` counted once), not rows, because repeated rows are not abundance
   (contract §4). Row-weighted features = declared sensitivity analysis only.
3. **Anchor k-mers are a V/J-usage proxy.** V/J annotations are absent, so k-mers spanning
   the conserved 5′ Cys and the 3′ J-encoded aromatic anchor conflate recombination with
   junctional diversity. Split features into *junctional* (trim invariant anchors) and
   *anchor/V-J-proxy* sets and report both. Ignoring this makes any motif uninterpretable
   even at the repertoire level. **This is the single most important interpretational
   constraint I can add.**
4. **Permutation null must re-run motif selection** inside each permutation; otherwise the
   null is anti-conservative and any "significance" is an artefact of selection.
5. **Depth is not equalized by 25,000 rows.** Compute depth proxies (unique-sequence count,
   duplicate fraction, k-mer richness/entropy) and report the primary association both
   adjusted and unadjusted. Do **not** treat adjustment as a way to discard a finding — a
   depth proxy can be downstream of real biology (expansion ↔ fewer uniques, more
   duplicates).
6. **Compute shape that fits the budget:** stream one file at a time and accumulate a
   100 × vocabulary count matrix (k = 4 ⇒ 160,000 features ⇒ ~64 MB as uint32). Do not
   materialize 2.5 M strings plus an expanded one-hot matrix (it will exceed 2 GiB).
7. **Effect sizes + CIs, and multiplicity control across k and feature sets.** `p < 0.05`
   alone is not reportable here.
8. **Wording:** "labelled repertoires differ in …", "exploratory", never
   "disease-specific", "biomarker", "antigen-specific", "validated". See §7 of
   `hypotheses.md` for the full prohibited-claim list.

## Literature constraint worth flagging

Two of three Europe PMC queries were low-yield (broad "diversity/confounder" wording pulled
microbiome noise). All usable evidence came from one query. Journal names for 3 of 5
citations are DOI-prefix inferences and are marked unverified. **No citation was
reconstructed from memory.** If deeper depth-bias methodology citations are wanted, a
title/abstract-restricted re-search must be authorised (`TITLE_ABS` fields), which would
exceed my current 3-query budget.

## Open scientific questions for cycle 2 (only if cycle 1 warrants)

- If H1 is null but H2 is non-null: is the global shift plausible as biology (HLA-linked
  selection) or is it a pipeline/length artefact? Test by length-conditional resampling.
- If H1 is non-null: quantify how much of the score is anchor vs junctional (§1), and test
  leave-one-repertoire-out stability of the motif set.
- If H3 is non-null: check for repertoire-pair near-duplication (possible same donor/batch),
  which the contract explicitly warns about.

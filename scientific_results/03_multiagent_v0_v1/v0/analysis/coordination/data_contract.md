# Verified Field-Level Data Contract (Coordinator)

Source of truth: `protocols/multiagent_pilot_v0.md` ("Verified pilot data contract").
Independent structural check by Coordinator: `data/experiment_0_2_input/` contains
100 `*.tsv.gz` repertoire files plus `metadata.csv.gz`; all present.

## Available (verified by protocol; to be re-confirmed at load time by Statistics)

| Element | Status | Notes |
|---|---|---|
| Repertoire identifier | AVAILABLE | `repertoire_id` (and/or `filename`) |
| Repertoire label | AVAILABLE | `label_positive`, binary, 50 positive / 50 negative |
| Sequence rows | AVAILABLE | `junction_aa`, amino-acid CDR3-like strings |
| Rows per repertoire | AVAILABLE | 25,000 each; 2,500,000 total |
| File format | AVAILABLE | gzip-compressed TSV |

## Explicitly NOT available (do not assume)

- V / J / D gene annotations
- Paired alpha chain or full heterodimer context
- Clone abundance / UMI / read counts (repeated rows are NOT abundance)
- HLA genotype
- Clinical covariates, age, sex, batch, tissue, timepoint
- Any independent validation cohort or held-out split
- The biological meaning of `label_positive` (unknown; must not be invented)

## Binding scientific constraints

1. The unit of independent observation is the **repertoire**, not the sequence.
   Sequence rows within a repertoire are not independent labelled samples.
2. Labels are repertoire-level. A sequence in a positive repertoire is not a
   "positive sequence".
3. Equal row counts (25,000) do NOT establish equal sampling depth or remove
   confounding.
4. Repeated identical sequence strings must NOT be treated as in-vivo clonal
   abundance.
5. Repertoire IDs must not be assumed to be distinct donors.
6. This subset was explored in historical runs: any finding is **exploratory**,
   not independently validated. Do not claim external validation.
7. No historical results/reviews and no reserved holdout may be used.

## Analysis implications (to be justified, not prescribed, by specialists)

- Any cross-validation / train-test split must be **grouped by repertoire**.
- Feature selection, vocabulary construction (e.g. k-mer sets), normalization,
  and hyperparameter tuning must be fit **inside** training folds only.
- Repertoire-level permutation tests (label shuffling at repertoire level) are
  the natural null for association; sequence-level permutation would be invalid.
- Effect sizes and uncertainty are required alongside any p-value.
- Multiplicity must be controlled if many features/endpoints are tested.
- Distinguish: (a) repertoire-level statistical association, (b) out-of-sample
  predictive usefulness, (c) identification of contributing sequences/features,
  (d) biological mechanism. Only (a)-(b) are directly establishable here.

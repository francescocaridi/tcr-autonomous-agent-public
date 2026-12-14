# Verified data contract brief (Coordinator, V4 DS8)

Source: /workspace/protocols/multiagent_pilot_v4_ds8.md (verified contract) plus
Coordinator spot inspection of metadata.csv header + 11 rows and the first 8 rows
of one repertoire file. Items marked [spot] were observed by the Coordinator on a
small sample only and must be verified dataset-wide before being relied upon.

## Input (read-only)
- /workspace/data/ds8/metadata.csv (uncompressed CSV)
- /workspace/data/ds8/<repertoire_id>.tsv (908 uncompressed TSV files)
- 93,636,523 repertoire rows in total. Junction AA unique within each repertoire.

## Repertoire fields (TSV header verified)
junction_aa, v_call, j_call, d_call, templates
- [spot] Chain: TCR beta only (Adaptive-style names TCRBVxx-yy, TCRBJxx-yy, TCRBDxx-yy).
  No alpha chain, no pairing.
- [spot] junction_aa includes conserved C ... F/W boundaries (e.g. CAAAGEDGYTF).
- [spot] v_call can be ambiguous, e.g. "TCRBV03-01/03-02".
- [spot] d_call contains "unknown" values.
- templates: integer; do NOT assume it is quantitative biological abundance
  without supporting evidence (protocol). Its distribution may be examined.

## Metadata fields (header verified)
repertoire_id, filename, label_positive, study_group_description, sex, age,
A, B, C, DPA1, DPB1, DQA1, DQB1, DRB1, DRB3, DRB4, DRB5
- label_positive: True (298) / False (610). This is the target.
- study_group_description: T1D 298 / CTRL 131 / FDR 433 / SDR 46.
  It reveals label status: MUST NOT be used as a predictive feature or target proxy.
  It MAY be used for descriptive/stratified sensitivity analyses of the
  heterogeneous negative class (e.g. T1D vs CTRL only) with explicit documentation.
- sex: e.g. F/M [spot]; check for missing/other values.
- age: decimal years [spot]; check missingness and distribution by label.
- HLA (11 loci): [spot] format "allele1;allele2" with 3-4 digit codes
  (e.g. DQB1 "602;302", DRB1 "1501;404"); tokens "NA" occur; code "9901"
  appears mainly in DRB3/DRB4/DRB5 (plausibly "gene absent" - NOT verified);
  some repertoires have ALL HLA fields empty. Do not silently impute, recode
  or discard ambiguous HLA values; document any interpretation.

## Not available (do not assume)
- Family identifiers / pedigree (FDR/SDR are relatives of T1D probands; donors
  in this dataset may be related to each other; independence is NOT established).
- Batch / sequencing run identifiers, collection dates, cell subset/tissue.
- Paired alpha chains, antigen specificity annotations, disease duration,
  autoantibody status, treatment, ancestry.
- Independent external validation cohort. No reserved holdout is to be used.

## Known validity risks to address (not method prescriptions)
- Class imbalance; heterogeneous negative class (CTRL, FDR, SDR).
- Age, sex, HLA, repertoire size / sequencing depth may differ by label.
- HLA is causally associated with T1D risk and shapes TCR repertoires;
  HLA-associated structure is a legitimate target but must be characterized,
  not silently treated as disease-specific or as nuisance.
- Possible familial relatedness (FDR/SDR with T1D probands) without IDs.
- Missing/ambiguous metadata.
- Leakage via study_group_description or any learned preprocessing/feature
  selection that sees evaluation labels.

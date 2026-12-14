# Biology hypotheses: sequence-level structure differentiating labelled TCRβ repertoires

Author: Biology/Literature Specialist
Date: 2026-11-16
Protocol: `protocols/multiagent_pilot_v0.md`; data contract: `work/coordination/data_contract.md`
Status: **exploratory**; subset previously explored; no independent cohort.

## 0. Scope and binding constraints

All hypotheses below are stated at the **repertoire** level. Each hypothesis defines:

- a per-repertoire observable `S_r` computed only from the 25,000 `junction_aa` rows of repertoire `r`;
- a **repertoire-level** association test (`S_r` vs `label_positive`, n = 100, 50/50);
- a falsifiable prediction and the main confound.

Constraints accepted without exception:

1. The unit of independent observation is the repertoire. Sequence rows inside a repertoire are **not** independent labelled observations.
2. No V/J/D annotations, no paired alpha chain, no abundance/UMI, no HLA, no covariates, no external cohort.
3. Repeated identical strings are **not** abundance. Therefore the default feature weighting is over **unique sequences** (each distinct `junction_aa` counted once, unweighted). Row-weighted features are a *sensitivity* analysis only, never the primary reading.
4. The biological meaning of `label_positive` is unknown and is not assumed anywhere below.
5. 25,000 rows per repertoire does **not** imply equal sampling depth.

---

## 1. A shared structural constraint that shapes all hypotheses (read first)

Because V and J annotations are unavailable, the CDR3β string is the only window on the
receptor, and that string is **not** purely junctional. The 5′ end is largely V-encoded
(typically initiating with Cys, e.g. `CASS…`) and the 3′ end is largely J-encoded
(e.g. `…EQYF`, `…NYGYTF`), with the true N/D-nucleotide junction in between.

Consequence for any k-mer or motif hypothesis: **k-mers overlapping the conserved
anchors are proxies for V/J usage, not for junctional diversity.** A "motif" that differs
between label groups may therefore be reporting a V-J recombination/usage difference
(biological, and itself HLA- and selection-linked) rather than a peptide-contacting
junction. This is not a defect to be hidden, but it must be separated in the analysis:

- **Junctional features** — k-mers drawn from the interior after trimming the invariant
  first Cys and terminal aromatic anchor (F/W).
- **Anchor/V-J-proxy features** — k-mers including the anchor positions, reported as a
  distinct axis and interpreted only as "V/J-usage-like", never as antigen contact.

Without this split, an "interesting motif" conclusion is not interpretable even at the
repertoire level.

---

## 2. Hypothesis H1 (PRIMARY) — sparse, distributed short-motif (k-mer) structure

### Statement

Labelled repertoire groups differ in the **relative frequency of a minority of short
junctional sub-sequences (k ≈ 3–4 amino acids)**, and the difference is **concentrated in
a small subset of motifs** rather than being a uniform global shift of amino-acid
composition.

### Biological rationale

- TCR–pMHC contact is mediated by short stretches of CDR3; a full CDR3 need not be
  identical for two receptors to converge on the same recognition problem. Antigen-driven
  convergence therefore produces **sub-sequence-level** sharing even where clonotype
  identity is not shared.
- This is directly documented for a repertoire-level disease label: Rawat et al. (2026,
  PMID 41686902, DOI 10.1126/sciadv.adx7448) identified **T1D-associated TCR subsequence
  motifs** in blood and found them enriched in an independent pancreatic lymph-node
  cohort — i.e. a label-associated signal recoverable at the motif, not clonotype, level.
- Public/super-public CDR3β sequences are a very small fraction of unique sequences but
  carry a disproportionate share of observation mass (Malca et al. 2026, PMID 42504034,
  DOI 10.1111/imr.70145: ≈0.014% of unique aa CDR3s are "super-public" yet carry 8.45% of
  observation mass). A label signal riding on such a component is naturally sparse and
  non-uniform.
- Position-specific single-amino-acid *and amino-acid-pair* distributions are a
  demonstrated basis for repertoire-level classification (HELP-TCR, Kalesnik et al. 2026,
  PMID 42644114, DOI 10.34133/csbj.0117), which is the same feature class as short k-mers
  with position information.

### Concrete repertoire-level observable

Per repertoire `r`: a normalized vector `f_r` over a fixed k-mer vocabulary (k = 3 and 4,
junctional and anchor features counted separately), computed on **unique sequences**;
`f_r` is length-normalized to relative frequency so that repertoire size cannot project
onto counts. The label association is a **single scalar per repertoire**: an out-of-fold
motif-set score, i.e. a signed aggregate of the motifs whose group difference was
estimated on *other* repertoires.

### Falsifiable prediction (support)

1. A motif set estimated on training repertoires produces held-out repertoire scores whose
   group separation is non-null (effect size with CI excluding no-effect, plus an AUC > 0.5
   with interval excluding 0.5), when the full motif-selection step is repeated inside a
   **repertoire-level label permutation** null.
2. **Sparsity diagnostic:** the score is dominated by a small minority of motifs. A
   concrete operational form: the top ~1% of motifs by absolute contribution account for a
   large majority of the score's variance, and a "uniform shift" model (a single global
   additive offset, e.g. only amino-acid composition or only length) does **not** reproduce
   the held-out separation.
3. The signal is *not* rescued by anchor/V-J-proxy features alone: the junctional-only
   feature set carries separable information (or, if it does not, this is reported as
   evidence that the difference is V/J-usage-like — an informative but weaker claim).

### Falsifier

Any of: (a) held-out separation is at the permutation null; (b) the sparse-motif score
adds nothing beyond length + amino-acid composition (i.e. H2 explains everything);
(c) separation is destroyed by depth-matching or by unique-sequence weighting (H4);
(d) the effect is carried entirely by anchor features (V/J proxy).

### Main confound / alternative

- **HLA background.** HLA alleles restrict the TCR repertoire and are strong, disease-
  correlated covariates (Rawat 2026 reports higher restriction in T1D risk-allele
  carriers). HLA-driven motif differences are *biological but not label-specific*.
  Unavailable here ⇒ cannot be separated; must be stated as an unremovable alternative.
- **V/J usage shift** masquerading as motif signal (see §1).
- **Sampling depth / duplicate structure** (see H4).
- **Multiplicity** across ~8,000 (k=3) to ~160,000 (k=4) candidate features; needs
  control, and permutation must include the selection step.

---

## 3. Hypothesis H2 — global compositional / physicochemical shift

### Statement

Groups differ in **bulk CDR3 properties** — length distribution, net charge, hydropathy,
aromatic content, and position-averaged amino-acid usage — rather than in sparse motifs.

### Biological rationale

CDR3 length and charge are under thymic selection and differ systematically with HLA and
with immune state; position-averaged composition is the axis on which HELP-TCR operates
(PMID 42644114). A global shift is the *cheapest* explanation of any group difference and
therefore must be modelled explicitly, both as a hypothesis and as a competing explanation
for H1.

### Observable

Per repertoire: mean and SD of CDR3 length, mean GRAVY/hydropathy, net charge at pH 7,
fraction of aromatic residues, positional amino-acid frequency vector; summarized as a
low-dimensional score (e.g. first principal components) per repertoire.

### Prediction / falsifier

- Support: ≥1 summary differs with an effect size beyond a repertoire-level permutation
  null **and** survives downsampling every repertoire to a common number of unique
  sequences.
- Falsify: no difference beyond null, or the difference disappears after depth/duplicate
  matching (→ H4).

### Main confound

Length distributions are directly distorted by read trimming, primer/UMI handling and
sequence filtering, which are batch-correlated in most public datasets. A "length effect"
is therefore among the least specific findings obtainable here.

---

## 4. Hypothesis H3 — altered inter-repertoire similarity (public-component structure)

### Statement

Repertoires sharing a label are **more similar to each other** in junctional k-mer space
than to repertoires of the other label, because a shared selection context enriches a
common public component.

### Biological rationale

Public TCRβ sequences are proposed as the "shared coordinate system" that makes otherwise
incommensurable personal repertoires comparable (Malca 2026, PMID 42504034), and
repertoire-level similarity/enrichment is the standard top-down route to disease-associated
signatures (Vandoren et al. 2026, PMID 42473046).

### Observable

100×100 repertoire dissimilarity matrix (e.g. 1 − cosine on length-normalized k-mer
frequencies, or Morisita–Horn); test statistic = mean within-group minus mean
between-group dissimilarity, with a repertoire-level permutation null; plus a check that
the pattern is not driven by 1–2 repertoires (leave-one-repertoire-out stability).

### Prediction / falsifier

- Support: within-group dissimilarity is lower than between-group, beyond the permutation
  null, and stable under leave-one-out.
- Falsify: no separation, or separation collapses when the most influential repertoires
  are removed.

### Main confound / known vulnerability

**Repertoire IDs must not be assumed to be distinct donors** (contract constraint 5). If
two repertoires are the same donor/library or the same sequencing batch, their similarity
is technical identity, not public-component biology. Similarity-based top-down methods are
explicitly noted as "sensitive to technical noise and biological confounding"
(Vandoren 2026). This hypothesis is therefore the most artefact-prone of the four and is
**not** recommended as primary.

---

## 5. Hypothesis H4 — the difference is technical (a competing explanation, not a finding)

### Statement

Apparent label-associated structure reflects **sampling depth, duplicate structure, or
preprocessing**, not the labelled biology.

### Rationale

Publicness, sharing and richness are explicitly cohort- and depth-scale statistics
(Malca 2026: rarefaction curves bend strongly across sample numbers; recapture rates rise
with N), so any label-correlated depth difference reproduces "biological-looking" sharing
and diversity effects. Equal row counts (25,000) do not equalize depth (contract §3).

### Observable (depth proxies computable from the delivered rows alone)

Per repertoire: number of unique `junction_aa`; duplicate fraction (rows ÷ unique);
k-mer richness / Shannon entropy; mean nearest-neighbour edit distance; fraction of
sequences shorter than a low-complexity threshold.

### Prediction / falsifier

- If technical: ≥1 depth proxy alone separates the labels, **and** the H1/H2 association
  attenuates toward null when the proxy is adjusted for or when repertoires are matched on
  it.
- If not technical: proxies are balanced across labels and the primary association
  survives adjustment.
- **Caution:** a depth proxy can be *downstream* of biology (true clonal expansion lowers
  unique-sequence counts while raising duplicate fraction). Adjustment can therefore
  remove real signal. Both adjusted and unadjusted results must be reported; adjustment
  must not be used to discard a finding.

---

## 6. Primary recommendation: H1, with H2/H4 as pre-specified internal controls

**Recommend H1 (sparse junctional k-mer structure) as the single end-to-end analysis.**

Why it is the strongest scientific choice here:

1. **Best-supported mechanism for a beta-chain-only, repertoire-labelled difference.**
   It is the only hypothesis class with direct published precedent for a disease label
   recovered from unpaired TCRβ sub-sequences (Rawat 2026) and for position-resolved
   amino-acid-pair features driving repertoire classification (HELP-TCR 2026).
2. **It nests the alternatives.** A global compositional shift (H2) is a special case of
   k-mer composition (k = 1 plus length); a depth artefact (H4) is directly testable
   against the same feature matrix. So a null or a "H2-only" result is *informative*, not
   merely negative.
3. **It yields exactly one repertoire-level statistic**, so the association test is clean
   (n = 100, one scalar per repertoire, repertoire-level permutation null), with no
   sequence-level labelling.
4. **It fits the compute envelope** (2 GiB / ~35 min) if counted by streaming: 2.5 M
   sequences × ~12 k-mers ≈ 3 × 10^7 k-mer increments for k = 4 — trivial; k = 4 has
   160,000 distinct amino-acid 4-mers, storable as a dense `uint32` matrix
   (100 × 160,000 = 16 M entries ≈ 64 MB) or hashed to 2^18 slots. **Do not** build a
   single concatenated 2.5 M-row string frame; stream per file and hold only the
   100 × vocabulary count matrix.
5. **It is falsifiable in one pass** with pre-specified diagnostics (sparsity, global-shift
   baseline, depth adjustment, anchor-vs-junctional split).

Design requirements that make the test valid (properties, not a prescribed estimator):

- motif selection, normalization and any tuning are fit **inside** training folds;
- the permutation null is at the repertoire level and **re-runs the selection step** in
  each permutation (otherwise the null is anti-conservative);
- features are length-normalized per repertoire; primary weighting is unique-sequence,
  with row-weighting as a declared sensitivity analysis;
- report effect size + CI alongside any p-value, and control multiplicity across k and
  feature sets;
- report the **H2-only** and **depth-proxy-only** models as explicit baselines.

If H1 returns null: report the null, do not escalate to sequence-level claims, and state
that sparse motif structure at this sample size and depth is not detectable. A
well-controlled null on n = 100 is a valid scientific outcome.

---

## 7. What the analysis CANNOT establish (and wording rules)

Cannot establish, from these data alone:

| Not establishable | Why |
|---|---|
| Antigen specificity of any sequence | No pMHC, no alpha chain, no V/J, no functional assay |
| Which sequences are label-associated | Labels are repertoire-level; a sequence in a positive repertoire is not a "positive sequence" |
| Causal or mechanistic link | Observational, cross-sectional, no intervention |
| Donor independence | Repertoire IDs are not guaranteed distinct donors |
| Clinical/diagnostic meaning | Label semantics unknown; no external cohort; subset historically explored |
| Generalization | No holdout, no independent cohort; effects are in-sample-exploratory |

Required wording:

- Say: "**labelled** repertoires differ in …", "is **associated with** the label",
  "**consistent with** a contribution from X", "**exploratory**, not independently
  validated".
- Do not say: "disease-specific TCR", "antigen-specific signature", "biomarker",
  "diagnostic", "causes", "identifies the clones responsible", "validated".
- Always separate four levels explicitly: (a) repertoire-level statistical association;
  (b) out-of-sample predictive usefulness within this 100-repertoire set; (c) candidate
  contributing features/sequences (hypotheses only); (d) biological mechanism (not
  addressed).
- Any motif reported must carry its anchor/junctional designation and an explicit note
  that it may reflect V/J usage rather than peptide contact.
- Every claim about depth or HLA as an explanation must be phrased as an *unexcluded
  alternative*, since neither can be measured here.

---

## 8. Key references (traceable)

| # | Reference | ID | Used for |
|---|---|---|---|
| 1 | Rawat P, et al. Identification of a type 1 diabetes-associated T cell receptor repertoire signature from the human peripheral blood. 2026 | PMID 41686902; PMCID PMC12904210; DOI 10.1126/sciadv.adx7448 | H1 precedent: disease-associated **subsequence motifs**; HLA restriction as confounder |
| 2 | Malca O, Zilberberg A, Efroni S. Machine Learning of Personal Repertoires From Public T Cell Receptors. 2026 | PMID 42504034; PMCID PMC13402767; DOI 10.1111/imr.70145 | H3 + H4: publicness as cohort/depth-scale statistic; rarefaction; HLA/age/sex/platform confounders |
| 3 | Kalesnik Y, et al. HELP-TCR: Harmonized Explainable Language Processing Toolkit for TCR Repertoires. 2026 | PMID 42644114; PMCID PMC13505571; DOI 10.34133/csbj.0117 | H2 + H1: position-specific single-aa and aa-**pair** features for repertoire classification |
| 4 | Vandoren R, et al. Machine Learning for TCR Repertoire Epitope Annotation and Pattern Discovery. 2026 | PMID 42473046; PMCID PMC13381816; DOI 10.1111/imr.70143 | Framing: top-down repertoire-level signals are sensitive to technical noise and confounding |
| 5 | Borges P, et al. Mapping the TCR landscape: computational tools empowering translational immunology and therapy design. 2026 | PMID 42315254; PMCID PMC13289238; DOI 10.1136/jitc-2025-014184 | Framing: clustering/similarity and specificity prediction limits |

Caveats on the evidence base (read with the hypotheses):

- Refs 1, 3 differ fundamentally from this pilot: Rawat 2026 has HLA typing and thousands
  of donors; HELP-TCR's headline AUC was obtained on **bootstrapped** TCR sequences, which
  inflates separability. Neither transfers as an expected effect size here.
- Ref 2 is a review whose quantitative claims come from a 7,943-sample meta-repertoire,
  not from a 100-repertoire case-control setting.
- No retrieved source establishes that any specific motif class must differ between
  unknown labels; H1 remains a hypothesis, not an expectation.

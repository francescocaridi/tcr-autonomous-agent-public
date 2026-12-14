# D11 — Biology: interpretation of cycle-2 results (H6, H3, A4), origins of rare T1D-enriched motifs, cycle-3 options

Agent: tcr-ma-biology. Delegation D11 (cumulative attempt 11/35), cycle 2.
Investigation 20261210T200828Z_ma_scientific_1451, continuation run 20261211T011500Z_ma_scientific_5306.
Date 2026-12-11.

Inputs consulted (read-only): /workspace/work/coordination/state_continuation_20261211T011500Z_ma_scientific_5306.md (all sections);
/workspace/work/coordination/state.md (0, 3, 4); /workspace/protocols/multiagent_pilot_v4_ds8_kmer_guided.md (3, 4, 5, 5.1);
/workspace/results/statistics/D08_key_results_and_deviations.json, D08_H6_dauc_table.tsv, D08_H6_sensitivity_posctrl.json,
D08_A4_eqyv_diagnostics.json, D09_main_dauc_table.tsv, D09_DV1_dauc_table.tsv, D09_sensitivity_results.json,
D09_motif_candidates_EXPLORATORY.tsv, D09_frozen_plan.md (definitions only);
/workspace/results/biology/D01_hypotheses_literature.md, D05_interpretation_cycle1.md;
/workspace/background/literature/IMR-340-0.txt (sections 3.3, 3.4.1–3.4.3).

Status caveats carried into everything below: cycle-2 artifacts are **exploratory and NOT YET REVIEWED** (D10 runs in parallel);
all numbers are provisional and were read from the artifacts, not recomputed. I performed no statistical analysis; where I
convert reported fractions into counts this is elementary arithmetic on the artifact and is labelled as such.
No sequences, motifs, identifiers, metadata or results were transmitted to any external service. No state file was modified.

---

## 1. Literature queries run this delegation (Europe PMC via tcr_literature MCP)

| # | Query (exact text sent) | Status |
|---|---|---|
| Q6 | `public T cell receptor beta clonotypes shared across individuals type 1 diabetes repertoire sequencing` | 1st attempt HTTP 502 (gateway); retry SUCCESS, 218 total hits |
| Q7 | `cross-sample contamination batch effects immune repertoire sequencing shared clonotypes artefact` | SUCCESS, but only **7 total hits** and no on-topic record (platform-comparison paper + 4 conference-abstract collections) |

Two queries = delegation maximum. Only general scientific terminology was sent. The two 502s were not consecutive, so the
protocol stop-rule was not triggered; Q7 nevertheless returned essentially nothing usable, which is itself an informative
retrieval result: **Europe PMC (via this interface and phrasing) surfaced no dedicated literature on cross-sample
contamination / index-hopping artefacts in bulk AIRR-seq.** I therefore fell back to the offline reference for that topic
rather than spending further queries (protocol "V4 offline scientific literature").

### New / newly-used references

- **E12 (EPMC, Q6).** Lin M, Chen X, Jiang T, et al. *Analysis of peripheral blood TCRβ CDR3 repertoire characteristics in
  patients with multidrug-resistant tuberculosis.* 2026. PMID **43099309**; PMCID PMC13813404; doi:10.1186/s12865-026-00896-8.
  Small exploratory AIRR-seq study (5 vs 5) reporting "seven recurrent CDR3 core motifs"; the authors explicitly state that
  because several motifs were short and lacked canonical IMGT CDR3 boundaries, the findings "should be interpreted as
  candidate sequence features rather than validated antigen-specific TCR clonotypes", and that larger cohorts with healthy
  controls and functional validation are required. **Relevance:** the closest published analogue of the reporting problem we
  face in task 2 — a directly applicable, author-endorsed standard for how short recurrent motifs discovered in bulk data
  must be labelled. It provides no support for any specific motif.
- **E13 (EPMC, Q7).** Kristjánsdóttir N, Thorsen K, Birkbak NJ, Dyrskjøt L. *Immune profiling of T cells: a comparative
  analysis of single-cell TCR sequencing using 10X Genomics and Parse Biosciences platforms.* 2026. PMID **42039259**;
  PMCID PMC13103580. Platform chemistry systematically changes which features are recovered (dominant clones concordant,
  feature selection divergent). **Relevance:** only weakly — it is single-cell, not bulk — but it supports the general
  principle that platform/chemistry, not biology, can determine which sequence features a selection procedure picks.
- **Re-retrieved (already E8/E9/E3 in D05; one new quantitative detail now used).** Malca O, Zilberberg A, Efroni S.
  PMID **42504034**: in a 1.5-billion-sequence meta-repertoire, amino-acid CDR3β publicity is pervasive — the recapture rate
  of an amino-acid CDR3 already seen in another donor reaches **73.3%** at N≈7900 donors, and public sequences are generated
  by thymic selection plus **convergent recombination**, i.e. *without* requiring shared antigen exposure. The same abstract
  lists HLA, age, sex and sequencing platform as "structural confounders that bound generalizability".
  **Relevance (central to task 2):** exact amino-acid-level sharing of a junction across donors is, by itself, close to
  uninformative about shared antigen recognition. Also re-returned: PMID 42695455 (bulk repertoires are composite mixtures)
  and PMID 42623268 (minimal sex differences in bulk V/J usage, CDR3 length and amino-acid composition).
- **OFFLINE (read this delegation).** Vandoren et al. 2026, `IMR-340-0.txt`, sections 3.3 and 3.4.1–3.4.3 (lines ~549–709):
  (i) public clonotypes "may arise not only from antigen exposure but also from biases in V(D)J recombination or thymic
  selection"; (ii) the probability of observing shared/similar TCRs across individuals "is influenced by the underlying
  generation probability", so enrichment methods that ignore Pgen "may incorrectly link such sequences to antigen-driven
  selection"; (iii) technical variability — library prep, amplification, platform and **individual sequencing runs** —
  introduces reproducible compositional shifts that "persist despite standard quality control" and, in their arthritis
  meta-analysis, exceeded CD4 vs CD8 differences; (iv) repertoires contain 10^4–10^6 unique sequences, most seen once, so
  enrichment scans carry a heavy multiplicity burden and are "particularly sensitive to such artifacts", which "can be
  misinterpreted as disease-associated signals". This is the authoritative source I rely on for the artefact discussion,
  since Europe PMC returned nothing specific.

No external database of epitope-annotated TCRs (VDJdb / McPAS / IEDB) is available offline, so **no annotation-based check of
any candidate motif against known islet-reactive or viral TCRs is possible in this investigation.** I did not attempt to
recall specific published T1D CDR3β motifs from memory; any such claim would be unverifiable here and is omitted.

---

## 2. Joint biological interpretation of cycle-2 (provisional)

### 2.1 H6 — expanded (templates>=2) compartment 3-mers

Observations read from D08: Kexp marginal dAUC **+0.0142** [0.0044, 0.0241] (p<=0.001); primary HLA-conditional
(B0e+Hx+Kexp vs B0e+Hx) **−0.0009** [−0.0014, −0.0005], p=0.881; nothing beyond dense Kc (−0.0007); **no advantage over a
depth-matched singleton sample (+0.0003 [−0.0005, 0.0012])**; template-weighted and templates>=3 variants also null; among
negatives Kexp predicts DR3 0.816, DR4 0.861, DQB1*06:02 0.859 (vs Kc 0.943/0.961/0.966), and Kexp exceeds a matched 1-mer
block most clearly for DR4 (+0.073 [0.036, 0.110]).

Biological reading. The motivating logic for H6 was a compartment argument: thymic selection (HLA-imprinted, germline-driven)
dominates the unique/naive-rich pool, whereas antigen-driven clonal expansion should concentrate disease-state structure.
The result does not support that expectation at this resolution, and the **most informative single number is the
depth-matched singleton comparison**: the "expanded" compartment carries no more label information than a randomly thinned,
size-matched sample of singletons. Combined with the strong HLA prediction from Kexp itself, the coherent interpretation is
that the mean 3-mer composition of the multi-template compartment is governed by the *same* determinants as the whole
repertoire (HLA class II haplotype, V/J usage, length), and that whatever marginal label information it carries (+0.0142) is
the same haplotype/demographic information seen in cycle 1, read from fewer sequences and therefore noisier.

Three biological caveats that bound this negative, and which I consider material:
1. **"templates>=2" is a weak proxy for clonal expansion.** `templates` is not established as abundance (data contract), and
   ~87% of junctions have templates=1 (D08 A4: median frac_templates_eq1 ≈ 0.869), so templates>=2 selects "sampled more than
   once", which is driven jointly by true clone size and by sequencing effort. A genuinely antigen-experienced,
   disease-relevant compartment would be a small subset of this set. The t>=3 variant (also null) tightens this only slightly.
2. **A mean-composition statistic cannot express a rare expanded subset.** If disease-state structure is a handful of
   expanded clones per patient, with patient-specific sequences (expected if the target epitope set is heterogeneous and
   diversified, E5 PMID 42841219), averaging over the compartment destroys it. H6 is therefore a test of the *compartment*
   hypothesis at *composition* resolution, not of the compartment hypothesis as such.
3. **No cell-subset information.** Expansion in bulk TRB mixes CD8 viral/chronic-infection expansions (which are large,
   HLA class I-restricted, and in this cohort uncontrolled — no CMV/EBV serology) with any CD4 autoreactive expansion. A
   CD8-dominated expanded compartment would be expected to look HLA-imprinted and disease-uninformative, exactly as observed.

Note also that the `age<20` HLA-conditional refit (−0.0226) is uninformative: lambda hit the lower bound in 24/25 folds, i.e.
an overfit small-subset refit, as D08 itself flags. It must not be read as a negative effect.

### 2.2 H3 — sparse central 4-mer carrier burden

Observations: the frozen primary (HX, m100) was **−0.0224, p=0.0216**, i.e. formally "rejecting" at the pre-declared
one-sided 0.025 — but with a biased statistic (null mean −0.046) and a parametric null whose calibration is doubtful. The
corrected cross-fitted DV-1 estimator gives HLA-conditional **−0.0006 [−0.0016, 0.0004]**, p=0.34, and a small marginal
**+0.0042 [0.0004, 0.0081]** (enriched-only +0.0058) that does **not** survive depth thinning (+0.0003) or HLA-identical
grouped CV (+0.0012); the burden itself predicts DR4 carriage among negatives (AUC 0.527), and the method's positive-control
sensitivity is weak (DR3 +0.035, DR4 +0.039, versus +0.43 for dense composition on the same targets).

Biological reading. (a) The conditional result is a **null, not a rejection**; I agree with DEC-06 that the frozen-rule
outcome should be reported unchanged but not treated as evidence for H3, since the correction moves toward non-rejection.
(b) The marginal burden signal behaves like a **sampling/depth-coupled quantity**: it disappears when every repertoire is
thinned to a common number of central 4-mer positions. Biologically this is what one expects if "carrying a rare motif" is
largely a function of how much of a diverse repertoire was observed, rather than of a shared response.
(c) The residual marginal effect that is not depth is plausibly **age/diversity-mediated** (see 3.2, alternative A3) and
partly **HLA-linked** (burden predicts DR4 among negatives).
(d) Crucially, the positive control shows this readout is **low-powered**: a burden representation that recovers only
+0.035–0.039 AUC for a large germline genotype effect cannot be expected to detect a subtle disease-state effect. Per
protocol 5.1, low sensitivity does not invalidate the analysis, but it does mean the H3 null bounds the effect only loosely.

### 2.3 A4 — TRBJ2-7 "EQYV" pattern

The germline-allele interpretation I advanced in D05 is now quantitatively supported and I regard it as the leading
explanation: strict bimodality (780 repertoires <0.1%, 128 at 1–5.5%); within flagged carriers the non-canonical fraction
*among TRBJ2-7 junctions only* is tightly clustered at 0.148–0.296 (median 0.206) with **6 repertoires at ~0.999**;
carrier frequency 14.1% implies an allele frequency of ~0.073 and **4.9 expected homozygotes under HWE versus 6 observed**;
an explicit allele-usage model fits (predicted het usage 0.104 vs observed 0.109); non-canonical fractions at *other* J genes
are identical in flagged and unflagged samples (medians 0.0018 vs 0.0015) — i.e. the anomaly is **gene-specific, not a
sample-wide quality defect**; there is no association with depth, total templates, clonality or age; and the pattern is
label-independent (OR 1.04, p=0.84).

Two residuals deserve different treatment:
- **d_frac_unknown shift (AUC 0.61, p=6e-5; 0.223 vs 0.219).** This is *predicted by* the germline hypothesis rather than
  evidence against it: a variant J segment perturbs the alignment/annotation of the 3' junction, and D-gene assignment is the
  most fragile annotation in TRB (short segment, heavy trimming). A tiny excess of "unknown" D calls in carriers is the
  expected downstream annotation consequence. The strong reduction of apparent TRBJ2-7 usage in carriers (median 0.109 vs
  0.166) fits the same picture: a fraction of variant-allele reads are lost or mis-assigned by the pipeline.
- **Female excess (OR 1.85, p=0.0027).** This is *not* predicted by the germline hypothesis. TRB is autosomal (chr 7), so no
  sex linkage is biologically expected, and the best-powered study I have retrieved on sex and bulk TRB features reports
  minimal sex differences in V/J usage, CDR3 length and amino-acid composition (PMID 42623268). Three candidate
  explanations, in my order of preference: (i) **chance** — it is 1 of 13 QC/demographic tests, and although BH over those
  13 would still leave it small, the test family is not clearly delimited; (ii) **sampling/recruitment structure** — in a
  family-based cohort, carriers cluster in families, and if family members were enrolled and processed together with a
  sex-skewed ascertainment (e.g. mothers over-represented among relatives), a sex–carrier correlation can arise without any
  biology; (iii) **residual batch structure** correlated with both. Explanations (ii) and (iii) are the ones that matter for
  the rest of the investigation, because both imply **unmodelled sample grouping** that the authorised fields only partly
  reveal (23 HLA-identical pairs / 19 components is the only family proxy, and with just 4 flagged repertoires inside those
  components the concordance test was uninformative, p=0.36).

Scientific value of A4 beyond itself: it demonstrates that **sample-level germline and pipeline-annotation heterogeneity
exists in DS8 and is detectable from the authorised fields alone**. It is label-independent, so it does not confound the
cycle-1/cycle-2 primary results; but it is a worked example of exactly the class of mechanism that could generate apparent
"rare disease-associated motifs" (section 3), and it provides a second, HLA-independent label-free detectability control.

### 2.4 What the three results jointly imply for the k-mer research direction

Cycle 1 plus cycle 2 now triangulate the same conclusion from **three representations that fail in different ways**:
dense repertoire-average composition (cycle 1), composition restricted to the putatively antigen-experienced compartment
(H6), and sparse rare-motif carrier burden (H3). All three show the same structure:

1. **Short k-mer representations of bulk TRB are, first and foremost, a readout of HLA class II haplotype and of
   demographic/technical repertoire state.** This is the robust, literature-concordant positive finding of the investigation
   (PMID 42649420 celiac analogue; PMID 42504034; offline Vandoren 3.4.2), and it is reproduced here in a compartment where
   it was *not* a foregone conclusion (Kexp predicts DR3/DR4/DQB1*06:02 at 0.82–0.86 among negatives).
2. **No HLA-independent increment is detectable at the sensitivity achieved**, with a provisional bound of roughly
   <=0.005–0.01 AUC for composition-type representations and ~0 (|dAUC| <= ~0.002) for the burden representation. This should
   be stated as a *bound at a stated sensitivity*, not as absence — especially for H3, whose positive control is weak.
3. **The negative is representation-specific, not a statement about TCR biology.** Three things that a disease-state signal
   would plausibly require are structurally unavailable or untested here: paired alpha chains and epitope annotation (absent
   by data contract), a genuine clonal-expansion definition (templates semantics unverified), and any representation that
   preserves whole-CDR3 context rather than 3–4-residue windows. A 4-mer window is not a biological unit: antigen
   recognition involves the whole CDR3 loop plus germline CDR1/2 and the alpha chain, so even a true motif-level association
   could not be interpreted at receptor level from these fields.
4. **HLA conditioning remains non-neutral in T1D** (D05 section 3): because HLA class II is causal for T1D, a ~0 conditional
   residual is equally compatible with "no disease-state signal in k-mer space" and with "a disease-state signal that is
   collinear with HLA because it is HLA-restricted". Cycle 2 does not resolve this, and I do not think it can be resolved
   with genotype + bulk TRB alone.

My summary judgement for the Coordinator: the k-mer direction has produced a **well-characterised, internally replicated
immunogenetic positive result** (haplotype imprint, now shown to pervade the expanded compartment too) and a
**well-bounded negative** for disease-state structure in short k-mer representations. Further refinement *within* the same
representation family has low expected information gain (protocol 5.1); the remaining high-value questions are (a) is the
rare-motif signal real or an artefact, and (b) what *is* the HLA imprint made of.

---

## 3. The stable rare T1D-enriched motifs: plausible origins and label-free discriminating observables

### 3.1 What the artifact actually shows (arithmetic on D09_motif_candidates_EXPLORATORY.tsv; frozen-plan definitions)

Definitions (D09_frozen_plan.md): candidates are central 4-mers (fully inside junction[4:L−4]) of canonical unique
junctions; `witness_*` = fraction of repertoires with count>0; in the sparse band the mean count given presence is ~1.09.

Converting the reported fractions to counts (298 T1D / 610 negatives): HVVW 25 vs 8 carriers; PMPH 25 vs 9; QECL 22 vs 10;
PMKW 18 vs 6; DYIM 18 vs 9. For each of these the **occurrence-rate ratio (rate_per_M) is close to the carrier ratio**
(e.g. 7.3 vs 6.4; 7.0 vs 6.2), which — with mean count given presence ≈1.09 — means each carrier contributes essentially
**one junction**. So these are *incidence* statistics over single sequences, not clonal-expansion statistics.

Two structural features of the table that I think are decisive for how it should be treated, and that are checkable:
- **The candidates are not independent, and several appear to share carrier sets.** Multiple motifs have *identical*
  witness triples (all/T1D/neg) — e.g. AVWY and DTWV (0.2489 / 0.3423 / 0.2033 for both, with different occurrence rates),
  and PMKW and HDFE (0.0264 / 0.0604 / 0.0098 for both) — and many enriched candidates share exactly the same T1D carrier
  count (18/298 or 25/298). Identical counts can occur by chance with discrete small numbers, but the pattern is also the
  expected signature of **different 4-mers occurring inside the same recurring junction(s) in the same repertoires**. If so,
  the effective number of independent discoveries is far smaller than the number of listed motifs, the apparent cross-fold
  "stability" (sel_freq) partly reflects the same few repertoires being present in most training folds, and the burden
  aggregate is driven by a small set of samples. This must be resolved before any motif is reported as a candidate.
- **No HLA association among negatives** (reported per-motif AUCs ≈0.44–0.57), which argues against a simple
  HLA-restriction explanation — but with only 6–10 negative carriers per motif this check is very low-powered, and it would
  also be blind to restriction by an allele that is rare in negatives.

### 3.2 Plausible origins, ranked by my prior, with the label-free observable that would discriminate them

I deliberately do not rank by biological appeal. These were adaptively selected to maximise a label contrast over ~79k
candidates, so the prior on any individual motif being biologically meaningful is low (offline Vandoren 3.4.3; E12 PMID
43099309 for the reporting standard).

| # | Candidate origin | Why plausible here | Label-free observable(s) from authorised fields that would discriminate it |
|---|---|---|---|
| A1 | **Sample-level "rare-sequence detection propensity"** (a per-repertoire trait, not a motif property): deeper/more diverse/more error-prone repertoires reveal more low-probability 4-mers | Burden marginal effect vanishes under thinning to common exposure; identical witness triples suggest shared carrier sets; T1D are younger and (per D02, depth AUC 0.613 with rho −0.30 to age) differ in depth | **Carrier-set overlap (e.g. Jaccard) among top motifs**, and the distribution of "number of top motifs carried" per repertoire. Then: does carrier status track n_rows, total templates, singleton fraction, clonality (top-10 template share), mean/SD junction length, number of central positions T_i — *within negatives only*, i.e. without using the label? Compare against **depth- and length-matched random rare 4-mers** as an internal reference set (essential: "carriers look unusual" is meaningless without a baseline). |
| A2 | **Cross-sample contamination / index hopping / plate adjacency** | Offline Vandoren 3.4.1: run-level technical effects are reproducible and survive standard QC; DS8 has no batch IDs, and A4 shows sample-level heterogeneity exists | If carriers share the **exact same junction_aa**, the contamination signature is: (i) one repertoire with that junction at high `templates` and the others at `templates`=1; (ii) **pairwise excess of shared rare junctions between specific sample pairs** (contamination transfers many sequences, not one), so a pairwise rare-junction-sharing matrix should show a few gross outlier pairs rather than a smooth distribution; (iii) carrier sets of different motifs coinciding on the same sample pairs. |
| A3 | **Age / repertoire-diversity confounding**: a more naive, less clonally focused repertoire contains a larger share of low-Pgen unique junctions | T1D median age 16.8 vs CTRL 28.6 / FDR 33.3 (D02); B0 adjusts for an age spline + log depth + log templates *linearly*, which need not absorb a nonlinear exposure–incidence relation; burden's marginal effect was +0.0042 and fragile | Rare-motif carriage (and total rare-motif count per repertoire) **vs age among negatives only**, stratified by depth decile; and vs singleton fraction / clonality. If carriage declines with age among negatives at a rate that extrapolates to the case/control difference, age-diversity is sufficient. |
| A4 | **Convergent recombination / public-by-Pgen sequences** (not shared response) | PMID 42504034: amino-acid CDR3 recapture across donors reaches 73.3% at ~7900 donors; offline Vandoren 3.3/3.4.3: sharing probability is dominated by generation probability | Are carrying junctions **short with few apparent non-templated residues, using common V/J and a resolvable D**, i.e. high-Pgen-looking? Is the same motif carried in **many distinct junction contexts** (different full junctions, V/J) rather than one? A true Pgen-driven public motif should show up in structurally "easy" junctions and should *not* be label-asymmetric — so the label asymmetry is the part this origin struggles to explain, which is why it needs the A1/A3 checks alongside. **Limitation: no nucleotide sequences**, so the classical convergent-recombination evidence (same AA, different nt) is unavailable, and no Pgen model is available offline. |
| A5 | **Genuine shared/HLA-restricted public response** (the hypothesis of interest) | Would be the scientifically interesting outcome; T1D has strong class II restriction | Positive pattern: motif carried in **structurally diverse junctions across carriers** (different full sequences, different V/J, consistent length window) — convergence rather than identity; carriers **not** concentrated in a few samples that also carry all other top motifs; carriage **enriched in a defined HLA stratum** among negatives too (the current ≈0.5 AUCs do not support this, but power is minimal); carrying junctions at `templates`>1 more often than matched rare controls (consistent with having been expanded); carriage robust to depth thinning. |
| A6 | **Non-germline / anomalous residue content from sequencing or annotation error** | Several enriched candidates contain residues that are uncommon in the diversified region (W, M, C, H, P); mid-CDR3 cysteine in particular is unusual; DS8 has 0.53% non-canonical junctions and A4 proves annotation anomalies occur sample-specifically | Residue composition of T1D-enriched vs negative-enriched vs **matched random rare** motifs (is the enriched set really W/M/C/H-biased, or is that an impression? the depleted list also contains such residues, so this is a hypothesis, not an observation). Per-carrying-junction properties: starts with C?, length outlier?, `v_call` ambiguous/family-only?, `d_call` unknown?, `templates`=1 only? A motif found exclusively in templates=1 junctions of samples with elevated non-canonical fractions points to error/QC, not biology. |
| A7 | **Familial dependence**: relatives share germline TRB alleles, HLA and household exposures; FDR/SDR are 479/610 negatives | Rare motif incidence is the statistic most sensitive to relatedness; A4's unexplained female excess hints at unmodelled sample grouping | Do carriers cluster within the 19 HLA-identical components more than chance? Do carriers of different motifs coincide with the same components? (Acknowledging the A4 caveat that these components are HLA-identical, not verified families, and may share batch as well as genotype.) |

The single most decisive and cheapest discriminator is the **carrier-overlap / shared-junction structure (A1, A2)**: if the
top motifs are carried by largely the same ~20–30 repertoires, and especially if they sit in the same or shared junctions,
then there is essentially one finding (a small label-correlated set of samples with unusual rare-sequence content), not
forty motif findings — and the appropriate description is a sample-level property requiring a technical/demographic
explanation. If instead carrier sets are largely disjoint and the carrying junctions are structurally diverse, the
convergence interpretation (A5) becomes worth a carefully labelled hypothesis-generating report.

### 3.3 What must not be claimed
Under no outcome of such a scan can these be called T1D-specific, autoreactive, or antigen-specific motifs: labels are
repertoire-level, there is no alpha chain, no epitope annotation, no HLA-matched functional assay, no independent cohort,
and the motifs were adaptively selected on the discovery set. E12 (PMID 43099309) is the appropriate precedent for wording:
"candidate sequence features", not validated clonotypes. I would additionally insist that any report state the carrier
counts (e.g. ~18–25 of 298 vs ~6–10 of 610) rather than only percentages, because the absolute numbers are what make the
artefact alternatives plausible.

---

## 4. Cycle-3 options (at most three, scientifically distinct; authorised fields only)

I do not prescribe statistical methods; each option states the question, the biological rationale, expected information
gain versus cost, and what would support or weaken it.

### C3-1 — Carrier-level characterisation of the rare-motif finding (artefact triage); endorsed, but with reframed emphasis
*Question.* Are the stable rare T1D-enriched 4-mers (i) many independent motif-level findings, (ii) one sample-level finding
about a small label-correlated group of repertoires, or (iii) a technical sharing artefact?
*Rationale.* The analysis is the prerequisite for reporting anything about these motifs, and the answer is informative in
every direction. Offline Vandoren 3.4.1/3.4.3 establishes that run-level technical structure and Pgen-driven sharing are
the default explanations for enrichment hits of this kind; PMID 42504034 shows amino-acid-level sharing alone carries almost
no evidence of shared response; E12 shows the field's own standard for such claims.
*My comment on the Coordinator's Q-C3 as drafted.* The **label-free characterisation of carrying junctions is the high-value
component**; the full per-motif association scan with full-scan multiplicity control is the lower-value component, for three
reasons: (a) the aggregate burden is already null conditional on HLA, so a per-motif scan is unlikely to yield anything that
survives honest FWER over ~79k correlated, overlapping substring features; (b) 4-mers are not independent units (substrings
of the same junctions), so the multiplicity correction is awkward and the "number of hits" is not interpretable; (c) a
significant per-motif OR would not distinguish any of origins A1–A7 — only the characterisation can. I would therefore run
the scan, if at all, as a *descriptive ranking to define the characterisation set*, and spend the effort on: carrier-set
overlap across motifs; exact junction identity vs structural diversity among carriers; V/J, length, `templates` and
annotation-quality (`d_call` unknown, non-canonical, ambiguous `v_call`) profiles of carrying junctions; pairwise
rare-junction sharing between samples; carriage vs age/depth/clonality **within negatives only**; and — non-negotiable —
**matched random rare-motif and negative-enriched-motif reference sets**, without which every "carriers are unusual"
statement is uninterpretable.
*Cost.* Low-to-moderate: one raw pass over junction_aa/v_call/j_call/d_call/templates (D08's full raw pass took ~147 s),
then small-table work. No model fitting required for the decisive parts.
*Supports a biological reading.* Largely disjoint carrier sets; motifs recurring in structurally distinct junctions with
varied V/J; carriage robust within depth deciles and not age-tracking among negatives; no outlier pairwise sharing;
carrying junctions not QC-anomalous.
*Weakens it.* Heavily overlapping carrier sets; identical junctions with a single high-`templates` source sample; carriage
predicted by depth/diversity/age among negatives; carrying junctions concentrated in samples with elevated non-canonical or
unknown-D fractions; motifs co-occurring within the same junctions.

### C3-2 — Anatomy of the HLA imprint (C2-2), as the primary scientific object; label-free
*Question.* Is the class II haplotype imprint on bulk TRB k-mer composition carried by germline segment usage (V/J, length)
or by composition of the diversified central region — and does the expanded compartment add anything (the DR4 hint:
Kexp − Kt1m = +0.073 [0.036, 0.110] for DR4 but −0.025 for DQB1*06:02)?
*Rationale.* This is now the best-supported finding of the investigation and it is reproduced in two compartments. The
closest published analogue attributes the celiac equivalent largely to **V-gene frequencies** (PMID 42649420); PMID 42504034
frames HLA as a first-order structural confounder. Establishing whether DS8's imprint reaches the N-D-N-diversified region
would be a stronger and more mechanistically interesting statement (HLA shaping the pMHC-contacting region) than a V-usage
skew, and it converts cycle 1's "positive control" into a characterised result. It also sharpens the final interpretation of
the disease negative: the key number for the report is how much of the label discrimination is *explainable* by haplotype.
*Cost.* Low: negatives only, existing representations, no disease label used.
*Supports.* Central-region composition retaining substantial HLA predictivity after V/J usage and length are accounted for;
physicochemically coherent direction across markers; stability in CTRL-only and HLA-identical-grouped evaluation (D08 A1
already indicates per-k-mer HLA structure is reproducible where disease structure is not).
*Weakens / reduces scope.* Predictivity collapsing onto V/J usage (still a worthwhile replication of the published celiac
pattern, and should be reported as such); instability across negative subgroups; or evidence that an unobserved batch
variable correlates with haplotype (not testable with the available fields — a stated limitation).

### C3-3 — Label-free genetic-risk-loading contrast among negatives (CTRL vs FDR/SDR)
*Question.* Can the same k-mer representations distinguish **first/second-degree relatives of probands from unrelated
controls**, after age and depth adjustment, and is that discrimination HLA-mediated in the same way as the T1D contrast?
*Rationale.* This is a contrast that **never uses the T1D label** (study_group is used only to define strata among
negatives, descriptively, as permitted). Relatives carry on average a partial share of the probands' risk haplotypes and
some shared household exposures but are not diseased. If k-mer composition detects "relative" status and that detection is
likewise abolished by HLA conditioning, it directly supports the interpretation that the representation is a genetic-risk
haplotype readout rather than a disease-state detector — using an independent contrast instead of another refinement of the
same disease analysis. It also quantifies how much familial genetic structure is visible, which bounds the familial
dependence that we cannot otherwise model (no family IDs). Cycle 2 already hints at it: the T1D-vs-FDR marginal increments
are consistently the smallest (Kexp +0.0028 vs +0.0212 against CTRL).
*Cost.* Low; reuses existing arrays and covariate design. Power is limited (131 CTRL vs 479 FDR+SDR) and age differs
between the negative subgroups, so the age adjustment is load-bearing.
*Supports.* Detectable CTRL-vs-relative discrimination that attenuates under HLA conditioning, mirroring the disease
contrast.
*Weakens / confounds.* Discrimination that does not attenuate under HLA conditioning (would instead point to shared
exposure, household, or recruitment/batch structure — interesting but not resolvable here); or discrimination fully
explained by age; or a null, which would mainly indicate low power rather than absence.

### Recommendation
**C3-1 first, then C3-2, in the same cycle if wall clock permits** (both are inexpensive and reuse the existing engine and
representations). C3-1 is the only option that resolves a live, reportable uncertainty — whether cycle 2's one apparently
positive-looking discovery is a biological candidate or a sample-level/technical artefact — and it is decisive in either
direction. C3-2 is the option with the highest *positive* information yield and gives the investigation a characterised
finding rather than only a bounded negative. C3-3 is a cheap, genuinely distinct corroboration of the central
interpretation and is the natural third if budget allows; it should not displace C3-1.

---

## 5. Biological assumptions, uncertainties and limitations carried forward

1. **Unverified HLA decoding** ("301" -> DRB1*03:01; "9901" = gene absent). All HLA-conditional and HLA-stratified
   interpretation inherits this ambiguity (state section 0).
2. **`templates` is not established as abundance**, so "expanded compartment" (H6) is a proxy whose biological meaning is
   uncertain; the H6 negative is correspondingly a negative about *that proxy*.
3. **Class II LD** means the imprint is haplotype-level; per-locus attribution is not supported.
4. **HLA conditioning is not neutral in T1D**: a ~0 conditional residual cannot distinguish "no disease-state signal" from
   "an HLA-restricted disease signal collinear with genotype".
5. **No family identifiers, no batch/run identifiers, no cell-subset information, no CMV/EBV serology, no nucleotide
   sequences, no epitope annotation, no independent cohort.** Consequences: familial dependence is only partly proxied
   (19 HLA-identical components); technical batch cannot be tested directly, only inferred from internal QC-like fields;
   convergent-recombination and Pgen-based arguments cannot be made quantitatively; no annotation-based motif check is
   possible.
6. **Adaptive selection**: the D09 motif list maximises a label contrast over ~79k correlated candidates on the discovery
   set. Any subsequent characterisation of those motifs is descriptive and conditional on that selection; it cannot restore
   inferential validity for the motifs themselves.
7. **Power asymmetry for rare features**: with 298 cases and 610 negatives, rare-motif *enrichment* is far easier to surface
   than rare-motif *depletion*, so the enriched/depleted asymmetry in the candidate table is partly statistical.
8. **Cycle-2 results are unreviewed** (D10 in parallel); if the Reviewer identifies implementation or null-calibration
   problems, sections 2 and 3 of this report must be re-read accordingly. My interpretation of the *direction* of the H3
   correction (toward non-rejection) is independent of most such concerns, but the H6 numbers are not.
9. **Negative retrieval result recorded**: Europe PMC returned no dedicated literature on cross-sample contamination /
   index hopping in bulk AIRR-seq for the phrasing used (7 total hits, none on topic). The artefact discussion therefore
   rests on the offline Vandoren review (sections 3.3, 3.4.1–3.4.3) rather than on a retrieved primary source, and the
   contamination-specific observables in section 3.2 (A2) are **my reasoning from first principles, not literature-sourced**.

## 6. Reference key for this delegation
EPMC (retrieved this delegation): **E12** PMID 43099309 (recurrent short CDR3 motifs = candidate sequence features only);
**E13** PMID 42039259 (platform-dependent feature recovery). Re-retrieved and used with a new quantitative detail:
PMID 42504034 (amino-acid CDR3 publicity, 73.3% recapture; HLA/age/sex/platform as structural confounders); also re-returned
PMID 42695455, PMID 42623268.
EPMC (earlier delegations, cited here): PMID 42649420 (celiac / HLA-DQ2.5 analogue, D05); PMID 42841219 (T1D epitope
diversification, D01); PMID 39472557 (autoreactivity in health and disease, D01); PMID 34991709 (TRB germline variability
inferable from repertoire data, D05); PMID 35327572 (IMGT loci/alleles, D05).
OFFLINE (read): Vandoren et al. 2026 `IMR-340-0.txt` sections 3.3, 3.4.1–3.4.3 (lines ~549–709).
NOT AVAILABLE: IMGT allele confirmation for the TRBJ2-7 variant; any epitope-annotated TCR database for motif annotation.

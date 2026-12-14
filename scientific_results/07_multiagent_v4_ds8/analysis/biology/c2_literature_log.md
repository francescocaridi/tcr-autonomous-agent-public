# C2 literature log (tcr-ma-biology, delegation D6, cycle 2 interpretation)

Date: 2026-12-05. Tool: `tcr_literature` MCP `literature_search` (Europe PMC).
NEW log; the D1 log (/workspace/work/biology/c1_literature_log.md) is preserved unchanged.

Privacy compliance: only the three generic topic strings below were sent. **No** TCR sequences,
no repertoire or sample identifiers, no clinical or HLA metadata, no effect sizes, no results,
no code, no project or user details were transmitted.

## Service status
- Query 1: SUCCESS (HTTP 200), 40 hits, 5 records returned.
- Query 2a: tool-side validation error (query length must be 5-160 characters). Not an EPMC call.
- Query 2b: **HTTP 502 Bad Gateway**.
- Query 3: **HTTP 502 Bad Gateway** (second consecutive gateway failure).
- **Action taken**: per protocol section "For scientific literature retrieval" (stop after two
  consecutive 502s), I stopped querying Europe PMC for the remainder of this delegation and fell
  back to the three authorized offline papers. No further retries were attempted.
- Query budget used: 3 of at most 3 (counting the two 502 attempts).
- Carried-over limitation from D1: the service returns only 5 records per query and free-text
  queries appear ordered by recency, so Europe PMC field syntax (TITLE:) is necessary. Here the
  TITLE restriction over-narrowed and returned mostly B-cell / nanobody / veterinary records.

## Queries run (exact strings)
1. `TITLE:"CDR3" AND (hydrophobic OR aromatic) AND (self-reactivity OR autoreactive OR thymic selection)`
   - 40 hits, 5 returned. Motivation: test whether aromatic/hydrophobic CDR3 composition is linked
     to self-reactivity or thymic selection, the leading mechanistic story offered for the DS8
     central-CDR3 aromatic shift.
   - Outcome: no TCR-beta self-reactivity record retrieved. Four of five records were off-topic for
     TCRb (nanobody CDR3 length, bovine/buffalo TRD, dromedary gamma-delta, anti-oligonucleotide
     antibody panning).
   - **One record used, as a cross-system analogy only**:
     - Aranburu A, Engström E, Demitz-Helin E, Scheffler JM, Camponeschi A, Sundell T, Ni Z,
       Mårtensson IL. 2026. Eur J Immunol. PMID 42095480; PMCID PMC13150949;
       DOI 10.1002/eji.70200. (abstract) In a mouse autoimmunity model, impaired pre-BCR selection
       leaves **immunoglobulin heavy-chain** CDR3s enriched for highly hydrophobic and/or basic
       residues and extremely short H-CDR3s; these features persist into mature B cells and lead to
       expansion of autoreactive plasma cells.
     - Scientific contribution to DS8: establishes that, **in the B-cell lineage**, failure of a
       developmental checkpoint produces a measurable CDR3 *physicochemical composition* shift that
       is coupled to autoreactivity. This supports the general logic that composition can be a
       readout of altered receptor-repertoire selection.
     - Explicit limits: BCR not TCR, heavy chain not TCRb, mouse not human, hydrophobic/basic not
       aromatic, and the shift is accompanied by *shorter* CDR3s. DS8 shows an aromatic shift with
       **null** central hydrophobicity and no adjusted length shift. I therefore did **not** use
       this paper as support for a self-reactivity interpretation of DS8, only as background on the
       general composition-as-selection-readout concept.
2. `(TITLE:"hydrophobic" AND TITLE:"self-reactive") OR (TITLE:"CDR3" AND TITLE:"autoreactive" AND TITLE:"T cells")`
   - HTTP 502. No records. (A shorter variant was rejected client-side for query length before this.)
   - Intent had been to retrieve the TCRb hydrophobic-CDR3 / self-reactive thymocyte literature.
3. `TITLE:"hydrophobic CDR3 residues" OR (TITLE:"self-reactive" AND TITLE:"CDR3")`
   - HTTP 502. No records. Second consecutive gateway failure -> stopped.

## Consequence for the interpretation
The hydrophobic-CDR3 / self-reactivity line (Stadinski et al. 2016 Nat Immunol, doublet hydrophobic
residues at CDR3b positions 6-7) could **not** be verified this session. It is tagged **[IK]**
(internal knowledge, unverified) wherever it appears in
/workspace/results/biology/c2_interpretation.md and is **not** treated as retrieved evidence. A
future delegation should attempt this retrieval if Europe PMC recovers.

## Offline references consulted this session (NOT retrieved via Europe PMC)
- **Vandoren et al. 2026, Immunological Reviews** (`IMR-340-0.txt`). Sections read: 3.2 (sequence
  similarity and clustering, lines 556-600), 3.3 (convergence, lines 549-619), 3.4.3-3.4.4
  (limitations, lines 680-730). Points used, with scientific contribution:
  - Public clonotypes can arise from **V(D)J recombination bias and thymic selection** without any
    shared antigen exposure; enrichment methods that ignore **generation probability** can
    misattribute them to antigen-driven selection (their refs 54, 58-59, Pogorelyy frameworks;
    cited secondarily, not retrieved). -> Used to interpret the DS8 public-sequence null and the
    HLA-linked clonotype, and to recommend a Pgen-aware / convergence-based null for any
    cluster-level follow-up.
  - In a re-analysis of 242 synovial repertoires across 15 studies, **V/J-usage variation was
    dominated by technical factors** (e.g. TRBV12-3/12-4 tracking 10x vs 5'RACE), and these
    technical effects **exceeded CD4+ vs CD8+ repertoire differences**. Sequencing-run batch effects
    within a single protocol cause subtle but reproducible composition shifts that persist despite
    standard QC. -> Used both to keep the technical explanation (E7) alive at the same effect scale
    as the DS8 finding, and to argue that cell-subset composition (E4) need not dominate
    usage-level signals.
  - Clustering aggregates similar TCRs to raise statistical power beyond exact matching. -> Rationale
    for cycle-3 candidate C3-D.
  - Top-down methods do **not** measure antigen specificity; clustering implies shared structural
    features without guaranteeing shared specificity (sec. 3.4.4). -> Used to bound all DS8 claims.
- **Chronister et al. 2021, Front Immunol 12:640725** (`fimmu-12-640725.txt`), DOI
  10.3389/fimmu.2021.640725, published 11 March 2021 (per the file's own header). No PMID appears in
  the offline file and I did not retrieve one, so none is asserted here. Point used, quantitative:
  at a TCRMatch similarity cutoff of 0.94, recall 0.213 and precision 0.532 for identifying a TCR
  recognizing the same epitope; competing metrics at comparable recall reached precision 0.441-0.482
  (Identity Short only 0.113). -> Used to bound C3-D: similarity-based clusters are candidate
  families, roughly a coin flip per match, not specificity calls.
- **Widrich et al. 2020, NeurIPS (DeepRC)**
  (`NeurIPS-2020-modern-hopfield-networks-...-Paper.txt`). Point carried over from D1 (Table 1):
  on the real CMV cohort, AUC 0.831 (DeepRC) vs 0.699 (burden test), with witness rates down to
  ~0.01%. -> Used as the scale benchmark for a strong, chronic, expansion-driven exposure signal,
  against which an islet-autoimmune blood signal should be expected to be far weaker. Not re-read
  this session.

## Carried-over EPMC references from D1 reused in the C2 interpretation
(Retrieved in delegation D1 via Europe PMC; not re-queried.)
- Gomez-Tourino I, Kamra Y, Baptista R, Lorenc A, Peakman M. 2017. Nat Commun. PMID 29176645;
  PMCID PMC5702608; DOI 10.1038/s41467-017-01925-2. Shorter TCRB CDR3 in sorted CD4 subsets in T1D,
  from more deletions and fewer insertions, also in unproductive sequences. -> Used as the only
  published directional prior for a **recombination-level** (pre-selection) junctional difference in
  T1D. Noted explicitly that DS8 does **not** reproduce the length direction and contains no
  unproductive sequences, so the decisive pre/post-selection test is unavailable.
- Eugster A, ..., Peakman M, Gomez-Tourino I. 2024. Nat Commun. PMID 39472557; PMCID PMC11522472;
  DOI 10.1038/s41467-024-53255-9. GAD65-specific truly naive T cells present in healthy donors and
  patients with similar effector/memory ratios; the difference was in clonal size, not presence.
  -> Used to argue the public exact-sequence null is biologically unsurprising.
- Fozza C et al. 2012. Immunobiology. PMID 22341303; DOI 10.1016/j.imbio.2012.01.002. Not newly
  used in C2 beyond the standing familial-confounding caution (weak evidence, n=5 twin pairs).

## Exclusion decision retained
Rawat P, ..., Greiff V, Brusko TM. 2026. Sci Adv. PMID 41686902; DOI 10.1126/sciadv.adx7448 (and
the 2024 medRxiv preprint). Not opened, not used as prior, support, calibration or validation for
any DS8 finding, because it may describe the source cohort of this dataset (unverified) and using it
would risk circularity and benchmark-solution leakage. Decision unchanged from D1.

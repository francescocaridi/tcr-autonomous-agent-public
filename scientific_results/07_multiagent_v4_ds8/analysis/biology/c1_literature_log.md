# C1 literature log (tcr-ma-biology, D1, cycle 1)

Date: 2026-12-05. Tool: tcr_literature MCP literature_search (Europe PMC).
Nothing sent externally except the three generic queries below. No sequences,
sample IDs, metadata or results were sent.

## Service status
- Europe PMC worked for all 3 queries. No HTTP 502 or gateway errors.
- Limitation seen: each query returned only 5 records, and results looked
  ordered by recency rather than relevance. Free-text queries 1-2 therefore
  returned mostly off-topic 2026 records. Query 3 used Europe PMC field
  syntax (TITLE:) to narrow the hits. Query budget (max 3) used up.

## Queries run (exact strings)
1. `T cell receptor beta repertoire sequencing type 1 diabetes peripheral blood`
   - 2682 hits, 5 returned. All off-topic (BCR in coronary disease, PD-1 mouse
     lupus, gestational diabetes scRNA, prostate cancer, PTM-antigen review).
   - Used: none for claims. Proffer et al. 2026 (Immunol Rev, PMID 42841219,
     DOI 10.1111/imr.70183) is background only. It warns that apparent
     epitope broadening can come from TCR cross-reactivity or bystander
     activation. Not cited for any claim.
2. `T cell receptor beta chains display abnormal shortening and repertoire sharing in type 1 diabetes`
   - 186 hits, 5 returned. Used:
     - Eugster A, ..., Peakman M, Gomez-Tourino I. 2024. Nat Commun.
       PMID 39472557; PMCID PMC11522472; DOI 10.1038/s41467-024-53255-9.
       (abstract) GAD65-specific truly naive T cells are found in both healthy
       donors and T1D patients. Effector/memory ratios are similar. TCR
       differences include lower clonal sizes of healthy-donor-derived
       clonotypes in patients.
       Implication: islet-antigen-specific TCRs are not unique to T1D, so
       presence/absence alone may be weak.
3. `TITLE:"type 1 diabetes" AND TITLE:"T cell receptor" AND TITLE:"repertoire"`
   - 4 hits, 4 returned. Used:
     - Gomez-Tourino I, Kamra Y, Baptista R, Lorenc A, Peakman M. 2017.
       Nat Commun. PMID 29176645; PMCID PMC5702608;
       DOI 10.1038/s41467-017-01925-2. (abstract) In sorted circulating CD4+
       subsets (naive, central memory, Treg, stem-cell-like memory), T1D
       patients had shorter TCRB CDR3s in all subsets. This came from more
       deletions and fewer insertions. Short CDR3s were also seen in
       unproductive sequences, which suggests a cause upstream of thymic
       selection. Autoantigen-specific CD4 CDR3s were shorter than antiviral
       ones. The title also reports increased repertoire sharing.
       The abstract gives no effect magnitude.
     - Fozza C et al. 2012. Immunobiology. PMID 22341303;
       DOI 10.1016/j.imbio.2012.01.002. (abstract) Small study: 5 monozygotic
       twin pairs, using flow-cytometry BV usage and spectratyping. Repertoire
       similarity within pairs did not depend on T1D concordance. Authors
       infer genetic factors dominate over disease. Weak evidence (n=5 pairs,
       low-resolution methods), but it supports the familial/genetic
       confounding concern.
     - Rawat P, ..., Greiff V, Brusko TM. 2026. Sci Adv. PMID 41686902;
       DOI 10.1126/sciadv.adx7448 (plus 2024 medRxiv preprint
       10.1101/2024.12.10.24318751). HANDLING FLAG: the abstract describes a
       large HLA-typed peripheral-blood TCRb cohort with T1D, related and
       unrelated controls. Its author list overlaps with AIRR-ML benchmark
       developers. It may therefore describe the source cohort of this
       dataset (NOT verified). To avoid circularity and possible
       benchmark-solution leakage, I did not open the full text and did not
       use its specific findings to derive, prioritise or set effect sizes
       for any hypothesis. It must not be used as independent prior or
       validating evidence for findings in DS8. I recommend the Coordinator
       record this decision.

## Offline references consulted (selectively; NOT retrieved via Europe PMC)
- Vandoren et al. 2026, Immunological Reviews (IMR-340-0.txt), sections
  3.4.1-3.4.3. Points used: TCR repertoires are shaped by HLA genotype,
  infection history (CMV/EBV public signatures, persistent expansions), age
  and geography. HLA-associated TCRs can appear disease-enriched in
  HLA-linked diseases without a disease-specific response (HLA-B27
  arthritis example). Sequencing-run and technical batch effects can look
  like disease signals. Sequence generation probability should be
  considered when testing enrichment.
  References from its list, cited here as secondary and not retrieved:
  Emerson RO et al. 2017 Nat Genet 49:659-665 (CMV exposure signatures and
  HLA-mediated effects on the TCR repertoire); DeWitt WS et al. 2018 eLife
  (TCR occurrence patterns encode immune history and genetic background);
  Barennes P et al. 2021 Nat Biotechnol 39:236-245 (systematic biases in
  repertoire profiling).
- Widrich et al. 2020, NeurIPS (DeepRC). Points used: repertoire
  classification is a multiple-instance problem with very low witness rates
  (down to ~0.01%). On the real Emerson CMV cohort, AUC was 0.831 (DeepRC)
  and 0.699 (burden test) (Table 1). This gives a benchmark for a strong,
  expansion-driven exposure signal.
- Chronister et al. 2021, Front Immunol 12:640725 (TCRMatch). Point used:
  CDR3b similarity enriches for shared epitope specificity well above
  random, but imperfectly. Similarity does not equal shared specificity.

## Internal knowledge used (NOT retrieved or verified this session; labelled in report)
- T1D HLA class II risk/protection: DR3-DQ2, DR4-DQ8, DR3/DR4 heterozygote
  risk, dominant DQB1*06:02 protection, and DRB3/DRB4/DRB5 linkage to DRB1
  groups. Class I modifiers (e.g. A*24, B*39:06).
- Germline/HLA effects on TRBV usage (e.g. Sharon et al. 2016 Nat Genet;
  Russell et al. 2022 eLife). Age effects on N-additions and naive diversity.
  Hydrophobic CDR3b positions and self-reactivity (Stadinski et al. 2016 Nat
  Immunol).
  None of these were verified via Europe PMC in this cycle.

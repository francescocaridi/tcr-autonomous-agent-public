# Literature notes — Europe PMC searches

Author: Biology/Literature Specialist
Tool: `tcr_literature` MCP (`literature_search`)
Date searched: 2026-11-16
Budget: **3 queries used of a maximum of 3**. No further searches performed.
No data, sequences, sample identifiers, results or code were transmitted — queries were
general scientific strings only.

---

## Search log

### Query 1 (PRIMARY, high yield)

```
T-cell receptor repertoire CDR3 k-mer motif classification disease machine learning
```

- Hits returned: 100 total; 5 displayed.
- Useful, relevant hits used: 5 (all of them).
- Contribution: this single query supplied the entire evidence base for the hypotheses —
  a disease-associated **subsequence-motif** precedent with HLA context (Rawat 2026), the
  publicness/rarefaction/depth framing plus confounder list (Malca 2026), position-specific
  amino-acid-pair repertoire classification (HELP-TCR 2026), and two framing reviews on
  top-down repertoire signals and technical confounding (Vandoren 2026; Borges 2026).

### Query 2 (LOW YIELD — reported honestly, not used)

```
TCR repertoire sequencing depth diversity rarefaction sampling bias confounder case-control comparison
```

- Hits returned: 10 total.
- Relevant hits: **1** (Malca 2026, already obtained in Query 1).
- Problem: Europe PMC matched "diversity"/"confounder" broadly across full text, returning
  unrelated microbiome, PCOS-biomarker, and conference-abstract records. No usable
  TCR-specific depth-bias methodology paper was retrieved.
- **Consequence:** no dedicated citation for classical rarefaction/richness-bias papers was
  obtained. Rather than cite such papers from memory (risk of fabricated identifiers),
  the depth/publicness claims in `hypotheses.md` rest **only** on the verified abstract of
  Malca 2026 (PMID 42504034), which explicitly states that publicness is a cohort-scale
  statistic, that rarefaction curves bend strongly across sample numbers, and that HLA, age,
  sex and sequencing platform are structural confounders. Any deeper depth-bias citation
  would need a separate verified search.

### Query 3 (LOW YIELD — reported honestly, not used)

```
immune repertoire diversity richness estimates biased by sequencing depth rarefaction
```

- Hits returned: 27 total; 5 displayed.
- Relevant hits: **0**. Output was dominated by amphibian-skin phage ecology, cricket gut
  microbiome, rhizosphere microbiome, and one TCR pipeline paper with no abstract.
- **Consequence:** as for Query 2 — no additional citation added. The query budget is now
  exhausted, so this gap is recorded as a limitation rather than filled by recall.

### Failed searches

None failed technically (no tool errors, no timeouts). Two of three queries were
scientifically unproductive; this is recorded above rather than disguised.

---

## Full citation table

Journal titles were **not** returned by the API (`journalTitle: null` for all MED records).
They are shown below only where corroborated; otherwise marked "not verified".

| # | Citation | PMID | PMCID | DOI | Journal | Contribution to this task |
|---|---|---|---|---|---|---|
| 1 | Rawat P, Shapiro MR, Peters LD, et al. Identification of a type 1 diabetes-associated T cell receptor repertoire signature from the human peripheral blood. 2026 | 41686902 | PMC12904210 | 10.1126/sciadv.adx7448 | Science Advances (inferred from DOI prefix 10.1126/sciadv; not verified by API) | Core precedent for **H1**: disease-associated TCR **subsequence motifs** recovered from blood and re-found in an independent pancreatic lymph-node cohort; HLA risk alleles restrict repertoires (⇒ HLA is a first-order confounder). |
| 2 | Malca O, Zilberberg A, Efroni S. Machine Learning of Personal Repertoires From Public T Cell Receptors. 2026 | 42504034 | PMC13402767 | 10.1111/imr.70145 | Immunological Reviews (corroborated: title/journal match the cited review in `background/biological_background_v1.md`) | Core for **H3/H4**: public TCRβ as the shared coordinate system; publicness is a cohort-scale statistic; 1.5-billion-sequence meta-repertoire; rarefaction bending; ~0.014% of unique aa CDR3s are super-public but carry 8.45% of observation mass; HLA/age/sex/platform confounders. |
| 3 | Kalesnik Y, Krawczyk D, Pietrzak M, Seweryn M. HELP-TCR: Harmonized Explainable Language Processing Toolkit for T Cell Antigen Receptor Repertoires. 2026 | 42644114 | PMC13505571 | 10.34133/csbj.0117 | not verified | Core for **H2/H1**: within-sample **position-specific distributions of single amino acids and amino-acid pairs** as explainable features; AUC 0.96 on a **bootstrapped** grid vs DeepTCR 0.76 — i.e. the feature class is viable, but the reported performance is on augmented data and must not be transferred as an expected effect size. |
| 4 | Vandoren R, Van Deuren V, Affaticati F, Gielis S, Laukens K, Meysman P. Machine Learning for TCR Repertoire Epitope Annotation and Pattern Discovery. 2026 | 42473046 | PMC13381816 | 10.1111/imr.70143 | Immunological Reviews (corroborated by `biological_background_v1.md`) | Framing: top-down repertoire-level signals (similarity, enrichment, convergence) enable discovery without epitope knowledge but are **"sensitive to technical noise and biological confounding"** — supports treating H3/H4 as serious competitors. |
| 5 | Borges P, Vaz de Freitas M, Yoo J, et al. Mapping the TCR landscape: computational tools empowering translational immunology and therapy design. 2026 | 42315254 | PMC13289238 | 10.1136/jitc-2025-014184 | Journal for ImmunoTherapy of Cancer (inferred from DOI prefix 10.1136/jitc; not verified by API) | Framing: clustering/similarity pipelines for repertoire shifts; specificity prediction requires data beyond β-chain CDR3 — supports the interpretation-limit table. |

---

## Traceability of individual claims in `hypotheses.md`

| Claim in hypotheses.md | Source | Nature of evidence |
|---|---|---|
| Disease labels can be associated with **sub-sequences** rather than whole clonotypes | [1] | Published, disease-specific, HLA-typed cohort; not this dataset |
| HLA risk alleles restrict TCR repertoires | [1] | Published |
| Publicness/sharing scales with cohort size and depth | [2] | Published meta-analysis statistic (N = 7,943) |
| A tiny minority of sequences can carry disproportionate observation mass | [2] | Published |
| HLA, age, sex, sequencing platform are structural confounders | [2] | Published (review statement) |
| Position-specific aa and aa-pair distributions can classify repertoires | [3] | Published, but on bootstrapped sequences |
| Top-down repertoire signals are sensitive to technical noise | [4] | Published review statement |
| CDR3β alone cannot establish specificity | [5] + background §2, §12 | Published / given background |
| Anchor k-mers are V/J-usage proxies, not junctional | **Background domain knowledge, not literature-verified in this session** | Structural reasoning from CDR3β anatomy (5′ V-encoded Cys, 3′ J-encoded aromatic anchor). Flagged as reasoning, not a citation. |
| Depth proxies (unique count, duplicate fraction, k-mer entropy) can be computed from raw rows | **Inference from the data contract** | Not a literature claim |

---

## Limitations of this literature work

1. Query budget (3) was consumed; two queries were wasted on poorly targeted wording
   (breadth of "diversity"/"confounder" in Europe PMC full text). A more efficient second
   query would have been, e.g., a title/abstract-restricted search on
   `TITLE_ABS:"repertoire" AND TITLE_ABS:"rarefaction"`. Recommend this only if the
   Coordinator re-authorises a search.
2. No dedicated methodological citation for sequencing-depth bias in diversity estimation
   was obtained. Depth arguments therefore rest on one verified review abstract [2] plus
   the data contract, and are phrased as *unexcluded alternatives* rather than established
   magnitudes.
3. Journal names for [1], [3], [5] are inferred from DOI prefixes and are explicitly marked
   unverified. Only [2] and [4] have journal corroboration from the supplied background.
4. All five sources concern real human repertoires with covariates that this pilot does not
   have. None predicts an effect size, direction, or motif identity for an **unknown label**
   in 100 repertoires. They motivate hypotheses; they do not support any finding.

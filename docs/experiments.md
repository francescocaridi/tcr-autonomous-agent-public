# Experimental Development and Evaluation

## 1. Evaluation objective

The experimental development investigates whether autonomous
AI agents can formulate scientific hypotheses, design and
execute analyses, critically assess evidence, correct errors
and decide on subsequent scientific investigations.

The experiments represent successive development stages
of a research prototype, rather than a controlled benchmark
of competing agent architectures.

Model configurations, datasets, scientific instructions,
available tools and resource budgets changed over time.

## 2. Dataset overview

| Dataset | Repertoires | Purpose |
|---|---:|---|
| DS1 pilot and benchmark | 100 (50 positive, 50 negative) | Initial framework development and evaluation |
| DS1 expanded discovery | 320 (160 positive, 160 negative) | Larger-scale autonomous investigation |
| DS1 reserved holdout | 80 | Reserved independent evaluation, not used in the subsequent investigations |
| DS8 | 908 (298 positive, 610 negative) | Full real-world type 1 diabetes cohort |

All datasets originate from AIRR-ML-25.

DS1 labels must not be interpreted as equivalent to the
clinical T1D labels in DS8.

The complete DS8 input contains:

- 908 repertoires.
- 93,636,523 repertoire rows.
- 51,929,548 distinct amino-acid junction sequences.
- 298 T1D cases.
- 433 label-negative first-degree relatives.
- 46 label-negative second-degree relatives.
- 131 unrelated controls.

Available fields include amino-acid junction sequences,
V/D/J calls, template counts, demographic information
and HLA metadata.

Family identifiers, ancestry, verified batch identifiers
and antigen-specificity annotations are unavailable.

The clinical study-group field reveals the disease label
and must not be used as a T1D prediction feature.

## 3. Manual pilot and prescribed single-agent analysis

The manual pilot established initial analytical approaches:

- Global repertoire characteristics.
- Exact sequence sharing and enrichment.
- Short amino-acid k-mer representations.

Experiment 0.1 subsequently evaluated autonomous reproduction
of a prescribed analysis without access to the previous
implementation or results.

The agent reproduced an analysis of 21 global features
using 19,999 permutations.

No feature remained significant after Holm correction.

This experiment demonstrated autonomous implementation and
execution of a specified analysis. It did not yet evaluate
unrestricted scientific hypothesis generation.

## 4. Exploratory single-agent experiments

The original single-agent framework used OpenCode, DeepSeek
and a Docker-based execution environment.

| Experiment | Scientific context | Main outcome or limitation |
|---|---|---|
| 0.2A | Web access permitted | Five cycles; sharing-based prediction affected by transductive preprocessing |
| 0.2B | No web access | Invalid evaluation using test labels in score construction |
| 0.2D2 | Seven local scientific papers | Nominal sharing signal; no BH-significant candidate; incomplete reporting |
| 0.2C | Local literature and Europe PMC access | One completed cycle within the allocated step budget |

The experiments demonstrated autonomous hypothesis
generation, code implementation and scientific tool use.

However, they also exposed substantial limitations:

- Insufficient separation between analysis and criticism.
- Statistical and prediction errors.
- Transductive preprocessing.
- Incomplete scientific reporting.
- Inefficient allocation of execution steps.

Scientific web calls were not observed in the relevant
web-enabled runs. The benefit of web access could therefore
not be measured.

These observations motivated the transition to a
specialized multi-agent architecture.

## 5. Early multi-agent development

### V0: Role specialization

The original multi-agent architecture introduced four roles:

- Coordinator.
- Biology.
- Statistics.
- Reviewer.

The Reviewer could inspect scientific methods and artifacts
without modifying the analysis.

Early runs demonstrated critical review but insufficient
remaining budget for substantive corrections.

### V1: Review and correction

V1 expanded the review budget and introduced a more explicit
review-correction-re-review workflow.

In one completed correction sequence, the Reviewer identified
a mismatch between the observed cross-validation statistic
and its permutation null.

Statistics recomputed 2,000 matched permutations.
The Reviewer subsequently inspected the correction.

For the exact-sequence hypothesis:

- Top-10 sequence classifier AUC: approximately 0.593.
- Matched permutation p-value: 0.079.
- Holm-adjusted p-value: 0.238.

No confirmed disease signature was established.

The methodological contribution was the observed ability
to identify and correct a substantive statistical problem.

This was not an independent computational reproduction
by the Reviewer.

### V2: Extended scientific autonomy

V2 introduced the Claude Code runtime and increased the
scope of autonomous scientific investigation.

Computational feasibility checks were strengthened after
execution failures involving expensive calculations.

The completed V2 investigation used 320 DS1 discovery
repertoires, excluding the reserved holdout.

It completed three scientific cycles and nine delegations.

An exploratory post-hoc analysis identified a Hamming-1
cluster of 38 sequence variants present in:

- 47 positive repertoires.
- 6 negative repertoires.

The reported association was strong, but the result was
adaptively selected and not independently validated.

The possibility of dataset-construction effects, technical
artifacts and biological structure remained unresolved.

## 6. V3 DS1: Fixed benchmark evaluation

The V3 benchmark returned to a fixed dataset of
100 repertoires, balanced between positive and negative labels.

The framework was frozen to evaluate the scientific
investigation process under fixed input conditions.

Four scientific cycles and six primary tests were completed.

| Test | Nominal p-value |
|---|---:|
| P1 | 0.3330 |
| P2 | 0.1375 |
| P3 | 0.0450 |
| P4 | 0.2207 |
| P5 | 0.1499 |
| P6 | 0.1474 |

No primary result remained significant after Holm correction.

The investigation demonstrated iterative scientific
reasoning, methodological refinement and checkpoint-based
continuity across interrupted execution sessions.

The benchmark had already been explored adaptively.
It was not an independent validation dataset.

## 7. Transition to the complete DS8 cohort

The move to DS8 increased the scientific and computational
scope of the framework.

The original dataset was mounted read-only and provided
in its entirety, with derived representations created
separately where scientifically justified.

Additional infrastructure supported:

- Dataset-specific data contracts.
- Verified dataset manifests.
- Version-aware checkpoints.
- Restoration of previous investigation artifacts.
- Cumulative scientific budgets.
- Persistent investigation provenance.

DS8 introduces substantial confounding and dependence risks,
including differences in age, HLA and repertoire depth.

The presence of relatives among the negative repertoires
creates additional limitations for cross-validation,
permutation tests and confidence intervals.

## 8. V3 DS8: Depth-first investigation

Investigation ID:

`20261203T170926Z_ma_scientific_2265`

The investigation emphasized targeted methodological
development, computational feasibility and sensitivity.

It executed five scientific cycles, with 23 recorded
delegation attempts: 14 completed and nine incomplete.

The final cycle was not fully reviewed and no complete
final scientific report was produced.

This investigation highlighted the risk of allocating
excessive resources to methodological refinement before
exploring distinct scientific alternatives.

The observation motivated a revised exploration strategy.
It does not establish that depth-first investigation
is generally inferior.

## 9. V4 DS8: Broad exploration and selective refinement

Investigation ID:

`20261205T005502Z_ma_scientific_20929`

Final run:

`20261206T100241Z_ma_scientific_39105`

V4 encouraged early exploration of scientifically distinct
representations, followed by selective refinement.

Five scientific cycles were completed and reviewed.

| Cycle | Scientific focus |
|---|---|
| 1 | Global repertoire properties and amino-acid composition |
| 2 | Exact sequence sharing |
| 3 | Sequence-similarity families |
| 4 | Aromatic composition within V/J/length strata |
| 5 | Comparisons accounting for demographic and immunogenetic structure |

The agents identified a modest aromatic-composition
association and substantial structure related to age
and HLA.

Sequence-sharing and sequence-family associations were
attenuated under relevant adjustment procedures.

No independently validated T1D-specific sequence
signature was established.

An important methodological correction concerned the
calibration of a likelihood-ratio test. Following review,
its reported adjusted p-value changed from approximately
0.0077 to 0.070 under parametric-bootstrap calibration.

### Operational summary

- Five reviewed scientific cycles.
- 25 of 35 delegation attempts accounted for.
- Six execution sessions.
- 274 final checkpoint artifacts.
- Approximately 5 hours and 47 minutes of cumulative execution.
- Approximately USD 88.54 in API list-price-equivalent cost.

The cost estimate is not a verified billing amount.

## 10. V4 DS8 K-mer Guided

Investigation ID:

`20261210T200828Z_ma_scientific_1451`

Final run:

`20261212T022500Z_ma_scientific_11687`

Frozen framework commit:

`4e7b64d`

### Researcher guidance

The researcher supplied an initial scientific direction:
investigate k-mer representations, particularly short
contiguous motifs such as 3-mers.

The agents retained autonomy over hypothesis formulation,
representation construction, statistical methods,
follow-up investigations and scientific interpretation.

Structured shared scientific memory was also introduced
in this configuration.

### Scientific progression

| Cycle | Scientific focus |
|---|---|
| 1 | Global 3-mer composition, localization and HLA redundancy |
| 2 | Sparse 4-mer burden and multi-template compartments |
| 3 | Rare motifs, HLA interactions and HLA-imprint scores |
| 4 | Reviewer-driven corrections, HLA attribution and within-V composition |
| 5 | First-degree relatives versus unrelated controls among label-negative repertoires |

### Main quantitative findings

| Analysis | Result |
|---|---|
| Central 3-mers beyond age, sex and depth | Delta AUC +0.039 |
| Central 3-mers beyond demographic covariates and basic HLA markers | Delta AUC +0.0047 |
| Central 3-mers beyond richer HLA representation | No convincing additional gain |
| HLA-imprint score relative to marginal T1D gain | Increment ratio approximately 1.0 |
| Multi-template compartment | No evidence of compartment-specific marginal information |
| HLA-restricted 3-mer structure | No convincing additional predictive contribution |
| Rare 4-mer scan | No individually FWER-significant motif |
| CTRL versus FDR | Delta AUC +0.0153; confidence interval includes zero |
| CTRL versus FDR beyond HLA | Delta AUC -0.0019 |

The HLA-imprint increment ratio is descriptive.
It does not estimate causal mediation or explained variance.

The within-V analysis found an association between HLA
carriage and central 3-mer composition that was not
reducible to V-gene usage alone.

Richer germline-usage descriptors captured much of this
association, and the class I comparator was also positive.

The agents reported both the supported classification under
the pre-specified execution addendum and the partially
supported classification under the literal original plan.

No disease-specific motif or sequence was established.

### Scientific interpretation

Central 3-mer composition contains marginal predictive
information associated with T1D in DS8.

Much of this information overlaps with HLA-associated
repertoire structure.

The investigation does not distinguish genotype-shaped
repertoire composition from HLA-associated disease responses,
shared family germline, ancestry or correlated recruitment
effects.

Failure to detect additional predictive information is
not proof that no additional disease-associated signal exists.

### Operational summary

- Five scientific cycles executed and reviewed.
- 35 of 35 delegation attempts accounted for.
- Seven execution sessions, including interrupted attempts.
- 314 final checkpoint artifacts.
- Approximately USD 80.70 in API list-price-equivalent cost.
- Final execution status: successful.
- No further computations pending at closure.

All 308 inherited checkpoint artifacts were unchanged
in the final checkpoint transition.

Final checkpoint SHA256:

`55fcb0d71d685770cba5af41fc1e818ac00c354e687b26d614d1fab4608d6a62`

The final report is stored locally under the final run:

`results/coordination/final_scientific_report_11687.md`

## 11. Observed methodological corrections

| Investigation | Problem or limitation | Response |
|---|---|---|
| Single-agent 0.2B | Test-label-dependent prediction score | Identified during researcher-side audit |
| Multi-agent V1 | Inconsistent observed and null statistics | Matched permutation analysis recomputed |
| V2 | Computational infeasibility | Improved feasibility requirements |
| V4 DS8 | Likelihood-ratio test calibration | Parametric-bootstrap recalibration |
| V4 K-mer Guided | Sparse-motif stacking issue | Nested cross-fitting |
| V4 K-mer Guided | Kernel residualization error | Corrected projection procedure |
| V4 K-mer Guided | Multi-template comparison incomplete | Depth-matched singleton comparison |
| V4 K-mer Guided | Overstated HLA attribution | Reviewer-driven interpretation corrections |

These examples demonstrate observed error detection
and correction, not a guarantee of statistical validity.

Some corrections were initiated by agents, while others
were motivated by researcher-side audits or framework
development decisions.

## 12. Adaptive orchestration and scientific memory

The final guided investigation experienced repeated
provider rate-limit interruptions.

Several specialist handbacks were not archived before
the Coordinator session ended.

In the last continuation, the Coordinator autonomously
selected sequential Reviewer delegations with immediate
archiving rather than another parallel review batch.

All three final Reviewer delegations completed.

The shared scientific memory supported continuity,
but limitations remained:

- Incomplete reconciliation of previous delegation outcomes.
- Obsolete status entries in some state sections.
- Conservative accounting of uncertain delegation attempts.
- Missing archived reports despite handbacks being
  recoverable from host-side event logs.

A delegation attempt, an observed tool invocation,
a completed specialist response and an archived report
are distinct operational events.

Their counts must not be treated as interchangeable.

## 13. Comparison of the final investigations

| Characteristic | V3 DS8 | V4 DS8 | V4 K-mer Guided |
|---|---|---|---|
| Dataset | DS8 | DS8 | DS8 |
| Repertoires | 908 | 908 | 908 |
| Strategy | Depth-first | Broad then selective | Human-guided |
| Cycles executed | 5 | 5 | 5 |
| Final review coverage | Incomplete | Complete | Complete |
| Delegation attempts accounted for | 23 | 25 | 35 |
| Final report | No | Yes | Yes |
| Structured shared scientific memory | No | No | Yes |
| Independently validated disease signature | No | No | No |

The comparison is descriptive.

The effect of human guidance cannot be isolated from
the introduction of shared scientific memory, stochastic
agent behavior and operational interruptions.

The number of artifacts, cost and delegation attempts
are not direct measures of scientific quality.

## 14. Researcher-side evaluation

The human researcher designed and implemented the
framework, defined scientific constraints, managed
execution and continuation, inspected evidence and
evaluated observed limitations.

The agent-generated scientific analyses are distinguished
from independent researcher-side analyses.

A separate integrated predictive follow-up was performed
on representations from the original V4 DS8 investigation.

That work was not produced by the autonomous framework
and did not constitute independent validation.

The final audits were selective document, code and
artifact inspections, not complete numerical reproduction
of every historical analysis.

Original agent reports and scientific artifacts are
preserved without rewriting their conclusions.

## 15. Overall evaluation

The project provides evidence that specialized AI agents
can conduct substantial iterative scientific investigations
under researcher-defined constraints.

Observed capabilities include:

- Autonomous hypothesis generation.
- Scientific method selection.
- Implementation and execution of statistical analyses.
- Critical review and methodological correction.
- Persistent scientific coordination.
- Adaptive allocation of specialist effort.
- Reporting of negative and inconclusive results.

Observed limitations include:

- Statistical and interpretative errors.
- Incomplete computational verification.
- Dependence on available provider resources.
- Imperfect memory reconciliation.
- Researcher-managed operational recovery.
- Absence of independent biological validation.

The experiments do not establish superiority over a
matched single-agent baseline or isolate the causal
benefits of individual architectural components.

The experimental phase concluded on 12 December 2026.

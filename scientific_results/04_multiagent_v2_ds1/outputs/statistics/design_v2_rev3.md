# Design v2 rev3 (Statistics) - pre-registration of exploratory cycle 3
Written BEFORE any cycle-3 statistic was computed (only the cycle-2 design/scripts/outputs were re-read). design_v2*.md, rev1, rev2 are unchanged.
EXPLORATORY (100/320 repertoires seen in an earlier exploration; discovery data only; donor/HLA/batch unmodelled). ASSOCIATION ONLY.
Statistical unit = repertoire (n=320, 160/160). Presence = junction_aa string present in the repertoire file (row repeats ignored; no abundance).

## Question
Cycle 2 found, post hoc, one Hamming-1 cluster (38 distinct sequences around CASSLALDPTKSSYEQYF; 53 carriers: 47 pos / 6 neg; in-sample p=2.6e-10;
FWER of min-p 0.0005 by permutation of the identical max statistic). Is this reproducible structure within the discovery data, or a selection
artifact? NOTE (stated in advance): if the same cluster is chosen in the training folds every time, the pooled held-out table equals the full
table, so test (a) will largely re-express the full-data max-stat result under an honest train-select / held-out-test split with its own permutation
calibration. Its added information is (i) selection stability and (ii) per-fold held-out direction consistency. It is NOT independent confirmation.

## (a) Honest in-fold test (PRIMARY for cycle 3)
- Hypothesis set (label-free, formed once on all distinct sequences of all 320 repertoires; labels never used): the 5,178 Hamming-1 single-linkage
  components with >=2 distinct members and >=8 carrier repertoires (cache work/statistics/r2_cache/clusters_all_k8.npz; identical to cycle 2).
  Label-free transductive clustering is accepted (no labels involved).
- For split seed s in {0,1,2,3,4}: StratifiedKFold(5, shuffle=True, random_state=s). In each fold: on the 256 TRAINING repertoires (128/128) compute the
  doubled-min-tail Fisher p (r1_lib.ptable(256,128)) for every candidate cluster; select the single cluster with minimum training p (ties: larger
  training carrier count, then lower index). Direction d=+1 if training pos-fraction among carriers > 0.5, else -1.
  Held-out (64 repertoires, 32/32): carriage c_i = 1 if repertoire i carries any member of the selected cluster.
- ONE pre-specified test per (seed, fold) pooled per seed: Z_s = sum_f d_f (k1_f - k_f/2) / sqrt(sum_f k_f (64-k_f)/(4*63)), where k_f = held-out carriers,
  k1_f = held-out carriers that are positive (hypergeometric mean/variance under no association, n=64, n1=32). Folds with k_f=0 contribute 0.
  PRIMARY statistic Zbar = mean over the 5 seeds of Z_s. One-sided (excess of enrichment in the training-chosen direction).
- Calibration: labels permuted (unrestricted; seeds 70000+b) through the WHOLE pipeline (selection + splits regenerated from the permuted labels with
  the same split seeds); p = (1+#{Zbar_null >= Zbar_obs})/(B+1). B = 2000 if one full pipeline unit is cheap (unit timed first; run only if total <= 40 min).
  SECONDARY calibration: permutation within n_unique tertiles (rank-based, 3 equal groups; seeds 80000+b); decision rule as cycle 2: call it supported
  only if both p <= 0.05 (single primary test of cycle 3, alpha = 0.05, one-sided); disagreement = "possibly depth/size confounded".
- Companion (descriptive): mean over seeds of the pooled OOF AUC of the signed carriage score (d_f * c_i; ties 0.5) with its permutation null (same
  permutations); selection stability = for each seed/fold the id of the chosen cluster; fraction of the 25 fold-fits selecting the cluster that is top in
  the full data; number of distinct clusters selected; per-fold held-out table (k_f, k1_f) and number of folds in which held-out direction agrees with
  training direction.
- Evidence supporting: p_perm <= 0.05 in both calibrations AND chosen cluster held-out direction agrees in most folds. Evidence weakening: null-like Zbar,
  unstable selection, or the held-out signal carried by one or two folds.

## (b) Descriptive anatomy of the top cluster (NO inference verdict; reference distributions are descriptive)
Members: all 38 distinct sequences (re-derived by Hamming-1 BFS on the full graph, checked against cycle 2 counts 53/47/6). Reported:
(1) the graph (most-carried member as hub; Hamming distance of each member to the hub; whether all members are hub neighbours); per-position number of
distinct substituted members and amino-acid changes (relative to the hub); (2) per-member carrier counts and distribution of members across repertoires;
(3) distinct members per carrier repertoire; repertoires carrying >=2 members and the Hamming distance between co-carried members; whether co-carried
sets include the hub; (4) pairwise Jaccard (on distinct sequences, excluding the 38 cluster members) among the 53 carriers vs carrier/non-carrier and
non-carrier pairs, and vs B=2000 random 53-repertoire subsets (a: unconstrained, b: same label composition 47 pos/6 neg, c: same n_unique-tertile composition
as the carriers). Variant: Jaccard restricted to sequences present in >=3 repertoires. Descriptive percentiles only; (5) n_unique of carriers vs non-carriers.
Context (label-free counts, all components with >=2 members): number of components with size >= 20, 30, 38 and carrier count >= 8, 20, 40, 53; and, for
tested clusters (k>=8), the in-sample p and positive fraction of those with size>=20 & k>=30, and the number with in-sample p < 1e-3 and < 1e-4.

## (c) Secondary (descriptive): signal after removing the top cluster
Remove that cluster from the F3 family (5,177 left). Observed min-p (doubled-min-tail Fisher on all 320) and its FWER by permutation of the same max
statistic (min p over the remaining clusters): unrestricted B=2000 (seeds 90000+b) and n_unique-tertile (seeds 100000+b). Same for F1 exact sequences
(24,339 sequences with >=8 carriers; none of the cluster members is in this set) and for the union F1 + (F3 minus top) as one family. Also repeat T3 (count of
p<0.01) without the top cluster was already done in cycle 2 (p_perm 0.738) and is not repeated. FWER p = (1+#{min p_null <= min p_obs})/(B+1).

## Fixed before results
All thresholds, tie rules, statistics, B, seeds, calibrations, descriptive outputs listed above. Nothing varied after seeing results; extras are labelled
descriptive. Scripts: work/statistics/r3_*.py ; outputs results/statistics/r3_*.
Seeds: split seeds 0-4; permutation 70000+b, 80000+b (a); 90000+b, 100000+b (c); subset-sampling default_rng(110000+b) (b).

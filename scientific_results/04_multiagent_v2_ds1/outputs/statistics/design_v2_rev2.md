# Design v2 rev2 (Statistics) - pre-registration of exploratory cycle 2
Written BEFORE any cycle-2 statistic was computed. Only label-free counts were inspected for feasibility
(work/statistics/r2_counts.py: distinct sequences 6,026,993; >=2 carriers 829,760; >=3: 246,574; >=8: 24,339; >=16: 7,224).
Supersedes nothing; design_v2.md and design_v2_rev1.md are kept unchanged. Everything is EXPLORATORY (100/320 repertoires seen in an earlier
exploration; donor/HLA/batch/cohort unmodelled), ASSOCIATION ONLY. Statistical unit = repertoire (n=320, 160/160). Labels are repertoire-level.

## Rationale
Cycle 1 (stringent in-fold BH, Tarone-filtered) was valid but low-sensitivity: only sequences with >=16-17 carriers could ever be selected, the
primary statistic sat at exactly AUC 0.5 in ~86% of null runs. Cycle 2 asks the same question (is there any one-sided carriage structure in
exact or near-exact junction_aa sequences?) with omnibus statistics that need no selection step and accept sequences with >=8 carriers.
Cost: lower specificity per sequence, calibrated entirely by label permutation of the identical statistic.

## Families (Bonferroni alpha = 0.05/3 = 0.016667 per family; one primary p per family)
### F1 non-CV omnibus association on exact sequences
- Candidate set (label-free): distinct junction_aa strings present in >=8 of the 320 repertoires (24,339). Presence = string appears in the
  repertoire file (row repeats ignored; no abundance inferred).
- Per-sequence test: two-sided Fisher-type p = min(1, 2*min(hypergeometric upper tail, lower tail)) (doubled min-tail, same as cycle 1) from
  (k carriers, k1 among positives).
- PRIMARY statistic T1 = #{sequences with p < 0.01}. Descriptive companions: S = sum(-log p), HC (higher criticism over sorted p, i/m<=0.5).
- Calibration: B = 2000 unrestricted label permutations (rng seeds 20000+b); the identical statistic is recomputed (carrier counts are invariant under
  permutation, so the candidate set does not change). p_perm = (1 + #{T1_perm >= T1_obs}) / (B+1) (one-sided: excess association; ties count as >=).
- n_unique confounding: SECONDARY calibration = permute labels within n_unique tertiles (same B, seeds 30000+b). PRE-SPECIFIED decision rule: F1 is
  called supported only if both unrestricted and tertile-stratified p <= alpha/3; if they disagree the result is labelled "possibly depth/size confounded".
  Also reported: Spearman and AUC of label vs n_unique.
### F2 lenient in-fold selection CV
- Fixed pipeline (no tuning): StratifiedKFold(5, shuffle, random_state=s) for s in {0,1,2,3,4}. In each training fold: sequences with >=8 carriers
  among the training repertoires (this implies >=8 globally, so the matrix is restricted to the 24,339 sequences), doubled min-tail p computed on the
  training fold (n=256, n1=128) , select p < 0.01 (no BH), sign = + if k1/k > n1/n else -. Score of a held-out repertoire = sum of signs of selected
  sequences it carries (sign-count). Nothing selected -> score 0 (counted).
- PRIMARY statistic = mean over the 5 split seeds of the pooled out-of-fold AUC (sklearn roc_auc_score, ties 0.5).
- Null: B = 500 label permutations (seeds 40000+b); identical pipeline incl. regenerated stratified splits on the permuted labels; report null
  mean/SD/quantiles (mean may be < 0.5). p = (1+#{null >= obs})/(B+1). Time one unit first; run only if total <= 60 min.
- SECONDARY (descriptive): same with labels permuted within n_unique tertiles; Spearman of OOF score vs n_unique (only if non-constant).
### F3 Hamming-1 similarity clusters
- Label-free single-linkage clusters: same length, Hamming distance exactly 1, over the pooled distinct sequences. Pre-specified sequence set: ALL
  distinct sequences (6.03M) if clustering finishes within ~20 minutes and ~5 GB (method: for each length and position, hash of the sequence with
  that position masked, sort, connect members of equal-hash groups, scipy connected_components; edges verified by exact Hamming computation).
  Fallback (decided now, used only if infeasible): sequences with >=2 carriers (829,760). Justification: singletons can bridge public sequences;
  restricting would remove bridges, so all sequences are preferred if cheap.
- A repertoire carries a cluster if it contains any member. Candidate clusters: >=2 distinct member sequences (single-sequence clusters are
  F1's domain) AND carried by >=8 repertoires. Primary statistic T3 = #{candidate clusters with p<0.01} (same p definition); B = 2000 permutations
  (seeds 50000+b); same tertile-stratified secondary and decision rule. Report number of clusters/hypotheses, cluster-size distribution, giant
  component. Dependence caveat: clusters share carriers and sequences are chained, so tests are positively dependent; the permutation null accounts
  for this for T3 itself but T3 and T1 are not independent.

## Fixed before looking at results
All thresholds (k>=8, p<0.01), the p definition, scores (sign-count), seeds, B, the statistic choice, tertile definition (rank of n_unique, 3 equal
groups), alpha split, the decision rule, F3 set and fallback, candidate-cluster rule. Nothing will be varied after seeing results; any extra
variant is labelled descriptive and not used for the verdict.

## Interpretation rules
Support for a family: primary p_perm <= 0.016667 and (F1,F3) the stratified p also <= 0.016667. Otherwise "no evidence at this sensitivity". A null
does not exclude low-penetrance or rarer (<8 carrier) sequence structure. Even support would mean repertoire-level association, not antigen
specificity or mechanism, and would still be exploratory.

## Seeds
Permutation seeds: F1 20000+b (unrestricted), 30000+b (tertile); F2 40000+b (+ 45000+b tertile); F3 50000+b, 60000+b (tertile). Split seeds 0-4.
Scripts: work/statistics/r2_*.py; outputs results/statistics/r2_*.

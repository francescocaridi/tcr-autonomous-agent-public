# D13 plan ADDENDUM — POST-HOC diagnostics (written after the frozen scan + characterisation, before running them)

Status: post-hoc, exploratory, labelled as such. Frozen readouts (D13_scan_results.json, D13_characterisation.json) stand unchanged.

Observed triggers: (a) bulk shift of rare-motif Z (S-A Mbar_rare 0.077, p=0.021) was barely attenuated by the frozen S-B
(rich_resid median split; 15%); (b) frozen O5 robust-z for pairwise sharing is degenerate (mostly-zero counts -> MAD tiny;
84k "outlier" pairs) and therefore uninterpretable; (c) O6 differences vs R1 may be induced by selection itself and need the
selection-matched reference R3 (only O1 had R3 in the frozen plan).

PH1 Tail excess: number of scan motifs with Z_SA >= 3, 3.5, 4 and <= -3, -3.5, -4 (all and rare) real vs the first 2,000 S-A
    permutation columns (same seed 2026121310 -> identical permutations).
PH2 Finer depth adjustment: strata = age band x sex x global log n_rows DECILE (instead of tertile); Mbar_rare, Mbar_all,
    max|Z|, HVVW/top-motif Z; P=2,000 (seed 2026121320). Question: is the bulk shift residual within-tertile depth?
PH3 Pairwise sharing redone with Poisson upper-tail p per pair (S_ab ~ Poisson(E_ab), rank-1 E as frozen); pairs with
    p < 0.05/411,778 counted and the top pairs listed; fraction of CS_enr_rare carrier pairs among them.
PH4 O6 calibration: within-(pseudo-)negative Spearman of N_i with rich_resid / age / log n_rows / frac templates==1 for the 200
    R3 null-selected top-30 rare sets (with their permuted labels) vs CS_enr_rare and TOP30-by-real-Z.
PH5 Specific check of identical witness triples flagged by Biology (PMKW/HDFE, AVWY/DTWV): carrier-set Jaccard and shared
    carrying junctions.

## Second post-hoc block (appended 11:30Z after PH1-PH5 outputs; before running PH1b/PH6)
Trigger: PH1 showed an upper-tail excess under S-A (Z>=3.5: 50 vs null mean 20.8) while PH2 showed the bulk shift vanishes
with depth-decile strata; HVVW was the only top motif whose Z did not attenuate (4.50 -> 4.83, pFWER 0.083).
PH1b Tail counts (Z >= 3, 3.5, 4 and <= -3, -3.5, -4; all and rare) under the depth-decile strata, same 2,000 permutations as
     PH2 (seed 2026121320); top-15 motifs by depth-decile Z with carrier counts.
PH6 Descriptive profile of HVVW (top motif in S-A, S-B and depth-decile scans): carriers by negative subgroup (descriptive),
     DR3/DR4/DQ8/DQ2/DQB1*06:02 carriage among carriers (negatives and T1D), stratified Z with depth-decile strata x DR3/DR4
     group and per-motif permutation p (P=10,000, seed 2026121321; unadjusted, descriptive; motif chosen post hoc as the
     scan maximum), V family / J / length / templates of carrying junctions; age and depth percentiles of carriers.

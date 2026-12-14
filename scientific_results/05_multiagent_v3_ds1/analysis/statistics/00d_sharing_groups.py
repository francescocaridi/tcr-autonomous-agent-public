#!/usr/bin/env python
"""
00d_sharing_groups.py -- label-free test of block (latent-group) structure in
rare-sequence sharing, using the matrices saved by 00c.

Checks:
  - Graph G: edge if O/E > 2 for incidence-2 sharing (degree-corrected).
    Density, global clustering coefficient (transitivity) vs density
    (an Erdos-Renyi graph has transitivity ~= density; block structure gives
    transitivity >> density), per-repertoire strong-partner counts.
  - Number of residual eigenvalues above the degree-preserving-null maximum.
  - Average-linkage hierarchical clustering on d = -log(O/E) (pseudocount),
    cluster size distribution at several cuts; also within-cluster mean O/E.
These are exploratory/descriptive; cluster counts depend on arbitrary cuts.
Labels are NOT read or used. Appends a supplement section to the auto report.
Run order: 00_data_audit.py -> 00b -> 00c -> 00d.
"""
import json
import os

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

OUT_DIR = "/workspace/results/statistics/00_data_audit"
z = np.load(os.path.join(OUT_DIR, "rare_sharing_matrices.npz"))
rep_ids = z["repertoire_id"]
O = z["O_incidence2"].astype(float)
R = z["residual_incidence2"]
n = O.shape[0]
iu = np.triu_indices(n, 1)
with open(os.path.join(OUT_DIR, "rare_sharing_structure.json")) as fh:
    s00c = json.load(fh)
with open(os.path.join(OUT_DIR, "data_audit_supplement.json")) as fh:
    s00b = json.load(fh)
null_max_top = s00c["incidence2_degree_preserving_null"]["null_top_eigenvalue"]["max"]

# recover E from residuals: R = (O-E)/sqrt(E)  ->  solve for E per pair
# sqrt(E)^2 + R sqrt(E) - O = 0  -> sqrt(E) = (-R + sqrt(R^2 + 4 O)) / 2
r, o = R[iu], O[iu]
sqrtE = (-r + np.sqrt(r ** 2 + 4 * o)) / 2
e = sqrtE ** 2
assert np.allclose((o - e) / np.sqrt(e), r)
ratio = np.zeros((n, n))
ratio[iu] = o / e
ratio = ratio + ratio.T

adj = (ratio > 2).astype(int)
np.fill_diagonal(adj, 0)
density = adj[iu].mean()
A3 = adj @ adj @ adj
triangles6 = np.trace(A3)
deg = adj.sum(1)
triples2 = (deg * (deg - 1)).sum()
transitivity = float(triangles6 / triples2) if triples2 else float("nan")

ev = np.linalg.eigvalsh(R)
n_above_null = int((ev > null_max_top).sum())

d = -np.log((ratio + 0.05) / (1 + 0.05))
d = d - d[iu].min()
np.fill_diagonal(d, 0.0)
Z = linkage(squareform(d, checks=False), method="average")
cuts = {}
for k in [2, 3, 4, 5, 6, 8, 10]:
    lab = fcluster(Z, t=k, criterion="maxclust")
    sizes = sorted(np.bincount(lab)[1:].tolist(), reverse=True)
    same = lab[iu[0]] == lab[iu[1]]
    cuts[str(k)] = {"cluster_sizes": sizes,
                    "mean_O_over_E_within": float(ratio[iu][same].mean()),
                    "mean_O_over_E_between": float(ratio[iu][~same].mean()) if (~same).any() else None,
                    "frac_pairs_within": float(same.mean())}

out = {"labels_used": False,
       "strong_sharing_graph_O_over_E_gt2": {
           "density": float(density), "transitivity": transitivity,
           "transitivity_over_density": float(transitivity / density),
           "strong_partners_per_repertoire": {"min": int(deg.min()), "q25": float(np.percentile(deg, 25)),
                                              "median": float(np.median(deg)), "q75": float(np.percentile(deg, 75)),
                                              "max": int(deg.max())},
           "n_isolated_repertoires": int((deg == 0).sum())},
       "n_residual_eigenvalues_above_null_max": n_above_null,
       "null_max_top_eigenvalue": null_max_top,
       "residual_eigenvalues_desc_top12": ev[::-1][:12].tolist(),
       "hierarchical_average_linkage_neglog_OE": cuts}
with open(os.path.join(OUT_DIR, "sharing_groups.json"), "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=1))

# ---- append supplement to the auto-generated markdown report ----
i2 = s00c["incidence2"]
nl = s00c["incidence2_degree_preserving_null"]
dec = s00b["pair_shared_count_by_incidence_stratum"]
nc = s00b["noncanonical_anatomy"]
L = ["", "## Supplement (00b/00c/00d, label-free)",
     "### Decomposition of pairwise shared counts by sequence incidence (mean per pair)",
     "| incidence stratum | n sequences | mean shared/pair | sd | max | share of total |",
     "|---|---|---|---|---|---|"]
for k, v in dec.items():
    L.append(f"| {k} | {v['n_sequences']} | {v['observed_mean']:.1f} | {v['sd']:.1f} | {v['max']} | "
             f"{v['share_of_mean_total_intersection']:.3f} |")
L += ["",
      "### Rare (incidence-2) sharing structure",
      f"- Raw variance/mean of per-pair incidence-2 shared counts: {i2['raw_variance_to_mean_ratio']:.1f} "
      f"(Poisson expectation 1).",
      f"- Degree-corrected Pearson dispersion: {i2['degree_corrected_pearson_dispersion']:.1f}; "
      f"degree-preserving stub-shuffle null ({nl['n_null']} reps, seed {nl['seed']}): "
      f"median {nl['null_dispersion']['median']:.3f}, max {nl['null_dispersion']['max']:.3f}.",
      f"- Residual top eigenvalue {i2['residual_top5_eigenvalues'][0]:.1f} vs null max "
      f"{nl['null_top_eigenvalue']['max']:.1f}; eigenvalues above null max: {n_above_null}.",
      f"- O/E per pair: median {i2['observed_over_expected_quantiles']['median']:.2f}, "
      f"p95 {i2['observed_over_expected_quantiles']['p95']:.2f}, max {i2['observed_over_expected_quantiles']['max']:.2f}; "
      f"fraction pairs O/E>2: {i2['frac_pairs_O_over_E_gt2']:.3f}, O/E<0.5: {i2['frac_pairs_O_over_E_lt0.5']:.3f}.",
      f"- Strong-sharing graph (O/E>2): density {density:.3f}, transitivity {transitivity:.3f} "
      f"(ratio {transitivity/density:.2f}); strong partners per repertoire median {np.median(deg):.0f} "
      f"(range {deg.min()}-{deg.max()}).",
      "- Average-linkage clustering on -log(O/E): " +
      "; ".join(f"k={k}: sizes {v['cluster_sizes']}, within/between mean O/E "
                f"{v['mean_O_over_E_within']:.2f}/{(v['mean_O_over_E_between'] or float('nan')):.2f}"
                for k, v in cuts.items() if k in ("2", "4", "6", "8")),
      "",
      "### Non-canonical junction anatomy",
      f"- Non-canonical rows {nc['n_noncanonical_rows']}: bad start only {nc['bad_start_only']}, "
      f"bad end only {nc['bad_end_only']}, both {nc['bad_both']}.",
      f"- Most common replacement first residue: {list(nc['first_residue_when_start_not_C'].items())[:3]}; "
      f"last residue: {list(nc['last_residue_when_end_not_FW'].items())[:3]}.",
      f"- Rows with length < 8: {nc['n_rows_len_lt8']} (< 5: {nc['n_rows_len_lt5']}).",
      f"- Row order: Spearman(row index, length) median "
      f"{s00b['row_order']['spearman_rowindex_vs_length']['median']:.4f}; adjacent lexicographic order fraction median "
      f"{s00b['row_order']['frac_adjacent_lex_sorted']['median']:.3f} (unsorted ~0.5)."]
with open(os.path.join(OUT_DIR, "data_audit_report.md"), "a") as fh:
    fh.write("\n".join(L) + "\n")
print("[done] appended supplement to data_audit_report.md")

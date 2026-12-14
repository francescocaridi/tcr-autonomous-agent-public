"""D27 step C1.2: freeze the label-free real-data H7 family occupancy structure (NO labels).

Builds h7_core.H7Base on all 100 repertoires (transductive, label-free) and writes NEW files:
  results/statistics/08_cycle4_design/label_free_structure_cycle4.npz (+ .sha256 sidecar)
  results/statistics/08_cycle4_design/label_free_structure_cycle4_info.json
Contents: occupancy O_<comp> (100 x F uint8), shared-member occupancy Osh_<comp> (occupancy by members
with global incidence >= 2; for the pre-declared shared/private diagnostic), and per-family metadata
(defining string, length, incidence, member counts). Metadata logic follows inherited h7_freeze.structure()
(not executed; not modified).  Refuses to overwrite.
"""
import os
import sys
import json
import time
import numpy as np

W4 = "/workspace/work/statistics/08_cycle4"
RES = "/workspace/results/statistics/08_cycle4_design"
NPZ = os.path.join(RES, "label_free_structure_cycle4.npz")
INFO = os.path.join(RES, "label_free_structure_cycle4_info.json")
sys.path.insert(0, W4)
import h7_core as H  # noqa: E402
C3 = H.C3


def main():
    for p in (NPZ, NPZ + ".sha256", INFO):
        if os.path.exists(p):
            sys.exit(f"ABORT: {p} exists")
    t0 = time.perf_counter()
    rep_ids, fnames, reps = H.load_repertoires()
    meta_ids, _ = H.read_metadata_ids()
    assert meta_ids == rep_ids
    b = H.H7Base(reps)
    del reps
    info = {"real_labels_read": False, "base_build_s": time.perf_counter() - t0, "n_unique": int(b.n)}
    Msh = b.M.copy()
    Msh[b.inc < 2] = 0
    # ---------------- ball1 ----------------
    cB = b.colB
    eb, ec = C3.gather_ranges(b.off[cB], b.off[cB + 1])
    g = b.gid_el[eb]
    seg = np.r_[0, np.cumsum(ec)[:-1]]
    # route check: OR over the centroid's masked-key groups reproduces BM
    BMchk = np.bitwise_or.reduceat(b.GM[g], seg, axis=0)
    assert np.array_equal(BMchk, b.BM[cB])
    del BMchk
    GMsh = np.bitwise_or.reduceat(Msh[b.el_str_sorted], b.gstart[:-1], axis=0)
    Osh_B = H.unpack(np.bitwise_or.reduceat(GMsh[g], seg, axis=0))
    del GMsh
    fam_of_el = np.repeat(np.arange(len(cB)), ec)
    mpos, mc = C3.gather_ranges(b.gstart[g], b.gstart[g + 1])
    mem = b.el_str_sorted[mpos].astype(np.int64)
    fam = np.repeat(fam_of_el, mc)
    pair = np.unique(fam * np.int64(b.n) + mem)
    pf, pm = pair // b.n, pair % b.n
    nmem_B = np.bincount(pf, minlength=len(cB))
    npriv_B = np.bincount(pf, weights=(b.inc[pm] == 1), minlength=len(cB)).astype(np.int64)
    # ---------------- red8 ----------------
    cR = b.colR
    RMsh = np.bitwise_or.reduceat(Msh[b.r_members], b.r_start[:-1], axis=0)
    Osh_R = H.unpack(RMsh[cR])
    del RMsh
    mpos, mc = C3.gather_ranges(b.r_start[cR], b.r_start[cR + 1])
    memr = b.r_members[mpos]
    famr = np.repeat(np.arange(len(cR)), mc)
    nmem_R = np.bincount(famr, minlength=len(cR))
    npriv_R = np.bincount(famr, weights=(b.inc[memr] == 1), minlength=len(cR)).astype(np.int64)
    maxinc_R = np.zeros(len(cR), dtype=np.int64)
    np.maximum.at(maxinc_R, famr, b.inc[memr])
    inv_rid = {v: k for k, v in b.rid.items()}
    O_B, O_R = b.O["ball1"], b.O["red8"]
    assert np.all(Osh_B <= O_B) and np.all(Osh_R <= O_R)
    nB, nR = O_B.sum(0), O_R.sum(0)
    assert nB.min() >= H.NLO and nB.max() <= H.NHI and nR.min() >= H.NLO and nR.max() <= H.NHI
    params = {"NLO": H.NLO, "NHI": H.NHI, "CTHR": H.CTHR, "VF": H.VF, "RED8_GROUPS": H.RED8_GROUPS,
              "ball1": "Hamming-1 ball (equal length, any position) around strings with incidence >= 2; members any incidence",
              "red8": "identity after 8-letter reduced alphabet; members any incidence",
              "occupancy": "O[r,f] = 1 if repertoire r contains >= 1 member of family f",
              "Osh": "Osh[r,f] = 1 if repertoire r contains >= 1 member of f with global incidence >= 2",
              "strata_seed_incidence": {"ball1": "centroid incidence: rare 2-4, intermediate 5-29, high >= 30",
                                        "red8": "max member incidence: rare 1-4, intermediate 5-29, high >= 30"},
              "strata_length": "family length: <= 12, 13-14, 15-16, >= 17",
              "built_with": {"h7_core.py": H.sha256_file(os.path.join(W4, "h7_core.py")),
                             "c3_core.py": H.sha256_file(C3.__file__),
                             "d27_d_structure.py": H.sha256_file(os.path.abspath(__file__))}}
    np.savez_compressed(
        NPZ, rep_ids=np.array(rep_ids), O_ball1=O_B, O_red8=O_R, Osh_ball1=Osh_B, Osh_red8=Osh_R,
        ball1_centroid=np.array([b.U[i] for i in cB]), ball1_centroid_inc=b.inc[cB].astype(np.int64),
        ball1_len=b.len[cB].astype(np.int64), ball1_nmem=nmem_B.astype(np.int64), ball1_npriv=npriv_B,
        red8_key=np.array([inv_rid[int(c)] for c in cR]),
        red8_example_member=np.array([b.U[b.r_members[b.r_start[c]]] for c in cR]),
        red8_len=b.len[b.r_members[b.r_start[cR]]].astype(np.int64), red8_nmem=nmem_R.astype(np.int64),
        red8_npriv=npriv_R, red8_maxinc=maxinc_R, params=np.array(json.dumps(params)))
    h = H.sha256_file(NPZ)
    with open(NPZ + ".sha256", "w") as fh:
        fh.write(f"{h}  label_free_structure_cycle4.npz\n")
    # round-trip and label-free consistency checks
    z = np.load(NPZ, allow_pickle=False)
    assert np.array_equal(z["O_ball1"], O_B) and np.array_equal(z["O_red8"], O_R)
    assert [str(r) for r in z["rep_ids"]] == rep_ids
    info.update({"npz": NPZ, "sha256": h, "F_ball1": int(O_B.shape[1]), "F_red8": int(O_R.shape[1]),
                 "matches_D26_feasibility_F": bool(O_B.shape[1] == 69188 and O_R.shape[1] == 54870),
                 "rowsum": {c: {"mean": float(O.sum(1).mean()), "sd": float(O.sum(1).std(ddof=1)),
                                "min": int(O.sum(1).min()), "max": int(O.sum(1).max())}
                            for c, O in (("ball1", O_B), ("red8", O_R))},
                 "frac_occupancy_private_only": {"ball1": float(1 - Osh_B.sum() / O_B.sum()),
                                                 "red8": float(1 - Osh_R.sum() / O_R.sum())},
                 "ball1_centroid_inc_strata_counts": {"rare_2_4": int(np.sum(b.inc[cB] <= 4)),
                                                      "intermediate_5_29": int(np.sum((b.inc[cB] >= 5) & (b.inc[cB] <= 29))),
                                                      "high_ge_30": int(np.sum(b.inc[cB] >= 30))},
                 "red8_maxinc_strata_counts": {"rare_1_4": int(np.sum(maxinc_R <= 4)),
                                               "intermediate_5_29": int(np.sum((maxinc_R >= 5) & (maxinc_R <= 29))),
                                               "high_ge_30": int(np.sum(maxinc_R >= 30))},
                 "params": params})
    # label-free random-label null of T on the frozen structure (descriptive; seed 20261470)
    Yr = H.perm_matrix(999, 20261470)
    for c, O in (("ball1", z["O_ball1"]), ("red8", z["O_red8"])):
        To, _ = H.stats_fixed(O, Yr)
        info[f"null_T_odd_{c}"] = {"mean": float(To.mean()), "sd": float(To.std()),
                                   "q95_abs": float(np.quantile(np.abs(To), 0.95))}
    info["total_s"] = time.perf_counter() - t0
    info["peak_rss_mb"] = H.maxrss_mb()
    with open(INFO, "w") as fh:
        json.dump(H.to_py(info), fh, indent=1)
    H.log(f"npz {h} F {info['F_ball1']} {info['F_red8']} priv-only {info['frac_occupancy_private_only']} "
          f"total {info['total_s']:.0f}s rss {info['peak_rss_mb']:.0f} MB")
    H.log(json.dumps({k: info[k] for k in ("ball1_centroid_inc_strata_counts", "red8_maxinc_strata_counts",
                                           "null_T_odd_ball1", "null_T_odd_red8", "rowsum")}))


if __name__ == "__main__":
    main()

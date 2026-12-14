"""D24 task (a), Reviewer D23 F9: LABEL-FREE in-memory recomputation of the frozen Cycle 3 score
matrix with the frozen code, and comparison with the frozen label_free_scores.npz.

V3 Continuation 4, Delegation D24 (tcr-ma-statistics). NO LABELS:
  - c3_core.load_labels_real is never called (it is replaced by a function that raises);
  - label_positive is never indexed. c3_core.read_metadata_ids (called by load_repertoires, exactly as
    in the frozen c3_freeze_scores.main) tokenises metadata.csv.gz rows but indexes only repertoire_id
    and filename (Reviewer D23 F1).
NO WRITES outside /workspace/work/statistics/07_cycle3_verification/:
  - c3_freeze_scores.main() and p5adj_simulation() are NEVER called (both replaced by raising stubs);
  - frozen modules are compiled from the exact SHA-256-verified source bytes (no import from disk, no
    __pycache__ written into 05_cycle3/); sys.dont_write_bytecode is set as well;
  - the frozen npz is parsed from the verified in-memory bytes (no TOCTOU between hash and load);
  - directory listings (name, size, mtime_ns) of frozen directories are compared before/after.
Reproduces c3_freeze_scores.main() lines 259-285 and the summary quantities of lines 295-301 in memory,
and compares with label_free_scores.npz and label_free_scores_summary.json.
Supplementary (label-free, pooled over all 100 repertoires, NO class split; Reviewer D23 F3 / §6):
  decomposition of g_tail and l5_tail into junctions with X = 0 (no cross-repertoire link incidence)
  versus X >= 1. Descriptive only; computed by this script, not by the frozen code.

Exit status: 0 completed and verdict EXACTLY_EQUAL or EQUAL_WITHIN_1e-12; 1 completed and MISMATCH;
             2 pre-check abort (hash mismatch or existing output); 3 post-check failure (hash/listing change).
Run: "$HOME/tcr_science_v2_env/bin/python" -B /workspace/work/statistics/07_cycle3_verification/07a_recompute_scores_check.py
"""
import sys
sys.dont_write_bytecode = True

import os
import io
import json
import time
import types
import hashlib
import platform
import datetime as dt
import resource

import numpy as np

OUTDIR = "/workspace/work/statistics/07_cycle3_verification"
OUT = os.path.join(OUTDIR, "recompute_check.json")
OUT_ABORT = os.path.join(OUTDIR, "recompute_check_ABORTED.json")
MANIFEST = "/workspace/results/statistics/05_cycle3_design/freeze_manifest_cycle3.json"
MANIFEST_SHA_D22 = "412cee2d5d014ec60fd0ec389e498a6d11741be2f421a43f44b77d1bb6144a9d"  # prerun_provenance.json
CODE_DIR = "/workspace/work/statistics/05_cycle3"
RES_DIR = "/workspace/results/statistics/05_cycle3_design"
CORE = os.path.join(CODE_DIR, "c3_core.py")
SIMU = os.path.join(CODE_DIR, "c3_simulate.py")
FREEZE = os.path.join(CODE_DIR, "c3_freeze_scores.py")
NPZ = os.path.join(RES_DIR, "label_free_scores.npz")
SIDECAR = NPZ + ".sha256"
SUMMARY = os.path.join(RES_DIR, "label_free_scores_summary.json")
P5ADJ = os.path.join(RES_DIR, "p5adj_simulation.json")
REQUIRED = [CORE, FREEZE, NPZ]                # task (a): abort on mismatch
ALSO_GATED = [SIMU, SIDECAR, SUMMARY, P5ADJ]  # imported module / sibling frozen outputs: abort on mismatch
DATA_DIR = "/workspace/data/benchmark_100"
PRERUN = "/workspace/work/statistics/06_cycle3_exec/prerun_provenance.json"
WATCH_DIRS = [CODE_DIR, RES_DIR, "/workspace/results/statistics/06_cycle3_primary",
              "/workspace/results/statistics/06b_cycle3_report", "/workspace/work/statistics/06_cycle3_exec"]
TOL = 1e-12


class PrecheckError(Exception):
    pass


def utcnow():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def mtime_utc(path):
    return dt.datetime.fromtimestamp(os.stat(path).st_mtime, dt.timezone.utc).isoformat()


def listing(dirs):
    out = {}
    for d in dirs:
        if not os.path.isdir(d):
            out[d] = None
            continue
        ent = {}
        for root, subdirs, files in os.walk(d):
            subdirs.sort()
            for f in sorted(files) + [s + "/" for s in subdirs]:
                p = os.path.join(root, f.rstrip("/"))
                st = os.stat(p)
                ent[os.path.relpath(p, d) + ("/" if f.endswith("/") else "")] = [st.st_size if not f.endswith("/") else None, st.st_mtime_ns]
        out[d] = ent
    return out


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return float(o) if np.isfinite(o) else str(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def hash_manifest_files(manifest):
    rec = {}
    for p, exp in manifest["files"].items():
        obs = sha256_file(p) if os.path.exists(p) else None
        rec[p] = {"expected": exp, "observed": obs, "match": obs == exp,
                  "mtime_utc": mtime_utc(p) if obs else None}
    return rec


def load_verified_module(name, path, expected_sha):
    """Compile and execute the module from the exact bytes whose SHA-256 was verified (no disk import)."""
    with open(path, "rb") as fh:
        src = fh.read()
    h = sha256_bytes(src)
    if h != expected_sha:
        raise PrecheckError(f"{path}: sha256 {h} != manifest {expected_sha}")
    if name in sys.modules:
        raise PrecheckError(f"module {name} already present in sys.modules")
    mod = types.ModuleType(name)          # __name__ == name, so the __main__ guard is NOT triggered
    mod.__file__ = path                   # c3_freeze_scores uses __file__ only for sys.path.insert
    sys.modules[name] = mod
    exec(compile(src, path, "exec", dont_inherit=True), mod.__dict__)
    return mod, h


def compare_num(a, b):
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    r = {"shape_recomputed": list(a.shape), "shape_frozen": list(b.shape)}
    if a.shape != b.shape:
        r.update({"shape_match": False, "exactly_equal": False, "within_1e-12": False})
        return r
    d = np.abs(a - b)
    nzb = np.abs(b) > 0
    rel = d[nzb] / np.abs(b[nzb]) if nzb.any() else np.zeros(0)
    zero_b_diff = float(d[~nzb].max()) if (~nzb).any() else 0.0
    max_abs = float(np.nanmax(d)) if d.size else 0.0
    max_rel = float(np.nanmax(rel)) if rel.size else 0.0
    r.update({"shape_match": True,
              "n_nan_recomputed": int(np.isnan(a).sum()), "n_nan_frozen": int(np.isnan(b).sum()),
              "exactly_equal": bool(np.array_equal(a, b, equal_nan=True)),
              "n_elements": int(a.size), "n_elements_differing": int((~((a == b) | (np.isnan(a) & np.isnan(b)))).sum()),
              "max_abs_diff": max_abs,
              "max_rel_diff_elementwise": max_rel,
              "max_abs_diff_where_frozen_is_zero": zero_b_diff,
              "max_abs_frozen_value": float(np.nanmax(np.abs(b))) if b.size else 0.0,
              "within_1e-12_abs": bool(max_abs <= TOL),
              "within_1e-12_rel": bool(max_rel <= TOL and zero_b_diff <= TOL)})
    r["within_1e-12"] = bool(r["within_1e-12_abs"] or r["within_1e-12_rel"])
    return r


def compare_str(a, b):
    a = [str(x) for x in np.asarray(a).ravel()]
    b = [str(x) for x in np.asarray(b).ravel()]
    return {"n_recomputed": len(a), "n_frozen": len(b), "exactly_equal": a == b,
            "first_mismatch_index": next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), None)}


def compare_scalar(a, b):
    a, b = float(a), float(b)
    return {"recomputed": a, "frozen": b, "exactly_equal": a == b, "abs_diff": abs(a - b),
            "within_1e-12": abs(a - b) <= TOL or (b != 0 and abs(a - b) / abs(b) <= TOL)}


def tail_decomposition(C, idx):
    """Label-free, pooled over all 100 repertoires, NO class split: split the tail aggregation of
    scores_from() into junctions with X = 0 (Q = 1, expected tail probability 0) and X >= 1."""
    w = idx.elig.astype(np.float64)
    X = np.rint(idx.N - idx.O).astype(np.int64)
    Qt, pt = C._tail_tables(int(X.max()))
    ev = (idx.O >= Qt[X]).astype(np.float64)
    x0 = (X == 0)
    rep = BASE_REP
    n_r = np.bincount(rep, weights=w, minlength=C.NREP)
    c_x0 = (np.bincount(rep, weights=w * ev * x0, minlength=C.NREP)
            - np.bincount(rep, weights=w * pt[X] * x0, minlength=C.NREP)) / n_r
    c_xp = (np.bincount(rep, weights=w * ev * ~x0, minlength=C.NREP)
            - np.bincount(rep, weights=w * pt[X] * ~x0, minlength=C.NREP)) / n_r
    tot = c_x0 + c_xp
    el = idx.elig
    n_ev = float((ev * w).sum())
    return {"check_sum_equals_component": None,   # filled by caller
            "Q_at_X0": int(Qt[0]), "p_at_X0": float(pt[0]), "Q_at_X1_to_4": [int(q) for q in Qt[1:5]],
            "pooled_frac_eligible_junctions_with_X0": float(x0[el].mean()),
            "pooled_n_tail_events": n_ev,
            "pooled_frac_tail_events_with_X0": float((ev * w * x0).sum() / n_ev) if n_ev else None,
            "pooled_sum_expected_tail_prob_X0": float((w * pt[X] * x0).sum()),
            "pooled_sum_expected_tail_prob_Xpos": float((w * pt[X] * ~x0).sum()),
            "mean_over_reps_component": float(tot.mean()),
            "mean_over_reps_contribution_X0": float(c_x0.mean()),
            "mean_over_reps_contribution_Xpos": float(c_xp.mean()),
            "share_of_mean_component_from_X0": float(c_x0.mean() / tot.mean()) if tot.mean() != 0 else None,
            "per_rep_share_X0_min_median_max": [float(np.min(c_x0 / tot)), float(np.median(c_x0 / tot)),
                                                 float(np.max(c_x0 / tot))],
            "spearman_over_reps_component_vs_X0_contribution": None,  # filled by caller
            "_tot": tot, "_c_x0": c_x0}


BASE_REP = None


def main():
    global BASE_REP
    rec = {"purpose": "D24 task (a) / Reviewer D23 F9: label-free in-memory recomputation of the frozen Cycle 3 "
                      "score matrix with the frozen code, compared with the frozen label_free_scores.npz",
           "delegation": "D24 (tcr-ma-statistics), V3 Continuation 4",
           "labels_read": False,
           "label_access_note": ("c3_core.load_labels_real replaced by a raising stub and never called; label_positive "
                                 "never indexed. read_metadata_ids (via load_repertoires, as in the frozen main) "
                                 "tokenises metadata rows but indexes only repertoire_id and filename."),
           "writes": "only this JSON in " + OUTDIR,
           "started_utc": utcnow(),
           "python_executable": sys.executable, "python_version": platform.python_version(),
           "numpy_version": np.__version__, "dont_write_bytecode": sys.dont_write_bytecode,
           "this_script": {"path": os.path.abspath(__file__), "sha256": sha256_file(os.path.abspath(__file__))}}
    t_all = time.perf_counter()
    # ------------------------------------------------------------------ pre-checks (abort on mismatch)
    try:
        for p in (OUT, OUT_ABORT):
            if os.path.exists(p):
                raise PrecheckError(f"refusing to overwrite existing {p}")
        msha = sha256_file(MANIFEST)
        rec["manifest"] = {"path": MANIFEST, "sha256_observed": msha, "sha256_expected_from_D22_prerun": MANIFEST_SHA_D22,
                           "match": msha == MANIFEST_SHA_D22}
        if msha != MANIFEST_SHA_D22:
            raise PrecheckError("manifest sha256 differs from the D22 pre-run record")
        with open(MANIFEST, "rb") as fh:
            manifest = json.loads(fh.read())
        for p in REQUIRED + ALSO_GATED:
            if p not in manifest["files"]:
                raise PrecheckError(f"{p} not in manifest")
        rec["listing_before"] = listing(WATCH_DIRS)
        rec["hashes_before"] = hash_manifest_files(manifest)
        rec["hashes_before_all_23_match"] = all(v["match"] for v in rec["hashes_before"].values())
        bad = [p for p in REQUIRED + ALSO_GATED if not rec["hashes_before"][p]["match"]]
        rec["hashes_before_required_and_gated_match"] = not bad
        if bad:
            raise PrecheckError(f"sha256 mismatch before computing: {bad}")
        # sidecar content
        with open(SIDECAR) as fh:
            side = fh.read().split()[0]
        rec["npz_sidecar_value"] = side
        rec["npz_matches_sidecar"] = side == manifest["files"][NPZ]
        if not rec["npz_matches_sidecar"]:
            raise PrecheckError("npz sidecar mismatch")
        # frozen npz from verified bytes
        with open(NPZ, "rb") as fh:
            npz_bytes = fh.read()
        if sha256_bytes(npz_bytes) != manifest["files"][NPZ]:
            raise PrecheckError("npz bytes hash mismatch at load")
        Z = dict(np.load(io.BytesIO(npz_bytes), allow_pickle=False))
        with open(SUMMARY, "rb") as fh:
            sum_bytes = fh.read()
        if sha256_bytes(sum_bytes) != manifest["files"][SUMMARY]:
            raise PrecheckError("summary bytes hash mismatch at load")
        SUMM = json.loads(sum_bytes)
        rec["frozen_npz_keys"] = sorted(Z)
        # informational: input data identical to the D22 pre-run record (file bytes only)
        with open(PRERUN) as fh:
            pre = json.load(fh)["informational"]
        reps_files = sorted(os.path.join(DATA_DIR, f) for f in os.listdir(DATA_DIR)
                            if f.endswith(".gz") and f != "metadata.csv.gz")
        agg = hashlib.sha256()
        for p in reps_files:
            agg.update(os.path.basename(p).encode())
            agg.update(sha256_file(p).encode())
        meta_sha = sha256_file(os.path.join(DATA_DIR, "metadata.csv.gz"))
        rec["input_data"] = {"metadata_csv_gz_sha256": meta_sha, "matches_D22_prerun": meta_sha == pre["metadata_csv_gz_sha256"],
                             "n_repertoire_files": len(reps_files),
                             "repertoire_files_aggregate_sha256": agg.hexdigest(),
                             "aggregate_matches_D22_prerun": agg.hexdigest() == pre["repertoire_files_aggregate_sha256_of_name_and_hash"],
                             "note": "file bytes hashed only; same aggregation as 06a_prerun_provenance.py"}
        # frozen modules from verified bytes (order: core, simulate, freeze_scores)
        C, h_core = load_verified_module("c3_core", CORE, manifest["files"][CORE])
        SIM, h_sim = load_verified_module("c3_simulate", SIMU, manifest["files"][SIMU])

        def _no_labels(*a, **k):
            raise RuntimeError("load_labels_real must not be called in D24")
        C.load_labels_real = _no_labels
        FS, h_fs = load_verified_module("c3_freeze_scores", FREEZE, manifest["files"][FREEZE])
        if FS.C is not C or FS.SIM is not SIM:
            raise PrecheckError("c3_freeze_scores did not bind the verified c3_core / c3_simulate modules")

        def _forbidden(*a, **k):
            raise RuntimeError("c3_freeze_scores.main / p5adj_simulation must not be called in D24")
        FS.main = _forbidden
        FS.p5adj_simulation = _forbidden
        rec["modules_compiled_from_verified_bytes"] = {CORE: h_core, SIMU: h_sim, FREEZE: h_fs}
        rec["module_level_side_effects_review"] = (
            "c3_core: constants, LUT, hash constants from a seeded RNG, SNV table (no I/O). c3_simulate: "
            "constants/functions, main() __main__-guarded. c3_freeze_scores: sys.path.insert, constants/functions, "
            "main() __main__-guarded. No module-level file writes.")
    except PrecheckError as e:
        rec["verdict"] = "ABORTED_PRECHECK"
        rec["abort_reason"] = str(e)
        rec["finished_utc"] = utcnow()
        os.makedirs(OUTDIR, exist_ok=True)
        if not os.path.exists(OUT_ABORT):
            with open(OUT_ABORT, "w") as fh:
                json.dump(jsonable(rec), fh, indent=1)
        print("ABORTED_PRECHECK:", e, flush=True)
        print("EXIT_STATUS 2", flush=True)
        sys.exit(2)

    # ------------------------------------------------------------------ in-memory recomputation
    # Mirrors c3_freeze_scores.main() lines 258-285 (no file writes; Implanter / p5adj not run).
    timing = {}
    t0 = time.perf_counter()
    rep_ids, fnames, reps = C.load_repertoires()
    base = C.Base(reps, kinds=FS.KINDS)
    del reps
    bs = base.base_scores()
    names = [f"{kd}_{a}" for kd in FS.KINDS for a in C.AGGS]
    allS = np.column_stack([bs[kd] for kd in FS.KINDS])
    S = allS[:, [names.index(c) for c in FS.COMPONENTS]]
    timing["score_s_same_definition_as_frozen_t_score"] = time.perf_counter() - t0
    C.log(f"score matrix recomputed in {timing['score_s_same_definition_as_frozen_t_score']:.1f}s")
    t1 = time.perf_counter()
    can = np.fromiter((C.is_canonical(s) for s in base.str), dtype=bool, count=base.n_occ)
    n_r = np.bincount(base.rep, minlength=C.NREP).astype(float)
    priv_cnt = np.bincount(base.rep, weights=(base.inc == 1).astype(float), minlength=C.NREP)
    len_sum = np.bincount(base.rep, weights=base.len.astype(float), minlength=C.NREP)
    pcs, pcs_var = FS.c2_pcs(base, can)
    partners, thr = FS.strong_partners(base)
    cov = np.column_stack([priv_cnt / n_r, len_sum / n_r, pcs, partners])
    extra = {"n_unique": n_r, "frac_noncanonical": 1 - np.bincount(base.rep, weights=can.astype(float), minlength=C.NREP) / n_r,
             "frac_len_lt11": np.bincount(base.rep, weights=(base.len < 11).astype(float), minlength=C.NREP) / n_r,
             "mean_E_g": np.bincount(base.rep, weights=(base.idx["g"].N - base.idx["g"].O) / 99, minlength=C.NREP) / n_r}
    timing["cov_s"] = time.perf_counter() - t1
    t2 = time.perf_counter()
    D, cand, pooled = FS.diagnostics(base, can)
    diag_names = sorted(D)
    Dm = np.column_stack([D[k] for k in diag_names])
    timing["diag_s"] = time.perf_counter() - t2
    C.log(f"cov {timing['cov_s']:.1f}s, diagnostics {timing['diag_s']:.1f}s")
    corr = {}
    for j, c in enumerate(FS.COMPONENTS):
        corr[c] = {nm: float(FS.spearmanr(S[:, j], cov[:, k])[0]) for k, nm in enumerate(FS.COV_NAMES)}
        corr[c].update({nm: float(FS.spearmanr(S[:, j], v)[0]) for nm, v in extra.items()})
    cand_json = json.dumps(C.to_py(cand))
    extra_m = np.column_stack([extra[k] for k in sorted(extra)])

    # ------------------------------------------------------------------ comparison with frozen artifacts
    cmp = {
        "rep_ids_order": compare_str(np.array(rep_ids), Z["rep_ids"]),
        "components": compare_str(np.array(FS.COMPONENTS), Z["components"]),
        "S": compare_num(S, Z["S"]),
        "cov_names": compare_str(np.array(FS.COV_NAMES), Z["cov_names"]),
        "cov": compare_num(cov, Z["cov"]),
        "cov_per_column_max_abs_diff": {nm: float(np.max(np.abs(cov[:, k] - Z["cov"][:, k])))
                                        for k, nm in enumerate(FS.COV_NAMES)} if cov.shape == Z["cov"].shape else None,
        "diag_names": compare_str(np.array(diag_names), Z["diag_names"]),
        "diag": compare_num(Dm, Z["diag"]),
        "all_candidate_names": compare_str(np.array(names), Z["all_candidate_names"]),
        "all_candidates": compare_num(allS, Z["all_candidates"]),
        "extra_names": compare_str(np.array(sorted(extra)), Z["extra_names"]),
        "extra": compare_num(extra_m, Z["extra"]),
        "candidates_json_string_equal": cand_json == str(Z["candidates_json"]),
    }
    summ_cmp = {
        "component_mean": compare_num(S.mean(0), SUMM["component_mean"]),
        "component_sd": compare_num(S.std(0, ddof=1), SUMM["component_sd"]),
        "component_min": compare_num(S.min(0), SUMM["component_min"]),
        "component_max": compare_num(S.max(0), SUMM["component_max"]),
        "component_spearman": compare_num(FS.spearmanr(S)[0], SUMM["component_spearman"]),
        "c2_pcs_variance_fraction": compare_scalar(pcs_var, SUMM["c2_pcs_variance_fraction"]),
        "strong_partner_logOE_threshold_q99": compare_scalar(thr, SUMM["strong_partner_logOE_threshold_q99"]),
        "diag_mean": compare_num(Dm.mean(0), SUMM["diag_mean"]),
        "diagnostics_pooled": {k: compare_scalar(pooled[k], SUMM["diagnostics_pooled"][k]) for k in SUMM["diagnostics_pooled"]},
        "spearman_component_vs_covariates": compare_num(
            [[corr[c][k] for k in sorted(corr[c])] for c in FS.COMPONENTS],
            [[SUMM["spearman_component_vs_covariates"][c][k] for k in sorted(corr[c])] for c in FS.COMPONENTS]),
        "score_compute_s_frozen_vs_now_informational": [SUMM["score_compute_s"], timing["score_s_same_definition_as_frozen_t_score"]],
    }
    rec["comparison_npz"] = cmp
    rec["comparison_summary_json"] = summ_cmp

    def flags(dct):
        ex, wi = [], []
        for v in dct.values():
            if isinstance(v, dict) and "exactly_equal" in v:
                ex.append(bool(v["exactly_equal"]))
                wi.append(bool(v.get("within_1e-12", v["exactly_equal"])))
            elif isinstance(v, dict):
                e2, w2 = flags(v)
                ex += e2
                wi += w2
            elif isinstance(v, bool):
                ex.append(v)
                wi.append(v)
        return ex, wi

    ex_n, wi_n = flags({k: v for k, v in cmp.items() if k != "cov_per_column_max_abs_diff"})
    ex_s, wi_s = flags({k: v for k, v in summ_cmp.items() if k != "score_compute_s_frozen_vs_now_informational"})
    core_keys = ["rep_ids_order", "components", "S", "cov_names", "cov", "diag_names", "diag"]
    core_exact = all(cmp[k]["exactly_equal"] for k in core_keys)
    core_within = all(cmp[k].get("within_1e-12", cmp[k]["exactly_equal"]) for k in core_keys)
    rec["verdict_core_S_cov_diag_repids"] = ("EXACTLY_EQUAL" if core_exact else
                                             "EQUAL_WITHIN_1e-12" if core_within else "MISMATCH")
    rec["verdict_all_npz_arrays"] = ("EXACTLY_EQUAL" if all(ex_n) else "EQUAL_WITHIN_1e-12" if all(wi_n) else "MISMATCH")
    rec["verdict_summary_json_quantities"] = ("EXACTLY_EQUAL" if all(ex_s) else "EQUAL_WITHIN_1e-12" if all(wi_s) else "MISMATCH")
    rec["verdict"] = rec["verdict_core_S_cov_diag_repids"]

    # ------------------------------------------------------------------ supplementary F3 decomposition (label-free)
    BASE_REP = base.rep
    sup = {}
    for kd, comp, col in (("g", "g_tail", 1), ("l5", "l5_tail", 2)):
        r = tail_decomposition(C, base.idx[kd])
        r["check_sum_equals_component"] = bool(np.allclose(r["_tot"], S[:, col], rtol=0, atol=1e-15))
        r["spearman_over_reps_component_vs_X0_contribution"] = float(FS.spearmanr(r["_tot"], r["_c_x0"])[0])
        del r["_tot"], r["_c_x0"]
        sup[comp] = r
    rec["supplementary_F3_tail_decomposition_label_free_pooled_no_class_split"] = {
        "note": ("Descriptive, label-free, pooled over all 100 repertoires; NO class split; no inferential weight; "
                 "computed by this script (not part of the frozen pipeline); unreviewed. X = number of link "
                 "incidences with junction occurrences in the other 99 repertoires; X = 0 gives E = 0, Q = 1 and "
                 "expected tail probability 0, so any single internal partner is a tail event."),
        **sup}
    timing["total_compute_s"] = time.perf_counter() - t0
    timing["total_script_s_before_post_checks"] = time.perf_counter() - t_all
    rec["timing"] = timing
    rec["maxrss_mb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    del base

    # ------------------------------------------------------------------ post-checks
    rec["hashes_after"] = hash_manifest_files(manifest)
    rec["hashes_after_all_23_match"] = all(v["match"] for v in rec["hashes_after"].values())
    rec["hashes_unchanged_before_vs_after"] = all(rec["hashes_before"][p]["observed"] == rec["hashes_after"][p]["observed"]
                                                  for p in rec["hashes_before"])
    rec["manifest_sha256_after"] = sha256_file(MANIFEST)
    rec["listing_after"] = listing(WATCH_DIRS)
    rec["listings_unchanged"] = rec["listing_before"] == rec["listing_after"]
    rec["pycache_in_05_cycle3"] = os.path.exists(os.path.join(CODE_DIR, "__pycache__"))
    post_ok = (rec["hashes_unchanged_before_vs_after"] and rec["hashes_after_all_23_match"]
               and rec["manifest_sha256_after"] == MANIFEST_SHA_D22 and rec["listings_unchanged"]
               and not rec["pycache_in_05_cycle3"])
    rec["post_checks_pass"] = post_ok
    rec["timing"]["total_script_s"] = time.perf_counter() - t_all
    rec["finished_utc"] = utcnow()
    os.makedirs(OUTDIR, exist_ok=True)
    with open(OUT, "x") as fh:
        json.dump(jsonable(rec), fh, indent=1)
    print("verdict (rep_ids, S, cov, diag):", rec["verdict"], flush=True)
    print("verdict (all npz arrays):", rec["verdict_all_npz_arrays"], "| summary json:", rec["verdict_summary_json_quantities"], flush=True)
    for k in ("S", "cov", "diag", "all_candidates", "extra"):
        v = cmp[k]
        print(f"  {k}: exact={v['exactly_equal']} max_abs={v.get('max_abs_diff')} max_rel={v.get('max_rel_diff_elementwise')}", flush=True)
    print("  rep_ids order equal:", cmp["rep_ids_order"]["exactly_equal"], "| candidates_json equal:", cmp["candidates_json_string_equal"], flush=True)
    print("hashes unchanged:", rec["hashes_unchanged_before_vs_after"], "| all 23 match after:", rec["hashes_after_all_23_match"],
          "| listings unchanged:", rec["listings_unchanged"], "| pycache created:", rec["pycache_in_05_cycle3"], flush=True)
    print(f"timing: score {timing['score_s_same_definition_as_frozen_t_score']:.1f}s, cov {timing['cov_s']:.1f}s, "
          f"diag {timing['diag_s']:.1f}s, total {rec['timing']['total_script_s']:.1f}s; maxrss {rec['maxrss_mb']:.0f} MB", flush=True)
    for comp, r in sup.items():
        print(f"  F3 {comp}: share of mean from X=0 {r['share_of_mean_component_from_X0']:.4f}; frac tail events X=0 "
              f"{r['pooled_frac_tail_events_with_X0']:.4f}; frac eligible X=0 {r['pooled_frac_eligible_junctions_with_X0']:.4f}; "
              f"sum check {r['check_sum_equals_component']}", flush=True)
    print("written:", OUT, "sha256", sha256_file(OUT), flush=True)
    if not post_ok:
        print("EXIT_STATUS 3", flush=True)
        sys.exit(3)
    code = 0 if rec["verdict"] in ("EXACTLY_EQUAL", "EQUAL_WITHIN_1e-12") else 1
    print(f"EXIT_STATUS {code}", flush=True)
    sys.exit(code)


if __name__ == "__main__":
    main()

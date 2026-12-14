"""Endpoint definitions shared by the observed run and the permutation run."""
import numpy as np

FEAT = "/workspace/work/statistics/features.npz"


def load_features():
    d = np.load(FEAT, allow_pickle=True)
    return {k: d[k] for k in d.files}


def build_endpoints(f, variant="unique"):
    """Return dict name -> dict(X=float64 matrix, screen_ok, M_grid, family, role)."""
    if variant == "unique":
        j3, j4 = f["jnc3"], f["jnc4"]
        a3, a4 = f["anc3"], f["anc4"]
    elif variant == "row":
        j3, j4 = f["jnc3_row"], f["jnc4_row"]
        a3, a4 = f["anc3"], f["anc4"]      # anchor set has one variant only
    elif variant == "sub":
        j3, j4 = f["jnc3_sub"], f["jnc4_sub"]
        a3, a4 = f["anc3"], f["anc4"]
    else:
        raise ValueError(variant)

    b1 = f["b1"].astype(np.float64)
    b2 = f["b2"].astype(np.float64)
    b3 = np.hstack([b1, b2])

    from tcr_ml import hellinger
    J3, J4 = hellinger(j3), hellinger(j4)
    A3, A4 = hellinger(a3), hellinger(a4)

    ep = {}
    ep["P_JNC34"] = dict(X=np.hstack([J3, J4]), screen_ok=True, role="primary",
                         family="junctional_motif")
    ep["P_JNC3"] = dict(X=J3, screen_ok=True, role="secondary", family="junctional_motif")
    ep["P_JNC4"] = dict(X=J4, screen_ok=True, role="secondary", family="junctional_motif")
    ep["P_ANC34"] = dict(X=np.hstack([A3, A4]), screen_ok=True, role="secondary",
                         family="anchor_vj_proxy")
    ep["B1"] = dict(X=b1, screen_ok=True, role="baseline", family="composition")
    ep["B2"] = dict(X=b2, screen_ok=True, role="baseline", family="depth_proxy")
    ep["B3"] = dict(X=b3, screen_ok=True, role="baseline", family="composition_plus_depth")
    ep["F_JNC34"] = dict(X=np.hstack([b3, J3, J4]), screen_ok=True, role="increment",
                         family="full")
    ep["F_DENSE"] = dict(X=np.hstack([J3, J4]), screen_ok=False, role="sensitivity",
                         family="junctional_dense")
    if variant != "unique":
        # sensitivity variants: only the primary representation changes meaning
        ep = {k: v for k, v in ep.items() if k in ("P_JNC34", "P_JNC3", "P_JNC4")}
        ep = {k.replace("P_", "S_%s_" % variant.upper()): v for k, v in ep.items()}
    for k in ep:
        ep[k]["X"] = ep[k]["X"].astype(np.float32)
    return ep


OBS_SEEDS = [0, 1, 2, 3, 4]

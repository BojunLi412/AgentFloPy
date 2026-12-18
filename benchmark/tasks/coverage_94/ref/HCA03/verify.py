"""HCA03 verification: multi-start + Nelder-Mead, spread of the keys over the plausible range of the missing test
rate (needs_clarification), time-step refinement at fixed parameters, Hantush-Jacob steady-state check, open choices.
Writes verification.json.   python verify.py [njobs]"""
from __future__ import annotations

import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.special import k0

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402
from calib_util import clean_binaries  # noqa: E402

KEYS = list(M.TOL)
STARTS = [[12.0, 2e-5, 2e-4], [450.0, 8e-3, 0.8], [15.0, 5e-3, 0.5], [400.0, 3e-5, 5e-4], [100.0, 1e-4, 0.1],
          [30.0, 1e-3, 1e-3]]
QRANGE = [150.0, 250.0, 500.0]          # plausible test rates (gpm); 250 = the design rate a solver might assume


def job(a):
    try:
        return job_(a)
    except Exception as e:
        print("FAILED", a, repr(e)[-400:])
        raise


def job_(a):
    kind, i = a
    if kind == "ref":
        return M.solve(tag="v_ref")
    if kind == "ms":
        return M.solve(start=STARTS[i], tag=f"v_ms{i}")
    if kind == "nm":
        return M.solve(method="nm", tag="v_nm")
    if kind == "q":
        return M.solve(q_test=QRANGE[i], tag=f"v_q{i}")
    if kind == "dt2":                    # recalibration with two time steps per reading interval
        return M.solve(tag="v_dt2", refine_t=2)
    if kind == "ims":                    # open choice: default solver settings
        return M.solve(variant="default_ims", tag="v_ims")
    if kind == "unc":                    # open choice: layer 1 transmissivity varying with the water table
        return M.solve(variant="layer1_unconfined_T", tag="v_unc")


def over_tol(d, ref):
    return {k: abs(d[k]) / (t * abs(ref[k]) if kind == "rel" else t) for k, (kind, t) in M.TOL.items() if k in d}


def main(nj):
    out = {}
    jobs = ([("ref", 0)] + [("ms", i) for i in range(len(STARTS))] + [("nm", 0)] + [("q", i) for i in range(len(QRANGE))]
            + [("ims", 0), ("dt2", 0), ("unc", 0)])
    with Pool(nj) as pool:
        res = pool.map(job, jobs)
    ref, extra = res[0]
    out["reference"], out["identifiability"] = ref, extra["ident"]
    n = len(STARTS)
    runs = [{"start": STARTS[i], **res[1 + i][0]} for i in range(n)]
    runs.append({"start": "stated, Nelder-Mead", **res[1 + n][0], "nfev": res[1 + n][1]["nfev"]})
    out["multistart"] = runs
    out["optimiser_spread"] = {k: float(max(abs(r[k] - ref[k]) for r in runs)) for k in KEYS}
    out["optimiser_spread_over_tol"] = over_tol(out["optimiser_spread"], ref)
    out["missing_test_rate"] = {}
    for i, q in enumerate(QRANGE):
        a = res[2 + n + i][0]
        out["missing_test_rate"][f"{q:.0f} gpm"] = {"answer": a, "shift_over_tol": over_tol({k: a[k] - ref[k] for k in KEYS}, ref)}
    a = res[-1][0]
    out["layer1_T_varying_recalibrated"] = {"answer": a, "shift_over_tol": over_tol({k: a[k] - ref[k] for k in KEYS}, ref)}
    a = res[-3][0]
    out["default_solver_settings_recalibrated"] = {"answer": a, "shift_over_tol": over_tol({k: a[k] - ref[k] for k in KEYS}, ref)}
    a = res[-2][0]
    out["two_steps_per_interval_recalibrated"] = {"answer": a, "shift_over_tol": over_tol({k: a[k] - ref[k] for k in KEYS}, ref)}

    # fixed-parameter checks
    w, obs = M.load_inputs()
    p = [ref["k_aquifer_ft_per_d"], ref["storativity"], ref["kv_clay_ft_per_d"]]
    base = M.forward(p, w, tag="v_pred", mode="pred")
    fine = M.forward(p, w, tag="v_pred2", mode="pred", refine_t=2)
    d = {"drawdown_hollis_180d_ft": float(fine["HOLLIS"][-1] - base["HOLLIS"][-1]),
         "watertable_decline_tw1_180d_ft": float(fine["TW1L1"][-1] - base["TW1L1"][-1])}
    out["prediction_time_step_halved"] = {"change": d, "shift_over_tol": over_tol(d, ref)}
    # Hantush-Jacob steady state (constant-head source bed): s = Q / (2 pi T) K0(r / B), B = sqrt(T b' / K')
    times = np.unique(obs["time_min"]).astype(float)
    s = M.forward(p, w, times, tag="v_test")
    T = p[0] * M.THICK3
    B = np.sqrt(T * (M.B1 - M.B2) / p[2])
    Q = M.Q_TEST_GPM * M.GPM
    edges = np.concatenate([[0.0], np.cumsum(w)])
    xc = 0.5 * (edges[:-1] + edges[1:])
    hj = {}
    for name in ("OW-1", "OW-2", "OW-3"):
        r_, c_ = M.cell_of(w, *M.WELLS[name])
        r = float(np.hypot(xc[c_] - xc[30], xc[r_] - xc[30]))
        ana = Q / (2 * np.pi * T) * k0(r / B)
        hj[name] = {"r_cell_centre_ft": r, "hantush_steady_ft": float(ana), "model_48h_ft": float(s[name.replace("-", "")][-1]),
                    "model_minus_watertable_decline_ft": float(s[name.replace("-", "")][-1] - s["TW1L1"][-1]),
                    "ratio": float(s[name.replace("-", "")][-1] / ana)}
    out["hantush_jacob_check"] = hj
    out["leakage_factor_B_ft"] = float(B)
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))
    clean_binaries(HERE / "ws")
    print(json.dumps({k: v for k, v in out.items() if k not in ("identifiability", "multistart")}, indent=1))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)

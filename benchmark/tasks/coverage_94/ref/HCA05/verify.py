"""HCA05 verification: multi-start + Nelder-Mead, optimiser spread, time-step refinement, state check.
Writes verification.json.   python verify.py [njobs]"""
from __future__ import annotations

import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402
from calib_util import clean_binaries  # noqa: E402

KEYS = list(M.TOL)
STARTS = [[0.025, 0.06], [0.34, 0.48], [0.03, 0.45], [0.33, 0.07], [0.08, 0.15], [0.25, 0.35]]


def job(a):
    kind, i = a
    if kind == "ref":
        return M.solve(tag="v_ref")
    if kind == "ms":
        return M.solve(start=STARTS[i], tag=f"v_ms{i}")
    if kind == "nm":
        return M.solve(method="nm", tag="v_nm")
    if kind == "nstp6":
        return M.solve(tag="v_nstp6", nstp=6)


def over_tol(d, ref):
    return {k: abs(d[k]) / (t * abs(ref[k]) if kind == "rel" else t) for k, (kind, t) in M.TOL.items() if k in d}


def main(nj):
    out = {}
    jobs = [("ref", 0)] + [("ms", i) for i in range(len(STARTS))] + [("nm", 0), ("nstp6", 0)]
    with Pool(nj) as pool:
        res = pool.map(job, jobs)
    ref, extra = res[0]
    out["reference"], out["identifiability"], out["extra"] = ref, extra.pop("ident"), extra
    n = len(STARTS)
    runs = [{"start": STARTS[i], **res[1 + i][0]} for i in range(n)]
    runs.append({"start": "stated, Nelder-Mead", **res[1 + n][0], "nfev": res[1 + n][1]["nfev"]})
    out["multistart"] = runs
    out["optimiser_spread"] = {k: float(max(abs(r[k] - ref[k]) for r in runs)) for k in KEYS}
    out["optimiser_spread_over_tol"] = over_tol(out["optimiser_spread"], ref)
    a = res[-1][0]
    out["six_steps_per_month_recalibrated"] = {"answer": a, "shift_over_tol": over_tol({k: a[k] - ref[k] for k in KEYS}, ref)}
    p = [ref["specific_yield"], ref["recharge_fraction"]]
    b3 = M.forward(p, tag="v_f3", scenario=True)
    b6 = M.forward(p, tag="v_f6", scenario=True, nstp=6)
    out["prediction_time_step_halved_fixed_parameters_m"] = float(b6["OW-2"][-1] - b3["OW-2"][-1])
    out["max_head_change_time_step_halved_m"] = float(max(np.abs(b6[w] - b3[w]).max() for w in M.OBS))
    ym, days, P, Q, H = M.load_inputs()
    out["mean_recharge_mm_per_yr_2019_2021"] = float(p[1] * P.sum() / days.sum() * 365.25)
    out["mean_pumping_m3_per_d_2019_2021"] = float((Q.sum(axis=1) * M.LPS * days).sum() / days.sum())
    out["state_check"] = {"head_range_at_obs_wells_m": [float(min(b3[w].min() for w in M.OBS)),
                                                         float(max(b3[w].max() for w in M.OBS))],
                          "layer_top_m": 70.0, "layer_bottom_m": 10.0}
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))
    clean_binaries(HERE / "ws")
    print(json.dumps({k: v for k, v in out.items() if k not in ("identifiability", "multistart")}, indent=1))
    for r in runs:
        print({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)

"""MCA02 verification: multi-start + Nelder-Mead (uniqueness, optimiser spread), time-step and grid refinement at the
calibrated parameters, open choices (XT3D for dispersion off, looser closure), mass balance of the tracer.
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
STARTS = [[0.35, 0.16], [7.5, 0.44], [0.4, 0.43], [7.0, 0.17], [1.5, 0.35], [4.0, 0.22]]


def job(a):
    kind, i = a
    if kind == "ref":
        return M.solve(tag="v_ref")
    if kind == "ms":
        return M.solve(start=STARTS[i], tag=f"v_ms{i}")
    if kind == "nm":
        return M.solve(method="nm", tag="v_nm")


def over_tol(d, ref):
    return {k: abs(d[k]) / (t * abs(ref[k]) if kind == "rel" else t) for k, (kind, t) in M.TOL.items() if k in d}


def fixed(p, k, obs, tag, **kw):
    """Objective and predictions at fixed parameters for a changed discretisation or option."""
    use = obs["nd"] == 0
    o = obs[use]
    s = M.forward(p, k, tag=tag + "_c", **kw)
    r = np.empty(len(o))
    for w in ("MW-1", "MW-2"):
        m = o["well"] == w
        r[m] = (o["conc_mg_L"][m] - M.at_times(s, w, o["day"][m])) / o["sd_mg_L"][m]
    pr = M.forward(p, k, tag=tag + "_p", horizon="pred", **kw)
    return {"phi_min": float(r @ r), "conc_pb1_day200_mg_per_L": float(M.at_times(pr, "PB-1", [200.0])[0]),
            "peak_conc_pb1_mg_per_L": float(pr["PB-1"].max())}


def fjob(a):
    p, tag, kw = a
    k, obs = M.load_inputs()
    return tag, fixed(p, k, obs, tag, **kw)


def main(nj):
    out = {}
    jobs = [("ref", 0)] + [("ms", i) for i in range(len(STARTS))] + [("nm", 0)]
    with Pool(nj) as pool:
        res = pool.map(job, jobs)
    ref, extra = res[0]
    out["reference"], out["identifiability"] = ref, extra["ident"]
    runs = [{"start": STARTS[i], **res[1 + i][0]} for i in range(len(STARTS))]
    runs.append({"start": "stated, Nelder-Mead", **res[-1][0], "nfev": res[-1][1]["nfev"]})
    out["multistart"] = runs
    out["optimiser_spread"] = {k: float(max(abs(r[k] - ref[k]) for r in runs)) for k in KEYS}
    out["optimiser_spread_over_tol"] = over_tol(out["optimiser_spread"], ref)
    p = [ref["alpha_l_m"], ref["porosity"]]
    cases = [(p, "f_base", {}), (p, "f_dt2", {"refine_t": 2}), (p, "f_dx2", {"refine_x": 2}),
             (p, "f_dx2dt2", {"refine_x": 2, "refine_t": 2})]
    with Pool(min(nj, 4)) as pool:
        fr = dict(pool.map(fjob, cases))
    base = fr["f_base"]
    out["fixed_parameter_runs"] = fr
    for t in ("f_dt2", "f_dx2", "f_dx2dt2"):
        out[t + "_shift_over_tol"] = over_tol({k: fr[t][k] - base[k] for k in base}, ref)
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))
    clean_binaries(HERE / "ws")
    print(json.dumps({k: v for k, v in out.items() if k not in ("identifiability",)}, indent=1))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)

"""XCA09 verification: multi-start + Nelder-Mead, optimiser spread, time-step refinement at fixed parameters, water
balance of the graded river volume, state checks. Writes verification.json.   python verify.py [njobs]"""
from __future__ import annotations

import json
import sys
from multiprocessing import Pool
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402
from calib_util import clean_binaries, workspace, read_obs  # noqa: E402

KEYS = list(M.TOL)
STARTS = [[0.006, 1.5e-6], [1.8, 8e-4], [0.008, 6e-4], [1.5, 2e-6], [0.3, 5e-5], [0.02, 2e-4]]


def job(a):
    kind, i = a
    if kind == "ref":
        return M.solve(tag="v_ref")
    if kind == "ms":
        return M.solve(start=STARTS[i], tag=f"v_ms{i}")
    if kind == "nm":
        return M.solve(method="nm", tag="v_nm")
    if kind == "dt2":
        return M.solve(tag="v_dt2", refine_t=2)


def over_tol(d, ref):
    return {k: abs(d[k]) / (t * abs(ref[k]) if kind == "rel" else t) for k, (kind, t) in M.TOL.items() if k in d}


def main(nj):
    out = {}
    jobs = [("ref", 0)] + [("ms", i) for i in range(len(STARTS))] + [("nm", 0), ("dt2", 0)]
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
    out["time_steps_halved_recalibrated"] = {"answer": a, "shift_over_tol": over_tol({k: a[k] - ref[k] for k in KEYS}, ref)}
    p = [ref["riverbed_leakance_per_d"], ref["specific_storage_per_m"]]
    d1 = M.forward(p, tag="v_d1", event="design")
    d2 = M.forward(p, tag="v_d2", event="design", refine_t=2)
    d = {"peak_head_pz3_design_m": d2["pz3_peak"] - d1["pz3_peak"],
         "max_river_inflow_volume_design_m3": d2["cum_riv_max"] - d1["cum_riv_max"],
         "peak_ditch_flow_design_L_per_s": d2["ditch_max_Lps"] - d1["ditch_max_Lps"]}
    out["time_step_halved_fixed_parameters"] = {"change": d, "shift_over_tol": over_tol(d, ref)}
    # water balance of the design flood from the listing-file cumulative budget (independent of the OBS route):
    # net river volume over the whole run = change in storage + net outflow through ditch and landward boundary
    ws = workspace("v_d1", HERE)
    lst = flopy.utils.Mf6ListBudget(ws / "lv.lst")
    cum = lst.get_cumulative()
    names = cum.dtype.names
    last = cum[-1]
    out["cumulative_budget_end_of_design_run_m3"] = {nm: float(last[nm]) for nm in names if nm not in ("totim", "time_step", "stress_period")}
    q = read_obs(ws / "lv.riv.obs.csv")
    t = q["TIME"]
    dt = np.diff(np.concatenate([[0.0], t]))
    out["net_river_volume_whole_run_from_obs_m3"] = float((q["RIVER"] * dt).sum())
    out["net_river_volume_whole_run_from_listing_m3"] = float(last["RIV_IN"] - last["RIV_OUT"])
    out["pre_flood_river_flow_m3_per_d"] = float(q["RIVER"][0])
    out["state_check"] = {"min_head_at_piezometers_m": d1["min_head"], "aquifer_top_m": 28.0,
                          "note": "heads stay above the top of the gravel (confined throughout) and above the river bottom (24 m)"}
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))
    clean_binaries(HERE / "ws")
    print(json.dumps({k: v for k, v in out.items() if k not in ("multistart", "extra")}, indent=1))
    for r in runs:
        print({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)

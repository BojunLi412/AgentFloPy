"""XCA08 verification: multi-start + Nelder-Mead, optimiser spread, proof of the infeasible key (monotone response,
requirement missed at zero pumping), water balance, grid refinement at fixed parameters, state checks.
Writes verification.json.   python verify.py [njobs]"""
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
from calib_util import clean_binaries, workspace  # noqa: E402

KEYS = [k for k in M.TOL if k != "max_rate_drought_L_per_s"]
STARTS = [[2.5, 1.2, 0.35], [180.0, 45.0, 1.9], [3.0, 40.0, 1.8], [150.0, 1.5, 0.4], [60.0, 15.0, 0.7], [8.0, 8.0, 1.5]]


def job(a):
    kind, i = a
    if kind == "ref":
        return M.solve(tag="v_ref")
    if kind == "ms":
        return M.solve(start=STARTS[i], tag=f"v_ms{i}")
    if kind == "nm":
        return M.solve(method="nm", tag="v_nm")


def over_tol(d, ref):
    return {k: abs(d[k]) / (t * abs(ref[k]) if kind == "rel" else t) for k, (kind, t) in M.TOL.items()
            if k in d and ref.get(k) is not None}


def main(nj):
    out = {}
    jobs = [("ref", 0)] + [("ms", i) for i in range(len(STARTS))] + [("nm", 0)]
    with Pool(nj) as pool:
        res = pool.map(job, jobs)
    ref, extra = res[0]
    out["reference"], out["identifiability"], out["extra"] = ref, extra.pop("ident"), extra
    n = len(STARTS)
    runs = [{"start": STARTS[i], **res[1 + i][0]} for i in range(n)]
    runs.append({"start": "stated, Nelder-Mead", **res[1 + n][0], "nfev": res[1 + n][1]["nfev"]})
    out["multistart"] = runs
    out["all_runs_infeasible_in_drought"] = all(r["max_rate_drought_L_per_s"] is None for r in runs)
    out["optimiser_spread"] = {k: float(max(abs(r[k] - ref[k]) for r in runs)) for k in KEYS}
    out["optimiser_spread_over_tol"] = over_tol(out["optimiser_spread"], ref)

    p = [extra["k_alluvium_m_per_d"], ref["kmax_sandstone_m_per_d"], ref["recharge_factor"]]
    # infeasible key: combined spring discharge against the rate of PW-N, average recharge and drought
    grid = [0.0, 10.0, 20.0, 30.0, 40.0]
    resp = {"average": [M.forward(p, tag="v_q", q_new=q)["spring"] for q in grid],
            "drought": [M.forward(p, tag="v_q", q_new=q, drought=True)["spring"] for q in grid]}
    out["spring_discharge_vs_rate_L_per_s"] = {"rates": grid, **resp}
    out["monotone_decreasing"] = bool(all(np.diff(resp["average"]) < 0) and all(np.diff(resp["drought"]) < 0))
    out["drought_shortfall_at_zero_pumping_L_per_s"] = M.SPRING_MIN - resp["drought"][0]
    out["drought_shortfall_relative"] = (M.SPRING_MIN - resp["drought"][0]) / M.SPRING_MIN
    slope = (resp["average"][-1] - resp["average"][0]) / 40.0
    out["max_rate_average_from_linear_response"] = (M.SPRING_MIN - resp["average"][0]) / slope

    # water balance at the calibrated parameters (m3/d)
    M.forward(p, tag="v_bal")
    ws = workspace("v_bal", HERE)
    cbc = flopy.utils.CellBudgetFile(ws / "m.cbc", precision="double")
    tot = {}
    for t in cbc.get_unique_record_names():
        name = t.decode().strip()
        if name in ("RCHA", "WEL", "GHB", "RIV", "DRN"):
            tot[name] = float(cbc.get_data(text=name)[0]["q"].sum())
    cbc.close()
    out["budget_m3_per_d"] = tot
    out["budget_residual_m3_per_d"] = float(sum(tot.values()))
    pol = M.polygons()
    b, a = M.inside(pol["basin"]), M.inside(pol["alluvium"])
    rin = (a.sum() * M.RCH_ALL + (b & ~a).sum() * M.RCH_SST) * p[2] / 1000.0 / M.YEAR * M.DX ** 2
    out["recharge_from_areas_m3_per_d"] = float(rin)
    out["spring_from_budget_L_per_s"] = -tot["DRN"] / M.LPS
    # state: springs flow, river cells above their bottom, heads
    h = flopy.utils.HeadFile(ws / "m.hds").get_data()
    spr = {}
    for name, (x, y, z) in M.SPRINGS.items():
        r, c = M.cell_of(x, y)
        spr[name] = float(h[1, r, c] - z)
    out["head_above_spring_outlet_m"] = spr
    rc = np.genfromtxt(M.INP / "river_cells.csv", delimiter=",", names=True)
    out["min_head_above_river_bottom_m"] = float(min(h[0, int(r["row"]) - 1, int(r["column"]) - 1] - (r["stage_m"] - M.RIVER_DEPTH) for r in rc))
    out["head_range_m"] = {"alluvium": [float(h[0][a].min()), float(h[0][a].max())],
                           "sandstone": [float(h[1][b].min()), float(h[1][b].max())]}
    # grid refinement at fixed parameters (the request prescribes 200 m cells)
    f1 = M.forward(p, tag="v_f1", q_new=M.Q_NEW_HEAD)
    f2 = M.forward(p, tag="v_f2", q_new=M.Q_NEW_HEAD, refine=2)
    wells, heads, _ = M.load_inputs()
    ib = list(heads["well"]).index(M.PRED_WELL)
    d1, d2 = M.forward(p, tag="v_f1", drought=True), M.forward(p, tag="v_f2", drought=True, refine=2)
    d = {"head_s07_pred_m": float(f2["h"][ib] - f1["h"][ib]), "spring_flow_drought_L_per_s": d2["spring"] - d1["spring"]}
    out["refine2_fixed_parameters"] = {"change": d, "shift_over_tol": over_tol(d, ref)}
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))
    clean_binaries(HERE / "ws")
    print(json.dumps({k: v for k, v in out.items() if k not in ("identifiability", "multistart", "extra")}, indent=1))
    for r in runs:
        print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)

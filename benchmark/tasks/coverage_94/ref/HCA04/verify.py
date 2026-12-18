"""HCA04 verification: multi-start + Nelder-Mead, optimiser spread, sensitivity with halved perturbation, solver
closure levels, water balance of the creek and of the aquifer, state checks. Writes verification.json.
python verify.py [njobs]"""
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

KEYS = list(M.TOL)
STARTS = [[6.0, 1.2, 0.012], [190.0, 45.0, 4.5], [8.0, 40.0, 3.0], [150.0, 2.0, 0.02], [60.0, 8.0, 0.2], [20.0, 20.0, 0.05]]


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
    out["optimiser_spread"] = {k: float(max(abs(r[k] - ref[k]) for r in runs)) for k in KEYS}
    out["optimiser_spread_over_tol"] = over_tol(out["optimiser_spread"], ref)

    heads, seep, zone = M.load_inputs()
    p = [ref["k_zone1_m_per_d"], extra["k_zone2_m_per_d"], ref["streambed_k_m_per_d"]]
    base = M.forward(p, heads, seep, zone, tag="v_base")
    pred = M.forward(p, heads, seep, zone, tag="v_pred", new_well=True)
    # sensitivity with the stated +1 % and with +0.5 % and +2 %
    sens = {}
    for f in (0.02, 0.01, 0.005):
        q = M.forward([p[0], p[1], (1 + f) * p[2]], heads, seep, zone, tag="v_pert", new_well=True)["q"]["S5"]
        sens[f"+{f * 100:g}%"] = (q - pred["q"]["S5"]) / f
    out["sensitivity_vs_perturbation"] = sens
    out["sensitivity_halved_change_over_tol"] = abs(sens["+0.5%"] - sens["+1%"]) / (M.TOL["sens_flow_s5_to_streambed_k_L_per_s"][1] * abs(sens["+1%"]))

    # solver-setting scan of the sensitivity at the calibrated parameters (+1 % as in the request)
    scan_cases = {
        "reference (1e-9 m, 1e-10 m, 1e-8 m3/d)": None,
        "MF6 defaults (CG)": {},
        "MF6 defaults with BICGSTAB": {"linear_acceleration": "BICGSTAB"},
        "COMPLEXITY MODERATE": {"complexity": "MODERATE"},
        "1e-4 m, 1e-4 m, 1e-2 m3/d": {"outer_dvclose": 1e-4, "inner_dvclose": 1e-4, "rcloserecord": 1e-2},
        "1e-5 m, 1e-5 m, 1e-3 m3/d": {"outer_dvclose": 1e-5, "inner_dvclose": 1e-5, "rcloserecord": 1e-3},
        "delivered file (0.02 m, 0.01 m, 50 m3/d)": {"complexity": "SIMPLE", "outer_dvclose": 0.02, "outer_maximum": 50,
                                                     "inner_dvclose": 0.01, "rcloserecord": 50.0, "inner_maximum": 100,
                                                     "linear_acceleration": "BICGSTAB"},
    }
    scan = {}
    tolS = M.TOL["sens_flow_s5_to_streambed_k_L_per_s"][1]
    for name, kw in scan_cases.items():
        q0 = M.forward(p, heads, seep, zone, tag="v_scan", new_well=True, ims_kw=kw)["q"]["S5"]
        q1 = M.forward([p[0], p[1], 1.01 * p[2]], heads, seep, zone, tag="v_scan", new_well=True, ims_kw=kw)["q"]["S5"]
        scan[name] = {"flow_s5_pred_L_per_s": q0, "sensitivity": (q1 - q0) / 0.01}
    sref = scan["reference (1e-9 m, 1e-10 m, 1e-8 m3/d)"]["sensitivity"]
    for name in scan:
        scan[name]["sensitivity_shift_over_tol"] = abs(scan[name]["sensitivity"] - sref) / (tolS * abs(sref))
    out["solver_setting_scan"] = scan

    # water balance of the creek and of the aquifer in the prediction run (m3/d)
    ws = workspace("v_pred", HERE)
    cbc = flopy.utils.CellBudgetFile(ws / "mc.cbc", precision="double")
    tot = {}
    for t in cbc.get_unique_record_names():
        name = t.decode().strip()
        if name in ("RCHA", "WEL", "GHB", "SFR"):
            tot[name] = float(cbc.get_data(text=name)[0]["q"].sum())
    cbc.close()
    inflow = float(seep["flow_L_per_s"][seep["station"] == "S1"][0]) * M.LPS
    out["aquifer_budget_m3_per_d_prediction"] = tot
    out["aquifer_budget_residual_m3_per_d"] = float(sum(tot.values()))
    out["creek_balance_prediction"] = {"inflow": inflow, "gain_from_aquifer": -tot["SFR"],
                                       "inflow_plus_gain_L_per_s": (inflow - tot["SFR"]) / M.LPS,
                                       "flow_s5_L_per_s": pred["q"]["S5"]}
    # state checks: heads below land surface, wet creek
    gwf = flopy.mf6.MFSimulation.load(sim_ws=str(M.INP / "model"), verbosity_level=0).get_model("mc")
    top, idomain = gwf.dis.top.array, gwf.dis.idomain.array[0]
    out["max_head_minus_land_surface_m"] = {"calibrated": float(np.where(idomain == 1, base["hfield"] - top, -99).max()),
                                            "prediction": float(np.where(idomain == 1, pred["hfield"] - top, -99).max())}
    out["min_station_flow_prediction_L_per_s"] = min(pred["q"].values())
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))
    clean_binaries(HERE / "ws")
    print(json.dumps({k: v for k, v in out.items() if k not in ("identifiability", "multistart")}, indent=1))
    for r in runs:
        print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)

"""Independent verification of XFW03 (writes verification.json).
- time refinement: daily -> 6-hour steps; Newton-Raphson formulation
- grid refinement: 250 ft -> 83.3 ft cells (same lake footprint, brook, well and boundary positions)
- hand checks: lake water balance over Jun 1 - Sep 30 from the LAK budget (storage change = sum of terms);
  weir equation (ft, s; Cd = 0.61) for the simulated Oct 31 outflow vs the stage
"""
import os, sys, json
import numpy as np
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model  # noqa: E402
import flopy  # noqa: E402

TOL = {"lake_stage_oct31_ft": ("abs", 0.02), "outlet_cessation_day": ("abs", 3.0),
       "brook_gauge_jun15_cfs": ("rel", 0.05), "lake_net_gw_inflow_acft_jun_sep": ("rel", 0.05)}
VARS = {"reference": {}, "dt_6h": dict(nstp_per_day=4), "newton": dict(newton=True), "grid_83ft": dict(cell_div=3)}


def _one(a):
    n, c = a
    return n, model.run(os.path.join(HERE, "verify_runs", n), c)


def hand_checks(ref):
    ws = os.path.join(HERE, "verify_runs", "reference")
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "xfw03.lak.cbc"))
    names = [n.decode().strip() for n in cb.get_unique_record_names()]
    times = np.array(cb.get_times())
    t = times - 1.0
    sel = np.where((t > 61.0 + 1e-9) & (t <= 183.0 + 1e-9))[0]
    dts = np.diff(np.concatenate([[0.0], times]))
    tot = {}
    for nm in names:
        if nm in ("FLOW-JA-FACE",):
            continue
        v = 0.0
        for i in sel:
            d = cb.get_data(idx=None, kstpkper=cb.get_kstpkper()[i], text=nm)
            v += float(sum(r["q"].sum() for r in d)) * dts[i]
        tot[nm] = v / model.AC_FT
    lo = np.genfromtxt(os.path.join(ws, "xfw03.lak.csv"), delimiter=",", names=True)
    stage = lo["STAGE"][-1]
    q_model = abs(lo["OUTQ"][-1]) / model.CFS
    h = stage - 1047.5
    w = 3.66 * 3.28084
    q_hand = 2.0 / 3.0 * 0.61 * w * np.sqrt(2 * 9.80665 * 3.28081) * max(h, 0.0) ** 1.5
    return {"lak_budget_terms_jun_sep_acft": tot,
            "lak_budget_sum_acft (should be ~0; STORAGE included)": float(sum(tot.values())),
            "gw_term_jun_sep_acft": tot.get("GWF"), "model_key_net_gw_inflow_acft": ref["lake_net_gw_inflow_acft_jun_sep"],
            "oct31_stage_ft": float(stage), "oct31_outflow_model_cfs": float(q_model), "oct31_outflow_weir_hand_cfs": float(q_hand)}


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as ex:
        res = dict(ex.map(_one, VARS.items()))
    ref = res["reference"]
    out = {"runs": res, "max_shift_over_tol": {}, "hand_checks": hand_checks(ref)}
    for n, v in res.items():
        out["max_shift_over_tol"][n] = {k: round(abs(v[k] - ref[k]) / (t if kind == "abs" else t * abs(ref[k])), 3)
                                        for k, (kind, t) in TOL.items()}
    json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))

"""Independent verification of XFW01 (writes verification.json).
- grid refinement: 100 ft -> 33.33 ft cells (all wells stay at cell centres; r0 = sqrt(A/8pi) follows the cell)
- time refinement: 1 -> 4 time steps per day
- alternative formulation: Newton-Raphson; MAW wellbore storage off; different STRT (120 vs 100 ft)
- hand check of the graded quantities from the reference run: cumulative Thiem+skin conductances, cascading rule
  q_upper = C_u (h_cell - 60), q_lower = C_l (h_cell - h_well), q_upper + q_lower = pumping rate, budget closure
"""
import os, sys, json
import numpy as np
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model  # noqa: E402
import flopy  # noqa: E402

VARS = {"reference": {}, "dt_4_steps_per_day": dict(nstp_day=4), "grid_33ft": dict(cell=100.0 / 3.0),
        "newton": dict(newton=True), "no_well_storage": dict(well_storage=False), "strt_100": dict(strt=100.0)}
TOL = {"pw3_level_ft": ("abs", 1.0), "pw3_upper_sand_pct": ("abs", 2.0),
       "mw1_drawdown_ft": ("rel", 0.05), "mw2_drawdown_ft": ("rel", 0.05)}


def _one(a):
    n, c = a
    return n, model.run(os.path.join(HERE, "verify_runs", n), c)


def hand_check():
    ws = os.path.join(HERE, "verify_runs", "reference")
    hds = flopy.utils.HeadFile(os.path.join(ws, "xfw01.hds"))
    h = hds.get_data(kstpkper=hds.get_kstpkper()[-1])
    mh = flopy.utils.HeadFile(os.path.join(ws, "xfw01.maw.hds"), text="HEAD")
    hw = mh.get_data(kstpkper=mh.get_kstpkper()[-1]).ravel()[0]
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "xfw01.maw.cbc"))
    kk = cb.get_kstpkper()[-1]
    g = cb.get_data(text="GWF", kstpkper=kk)[0]
    rate = cb.get_data(text="RATE", kstpkper=kk)[0]
    q = g["q"][g["node"] == 1]
    r0 = np.sqrt(100.0 ** 2 / (8 * np.pi))
    cu = 1.0 / (np.log(r0 / 1.0) / (2 * np.pi * 50.0 * 25.0) + np.log(1.0 / 0.5) / (2 * np.pi * 12.0 * 12.0))
    cl = 1.0 / (np.log(r0 / 1.0) / (2 * np.pi * 40.0 * 100.0) + np.log(1.0 / 0.5) / (2 * np.pi * 12.0 * 30.0))
    h2, h4 = h[1, 40, 40], h[3, 40, 40]
    lst = open(os.path.join(ws, "xfw01.lst")).read()
    disc = [float(l.split()[-1]) for l in lst.splitlines() if "PERCENT DISCREPANCY" in l]
    import csv
    last_gpm = float(list(csv.DictReader(open(os.path.join(model.INP, "pw3_meter_2024.csv"))))[-1]["pumping_gpm"])
    return {"r0_ft": r0, "C_upper": cu, "C_lower": cl, "h_cell_upper": float(h2), "h_cell_lower": float(h4),
            "h_well": float(hw), "q_upper_model": float(q[0]), "q_upper_hand_cu_h2_minus_60": float(cu * (h2 - 60.0)),
            "q_lower_model": float(q[1]), "q_lower_hand_cl_h4_minus_hw": float(cl * (h4 - hw)),
            "pump_rate_model": float(-rate["q"][0]), "pump_rate_from_meter_ft3d": last_gpm * model.GPM,
            "upper_pct_hand": float(100 * cu * (h2 - 60.0) / (last_gpm * model.GPM)),
            "max_abs_budget_discrepancy_pct": max(abs(d) for d in disc)}


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=6) as ex:
        res = dict(ex.map(_one, VARS.items()))
    ref = res["reference"]
    out = {"runs": res, "max_shift_over_tol": {}, "hand_check": hand_check()}
    for n, v in res.items():
        out["max_shift_over_tol"][n] = {k: round(abs(v[k] - ref[k]) / (t if kind == "abs" else t * abs(ref[k])), 3)
                                        for k, (kind, t) in TOL.items()}
    json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))

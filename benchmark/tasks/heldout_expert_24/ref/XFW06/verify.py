"""Independent verification of XFW06 (writes verification.json).
- time refinement: 24 steps/yr (tsmult 1.15) -> 72 steps/yr (tsmult 1.05); Newton-Raphson formulation
- grid refinement: Voronoi grid with half the generator spacing (3,200 cells/layer; same fault/wall alignment,
  monitoring and pumping wells remain generator points) -> recalibration + prediction
- calibration check: synthetic-truth recovery (observations were generated with K_fault = 0.020 ft/d + 0.25 ft
  noise on the task grid) and the RMSE profile around the optimum (unique minimum)
- mass balance: spring discharge recomputed by hand from the drain cells' heads, sum C (h - 1200)
"""
import os, sys, json, shutil
import numpy as np
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model  # noqa: E402
import make_inputs as mk  # noqa: E402
import flopy  # noqa: E402

TOL = {"k_fault_ft_per_d": ("rel", 0.10), "spring_flow_ss_cfs": ("rel", 0.03),
       "spring_flow_2yr_cfs": ("rel", 0.06), "mw5_drawdown_2yr_ft": ("rel", 0.08)}
FINE = os.path.join(HERE, "verify_runs", "fine_inputs")


def make_fine():
    os.makedirs(FINE, exist_ok=True)
    pts = mk.build_points(scale=2.0)
    cells = mk.voronoi_cells(pts)
    verts, cell2d = mk.to_disv(pts, cells)
    json.dump({"nvert": len(verts), "ncpl": len(cell2d), "vertices": verts, "cell2d": cell2d},
              open(os.path.join(FINE, "grid_voronoi.json"), "w"))
    for f in ("observation_wells.csv", "fault_and_wall.geojson"):
        shutil.copy(os.path.join(model.INP, f), FINE)


def _one(a):
    n, c = a
    ws = os.path.join(HERE, "verify_runs", n)
    saved = model.INP
    if n == "grid_fine":
        model.INP = FINE
    try:
        return n, model.solve(ws, c)
    finally:
        model.INP = saved


def hand_checks(ref):
    prof = {f"{k:.4f}": round(model.rmse(os.path.join(HERE, "verify_runs", "prof"), k, {}), 4)
            for k in (0.010, 0.015, 0.018, ref["k_fault_ft_per_d"], 0.023, 0.026, 0.030)}
    ws = os.path.join(HERE, "verify_runs", "reference", "predict")
    sim, gwf, info = model.build(os.path.join(HERE, "verify_runs", "rebuild"), ref["k_fault_ft_per_d"], {})
    hds = flopy.utils.HeadFile(os.path.join(ws, "xfw06.hds"))
    kk = hds.get_kstpkper()
    out = {"synthetic_true_k_fault": 0.020, "fitted_k_fault": ref["k_fault_ft_per_d"], "rmse_profile_ft": prof}
    for lab, k in (("ss", kk[0]), ("2yr", kk[-1])):
        h = hds.get_data(kstpkper=k)[0, 0]
        q = sum(model.SPRING_LEAK * info["polys"][i].area * max(h[i] - 1200.0, 0.0) for i in info["zone"])
        out[f"spring_flow_{lab}_hand_cfs"] = q / model.CFS
    out["spring_flow_ss_model_cfs"] = ref["spring_flow_ss_cfs"]
    out["spring_flow_2yr_model_cfs"] = ref["spring_flow_2yr_cfs"]
    lst = open(os.path.join(ws, "xfw06.lst")).read()
    out["max_abs_budget_discrepancy_pct"] = max(abs(float(l.split()[-1])) for l in lst.splitlines()
                                                if "PERCENT DISCREPANCY" in l)
    return out


if __name__ == "__main__":
    make_fine()
    vars_ = {"reference": {}, "dt_72_steps": dict(nstp=72, tsmult=1.05), "newton": dict(newton=True), "grid_fine": {}}
    with ProcessPoolExecutor(max_workers=4) as ex:
        res = dict(ex.map(_one, vars_.items()))
    ref = res["reference"]
    out = {"runs": res, "max_shift_over_tol": {}, "hand_checks": hand_checks(ref)}
    for n, v in res.items():
        out["max_shift_over_tol"][n] = {k: round(abs(v[k] - ref[k]) / (t if kind == "abs" else t * abs(ref[k])), 3)
                                        for k, (kind, t) in TOL.items()}
    json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))

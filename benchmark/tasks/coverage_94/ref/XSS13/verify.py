"""XSS13 verification -> verify.json.   Run on a compute node:  sr <dir> verify.py   (about 6 minutes)
1. Grid refinement of the delivered flow simulation (same site functions, tight flow solver): plan x 3, layers x 3
   (the water-table layer is not split), both.
2. Length of the age run and time stepping.
3. Independent checks: (a) flow-weighted mean age of all discharge = water volume in storage / total discharge
   (volume from the grids, the heads and the porosity); (b) the same site on ONE grid at the child's resolution
   (plan and layers) over the whole valley: no GWF-GWF, no GNC, no GWT-GWT.
4. What the text leaves open: XT3D, ATV, exchange options, solver closure, one period with the wells moved.
5. The missing value: effective porosity over its plausible range.
6. States of the reference run."""
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import model as M, make_inputs as MI
import common as C

t0 = time.time()
ws = C.scratch("XSS13", "verify")
ref = M.solve({}, ws); info = ref.pop("_info")
out = {"reference": ref, "tol": M.TOL}
flows = {}


def flow(tag, var):
    if tag not in flows:
        d = C.scratch("XSS13", "vflow_" + tag); MI.build(d, var); flows[tag] = str(d)
    return flows[tag]


def cmp(name, v, note):
    if "flow" in v:
        v = dict(v); v["flow_dir"] = flow(*v.pop("flow"))
    a = M.solve(v, ws); i = a.pop("_info")
    s = C.shifts(ref, a, M.TOL)
    worst = max(x["ratio"] for x in s.values())
    print(f"{name:26s} max shift/tol = {worst:5.2f}  " + " ".join(f"{x['value']:.2f}({100 * (x['value'] / x['ref'] - 1):+.1f}%)" for x in s.values()), flush=True)
    return {"note": note, "answer": a, "shift_percent": {k: round(100 * (x["value"] / x["ref"] - 1), 2) for k, x in s.items()},
            "max_shift_over_tol": round(worst, 3), "mf6_s": round(i["mf6_s"], 1),
            "mean_age_all_discharge_yr": i["mean_age_all_discharge_yr"], "water_volume_over_discharge_yr": i["water_volume_over_discharge_yr"]}


out["refinement"] = {
    "plan_x3": cmp("plan x3", {"flow": ("f3", {"f": 3})}, "both grids refined 3 x in plan (regional 166.7 ft, wellfield 55.6 ft)"),
    "layers_x3": cmp("layers x3", {"flow": ("z3", {"fz": 3})}, "every layer below the water-table layer split in 3 (regional 19, wellfield 37 layers)"),
    "plan_x3_layers_x3": cmp("plan x3, layers x3", {"flow": ("f3z3", {"f": 3, "fz": 3})}, "both"),
}
out["run_length"] = {
    "one_step_1e6_yr": cmp("1e6 yr, 1 step", {"years": 1e6}, "reference is one step of 1e7 years"),
    "one_step_1e8_yr": cmp("1e8 yr, 1 step", {"years": 1e8}, ""),
    "2000_yr_100_steps": cmp("2000 yr, 100 steps", {"years": 2000, "nstp": 100}, "20-year steps"),
    "one_step_1e5_yr": cmp("1e5 yr, 1 step", {"years": 1e5}, ""),
    "one_step_1e4_yr": cmp("1e4 yr, 1 step", {"years": 1e4}, ""),
}
out["independent"] = {
    "global_age_balance": {"mean_age_all_discharge_yr": info["mean_age_all_discharge_yr"],
                           "water_volume_over_discharge_yr": info["water_volume_over_discharge_yr"],
                           "note": "sum(Q_out * age) / sum(Q_out) over all WEL, RIV and GHB outflow cells of both models, against "
                                   "porosity * saturated volume / total discharge computed from the grids and heads"},
    "single_grid": cmp("single grid", {"flow": ("single", {"single": 1})}, "whole valley on one 166.7 ft, 13-layer grid: no exchange of any kind"),
}
out["open_choices"] = {
    "xt3d_off": cmp("XT3D off", {"xt3d_off": 1}, "DSP with XT3D_OFF in both transport models"),
    "atv_equal_ath1": cmp("ATV = 10 ft", {"atv": 10.0}, "transverse dispersivity for vertical flow 10 ft instead of 1 ft"),
    "exchange_defaults": cmp("GWT-GWT defaults", {"exg_adv_default": 1}, "GWT-GWT exchange without ADV_SCHEME"),
    "transport_closure": cmp("age IMS 1e-7", {"t_dvclose": 1e-7}, "tighter transport closure"),
    "one_period_with_wells": cmp("one period, wells moved", {"one_period_with_wells": 1}, "NPER = 1 with the WEL data moved to period 1"),
    "flow_ims_0.001_10": cmp("flow IMS 0.001/10", {"keep_flow_ims": 1, "flow": ("i1", {"ims": [0.001, 10.0]})}, "flow closure 0.001 ft / 10 ft3/d (budget error about 0.1 %)"),
}
out["not_open_but_measured"] = {
    "arithmetic_mean_of_well_cells": cmp("arithmetic well mean", {"mean_arithmetic": 1}, "plain mean of the well cells instead of the flow-weighted mean the text defines"),
    "one_step_1000_yr": cmp("1000 yr, 1 step", {"years": 1000}, "violates the stated doubling test"),
    "flow_ims_0.01_100": cmp("flow IMS 0.01/100", {"keep_flow_ims": 1, "flow": ("i2", {"ims": [0.01, 100.0]})}, "flow closure 0.01 ft / 100 ft3/d: budget errors near 1 %, violates the stated 0.05 %"),
}
out["missing_value_porosity"] = {str(p): cmp(f"porosity {p}", {"porosity": p}, "") for p in (0.15, 0.20, 0.25, 0.30, 0.35)}
out["states"] = {k: v for k, v in info.items() if k not in ("ws", "well_cell_ages_yr")}
out["states"]["well_cell_ages_yr"] = info["well_cell_ages_yr"]
assert all(x["max_shift_over_tol"] < 0.5 for x in out["refinement"].values())
assert out["independent"]["single_grid"]["max_shift_over_tol"] < 0.5
assert abs(info["mean_age_all_discharge_yr"] / info["water_volume_over_discharge_yr"] - 1) < 1e-3
assert all(x["max_shift_over_tol"] < 0.5 for x in out["open_choices"].values())
assert min(x["max_shift_over_tol"] for x in out["missing_value_porosity"].values()) > 1.5
assert info["age_reg_age_min_yr"] > 0 and info["age_wf_age_min_yr"] > 0
out["seconds"] = round(time.time() - t0, 1)
(Path(__file__).resolve().parent / "verify.json").write_text(json.dumps(out, indent=1, default=str))
C.clean_binaries(C.DRAFT / "scratch" / "XSS13")
print("verify.json written,", out["seconds"], "s")

"""MSC01 trap runs: each variant changes one thing; the shift of every key is given in units of its tolerance."""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model

TOL = {"outflow_base_Ls": ("rel", 0.01), "gain_change_drought_Ls": ("rel", 0.05),
       "depletion_emergency_Ls": ("rel", 0.06), "drawdown_obs_m": ("rel", 0.05)}
ref, _ = model.run()
TRAPS = {
    "trap1_unit_conversion": (dict(ls=3.6), "L/s converted with 3.6 (m3/h) instead of 86.4 (m3/d) for wells and stream inflow"),
    "trap2_storage_confined_layer1": (dict(confined_l1=True), "layer 1 left at the MF6 defaults icelltype=0 / iconvert=0 (confined T, no specific yield)"),
    "trap2b_storage_all_steady": (dict(steady_drought=True), "no TRANSIENT keyword: the drought periods are solved as steady state"),
    "trap3_period_block_replaces_list": (dict(drop_p1=True), "year-2 WEL block lists only the two wells whose rate changes: MF6 replaces the whole list, so well P1 stops"),
}
for name, (kw, what) in TRAPS.items():
    try:
        ans, _ = model.run(**kw)
    except Exception as ex:   # a trap that makes MF6 fail is not a silent trap
        (HERE / f"{name}.json").write_text(json.dumps({"what": what, "failed": str(ex)}, indent=1))
        print(name, "FAILED", ex)
        continue
    out = {"what": what, "keys": {}}
    for k, (kind, tol) in TOL.items():
        shift = (ans[k] - ref[k]) / (abs(ref[k]) * tol if kind == "rel" else tol)
        out["keys"][k] = {"reference": round(ref[k], 4), "trap": round(ans[k], 4), "shift_in_tol": round(shift, 2)}
    out["max_abs_shift_in_tol"] = max(abs(v["shift_in_tol"]) for v in out["keys"].values())
    (HERE / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(name, {k: v["shift_in_tol"] for k, v in out["keys"].items()}, {k: v["trap"] for k, v in out["keys"].items()})

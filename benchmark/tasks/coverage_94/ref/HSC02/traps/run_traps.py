"""HSC02 trap runs: each variant changes one thing; shifts are given in units of the tolerance of each key."""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model

TOL = {"head_p12_ref_m": ("abs", 0.03), "river_volume_change_1000m3": ("rel", 0.05),
       "drawdown_p7_end_m": ("rel", 0.07), "river_gain_change_Ls": ("rel", 0.05)}
ref, _ = model.run()
TRAPS = {
    "trap1_existing_model_all_steady": (dict(transient=False), "STO file used as provided: every stress period is steady state"),
    "trap2_tvs_ignored_without_sto_block": (dict(sto_blocks_at_tvs=False), "TVS file correct, but the STO file has PERIOD blocks only in periods 1 and 2: MF6 6.8.1 never reads the TVS data of periods 4 and 9"),
    "trap3_tvk_k_without_k33": (dict(tvk_k33=False), "TVK sets only K: K33 keeps the old value (the silt stays an aquitard under the lake)"),
    "trap4_storage_no_fill": (dict(disable_integration=True), "the storage created by dredging is not filled from the aquifer (DISABLE_STORAGE_CHANGE_INTEGRATION, equivalent to restarting with a new Sy)"),
    "trap4b_storage_sy_unchanged": (dict(use_tvs=False), "only K is changed; specific yield of the lake cells stays 0.20"),
    "trap5_unit_net_loss": (dict(net_loss=280.0 / 1000.0 / 365.0 / 3600.0), "280 mm/yr converted with 365 x 3600 s per year (the factor 24 is lost): the model works in seconds, the loss is 24 times too large"),
    "trap6_stage2_not_split": (dict(split=False), "stage 2 applied at the start of the stress period that contains 1 Aug 2028 (1 May 2028) instead of splitting the period"),
    "trap7_data_issue_stage2_uncorrected": (dict(fix_swap=False), "stage-2 polygon used as given ([northing, easting]): no cell lies inside it"),
    "trap8_geometry_no_origin": (dict(use_origin=False), "cell centres computed without XORIGIN / YORIGIN of the DIS file: no cell lies inside either polygon"),
}
for name, (kw, what) in TRAPS.items():
    try:
        ans, _ = model.run(**kw)
    except Exception as ex:
        (HERE / f"{name}.json").write_text(json.dumps({"what": what, "failed": str(ex)}, indent=1))
        print(name, "FAILED", ex)
        continue
    out = {"what": what, "keys": {}}
    for k, (kind, tol) in TOL.items():
        shift = (ans[k] - ref[k]) / (abs(ref[k]) * tol if kind == "rel" else tol)
        out["keys"][k] = {"reference": round(float(ref[k]), 4), "trap": round(float(ans[k]), 4), "shift_in_tol": round(float(shift), 2)}
    out["max_abs_shift_in_tol"] = max(abs(v["shift_in_tol"]) for v in out["keys"].values())
    (HERE / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(name, {k: v["shift_in_tol"] for k, v in out["keys"].items()}, [v["trap"] for v in out["keys"].values()])

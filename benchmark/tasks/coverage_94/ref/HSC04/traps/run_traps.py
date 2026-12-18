"""HSC04 trap runs: each variant changes one thing; shifts are given in units of the tolerance of each key."""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model

TOL = {"temp_bw_present_C": ("abs", 0.3), "temp_rise_bw_C": ("rel", 0.08), "heat_stored_east_change_MWh": ("rel", 0.05)}
ref, _ = model.run()
TRAPS = {
    "trap1_existing_model_ctp_on_shared_edge": (dict(keep_ctp=True), "constant-temperature package (11 C) of the Eastfield heat model left on the cells of the shared edge"),
    "trap2_no_gwe_gwe_exchange": (dict(gwegwe=False), "flow models joined by GWF-GWF but no GWE-GWE exchange: MF6 runs and the water that crosses the edge arrives with zero energy"),
    "trap3_link_ghb_left": (dict(keep_link=True), "the `link` general-head boundaries of both flow models left in place next to the exchange"),
    "trap4_unit_m3_per_h_as_m3_per_d": (dict(q_factor=1.0), "plant flow of the table (m3/h) used as m3/d"),
    "trap5_schedule_as_annual_mean": (dict(annual_mean=True), "planned operation replaced by its annual mean flow and flow-weighted mean temperature (no monthly schedule)"),
    "trap5b_schedule_linear_interpolation": (dict(ts_method="linear"), "monthly table interpolated linearly between month starts instead of holding each month's value"),
    "not_listed_exchange_advection_upstream_default": (dict(exg_adv=None), "ADV_SCHEME of the GWE-GWE exchange left at its default (upstream); an open choice, below tol/2"),
    "not_listed_hwva_as_area": (dict(hwva=25.0 * 10.0), "HWVA of the exchange given as a face area instead of a width; below tol"),
}
for name, (kw, what) in TRAPS.items():
    try:
        ans, ex = model.run(**kw)
    except Exception as e:
        (HERE / f"{name}.json").write_text(json.dumps({"what": what, "failed": str(e)[:300]}, indent=1))
        print(name, "FAILED", str(e)[:200])
        continue
    out = {"what": what, "keys": {}}
    for k, (kind, tol) in TOL.items():
        shift = (ans[k] - ref[k]) / (abs(ref[k]) * tol if kind == "rel" else tol)
        out["keys"][k] = {"reference": round(float(ref[k]), 4), "trap": round(float(ans[k]), 4), "shift_in_tol": round(float(shift), 2)}
    out["max_abs_shift_in_tol"] = max(abs(v["shift_in_tol"]) for v in out["keys"].values())
    out["temperature_range_C"] = [round(ex["planned"]["tmin"], 2), round(ex["planned"]["tmax"], 2)]
    (HERE / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(name, {k: v["shift_in_tol"] for k, v in out["keys"].items()}, [v["trap"] for v in out["keys"].values()], out["temperature_range_C"])
# trap 6 is an extraction error on the reference run: heat capacity of the water only (porosity x 1000 x 4184)
frac = 0.25 * 1000.0 * 4184.0 / (0.25 * 1000.0 * 4184.0 + 0.75 * 2650.0 * 800.0)
k = "heat_stored_east_change_MWh"
out = {"what": "stored heat computed with the heat capacity of the pore water only (solids left out)",
       "keys": {k: {"reference": round(float(ref[k]), 4), "trap": round(float(ref[k] * frac), 4),
                    "shift_in_tol": round(float((frac - 1.0) / TOL[k][1]), 2)}}}
out["max_abs_shift_in_tol"] = abs(out["keys"][k]["shift_in_tol"])
(HERE / "trap6_stored_heat_water_only.json").write_text(json.dumps(out, indent=1))
print("trap6_stored_heat_water_only", out["keys"][k])

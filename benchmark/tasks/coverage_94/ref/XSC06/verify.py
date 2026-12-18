"""XSC06 verification. Usage: verify.py [name ...]; each variant writes verify_<name>.json, 'summary' collects them.
 steps_24 / steps_36  time steps per year (12 in the provided model)
 balance              water balance of the difference wellfield - base at the end of 2045, and states
"""
import json, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model

TOL = {"toe_base_m": ("abs", 10.0), "toe_advance_m": ("rel", 0.08), "drawdown_ow1_3months_m": ("rel", 0.10),
       "fw_head_mw3_m": ("abs", 0.03), "creek_salinity_change_kgm3": ("rel", 0.08), "sea_discharge_change_m3d": ("rel", 0.05)}
ref = json.loads((HERE / "answer.json").read_text())
V = {"steps_24": dict(steps=24), "steps_36": dict(steps=36), "balance": dict()}
if sys.argv[1:] == ["summary"]:
    out = {"reference": ref, "variants": {n: json.loads((HERE / f"verify_{n}.json").read_text()) for n in V if (HERE / f"verify_{n}.json").exists()}}
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    sys.exit()
for name in sys.argv[1:] or list(V):
    t0 = time.time()
    a, ex = model.run(**V[name])
    out = {k: {"value": round(float(a[k]), 4), "change_in_tol": round(float((a[k] - ref[k]) / (abs(ref[k]) * t if kind == "rel" else t)), 3)}
           for k, (kind, t) in TOL.items()}
    out["runtime_s"] = round(time.time() - t0, 1)
    if name == "balance":
        b, w = ex["base"], ex["wellfield"]
        d = lambda k: w[k] - b[k]
        out = {"runtime_reference_s": out["runtime_s"],
               "difference_wellfield_minus_base_end_2045_m3d": {
                   "new_wells": -2400.0, "less_discharge_to_sea": d("sea_net_out"), "less_creek_outflow": d("creek_q_mean"),
                   "less_drain_flow": d("drn_to_mvr"), "more_inland_inflow": -(d("all_ghb_net_out") - d("sea_net_out")),
                   "note": "new pumping 2400 m3/d = less sea discharge + less creek and drain flow + more inland inflow + storage"},
               "states": {k: {"hmin": ex[k]["hmin"], "hmax": ex[k]["hmax"], "cmin": ex[k]["cmin"], "cmax": ex[k]["cmax"],
                              "flow_budget_discrepancy_pct": ex[k]["disc_gwf"], "mass_budget_discrepancy_pct": ex[k]["disc_gwt"],
                              "concentration_in_new_well_cells_kgm3": ex[k]["c_wells_end"]} for k in ex},
               "mw3": {"native_head_m": w["h_mw3"], "concentration_kgm3": w["c_mw3"], "freshwater_head_m": w["hf_mw3"]}}
    (HERE / f"verify_{name}.json").write_text(json.dumps(out, indent=1, default=float))
    print(name, json.dumps(out, default=float)[:900], flush=True)

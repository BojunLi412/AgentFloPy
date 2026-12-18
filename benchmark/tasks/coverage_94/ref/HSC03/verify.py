"""HSC03 verification. Usage: verify.py [name ...]. Each variant writes verify_<name>.json; verify.py summary collects
them into verify.json.
 grid_2x        every column and layer halved (5 / 12.5 m columns, 0.5 m layers)
 steps_24       24 instead of 12 time steps per year (spin-up and scenario)
 spinup_300     300 instead of 150 years of spin-up (is 2025 a steady state?)
 mass_balance   salt mass increase from the concentrations against the cumulative boundary terms of the GWT budget
"""
import json, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model

TOL = {"toe_2025_m": ("abs", 12.0), "toe_shift_2100_m": ("abs", 5.0), "canal_flow_change_m3d": ("rel", 0.05),
       "salt_mass_increase_t": ("rel", 0.06)}
ref = json.loads((HERE / "answer.json").read_text())
V = {"grid_2x": dict(rx=2, rz=2), "steps_24": dict(steps_per_year=24, spin_steps_per_year=24), "spinup_300": dict(spinup_yr=300),
     "mass_balance": dict()}
if sys.argv[1:] == ["summary"]:
    out = {"reference": ref, "variants": {}}
    for n in V:
        f = HERE / f"verify_{n}.json"
        if f.exists():
            out["variants"][n] = json.loads(f.read_text())
    (HERE / "verify.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    sys.exit()
for name in sys.argv[1:] or list(V):
    t0 = time.time()
    a, ex = model.run(**V[name])
    out = {k: {"value": round(float(a[k]), 4),
               "change_in_tol": round(float((a[k] - ref[k]) / (abs(ref[k]) * t if kind == "rel" else t)), 3)} for k, (kind, t) in TOL.items()}
    out["runtime_s"] = round(time.time() - t0, 1)
    if name == "mass_balance":
        s, b = ex["slr"], ex["base"]
        out = {"salt_mass_2025_kg_per_m": s["saltmass_2025"], "salt_mass_2100_slr_kg_per_m": s["saltmass_2100"],
               "increase_from_concentrations_kg": s["saltmass_2100"] - s["saltmass_2025"],
               "net_boundary_mass_inflow_2025_2100_from_gwt_budget_kg": s["boundary_mass_in_2025_2100"],
               "baseline_drift_2025_2100_kg": b["saltmass_2100"] - b["saltmass_2025"],
               "toe_2025_m": s["toe_2025"], "toe_2100_no_rise_m": b["toe_2100"],
               "fresh_discharge_to_sea_2025_m3d": s["sea_out_2025"] - s["sea_in_2025"], "recharge_m3d": s["rch_2025"], "canal_2025_m3d": s["drain_2025"],
               "max_head_m": max(s["hmax_2025"], s["hmax_2100"]), "flow_budget_discrepancy_pct": max(s["disc_flow"], b["disc_flow"]),
               "mass_budget_discrepancy_pct": max(s["disc_mass"], b["disc_mass"]), "runtime_reference_s": out["runtime_s"]}
    (HERE / f"verify_{name}.json").write_text(json.dumps(out, indent=1, default=float))
    print(name, json.dumps(out, default=float), flush=True)

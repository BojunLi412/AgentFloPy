"""HSC04 verification. Writes verify.json.
 1. alternative formulation: one model for both districts (no exchange at all) against the two coupled models
 2. time step: 2 and 4 steps per month
 3. grid: every 25 m cell split into 2 x 2 cells (same K blocks, boundary totals, well footprints)
 4. energy balance by hand: the heat stored above 11 C in both districts after 10 years must equal the heat injected
    by the plant above 11 C, rho_w c_w * sum(Q * (T_inj - 11) * dt), because the extraction well and the model edges
    are still at 11 C, minus the heat the Eastfield well takes out, rho_w c_w * sum(Q_BW * (T_cell - 11) * dt)
 5. choices the text leaves open: advection scheme of the exchange (TVD or the default upstream)
"""
import csv, json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model

TOL = {"temp_bw_present_C": ("abs", 0.3), "temp_rise_bw_C": ("rel", 0.08), "heat_stored_east_change_MWh": ("rel", 0.05)}


def shifts(a, ref):
    return {k: {"value": round(float(a[k]), 4),
                "change_in_tol": round(float((a[k] - ref[k]) / (abs(ref[k]) * t if kind == "rel" else t)), 3)}
            for k, (kind, t) in TOL.items()}


t0 = time.time()
ref, ex = model.run()
out = {"reference": {k: float(v) for k, v in ref.items()}, "runtime_reference_s": round(time.time() - t0, 1), "variants": {}}
only = sys.argv[1:]
for name, kw in {"single_model_for_both_districts": dict(coupled="single"), "two_steps_per_month": dict(steps_per_month=2),
                 "four_steps_per_month": dict(steps_per_month=4), "exchange_advection_upstream": dict(exg_adv=None),
                 "grid_12.5m": dict(refine=2), "grid_12.5m_two_steps_per_month": dict(refine=2, steps_per_month=2)}.items():
    if only and name not in only:
        continue
    a, _ = model.run(**kw)
    out["variants"][name] = shifts(a, ref)
    print(name, {k: v["change_in_tol"] for k, v in out["variants"][name].items()}, flush=True)
op = list(csv.DictReader(open(model.INP / "plant_operation.csv")))
month = 365.0 / 12.0
hand = {}
for col, key in (("present", "present"), ("planned", "planned")):
    e = sum(float(r[f"{col}_flow_m3_per_h"]) * 24.0 * month * (float(r[f"{col}_injection_temp_C"]) - 11.0) for r in op) * 10 * 4.184e6 / 3.6e9
    hand[key] = {"injected_above_11C_by_hand_MWh": e, "stored_in_both_districts_model_MWh": ex[key]["stored_all_MWh"],
                 "removed_by_the_eastfield_well_MWh": ex[key]["bw_removed_MWh"],
                 "ratio_(stored+removed)/injected": (ex[key]["stored_all_MWh"] + ex[key]["bw_removed_MWh"]) / e,
                 "max_temperature_on_east_edge_C": ex[key]["t_east_edge_max"]}
out["energy_balance"] = hand
out["states"] = {k: {"tmin_C": ex[k]["tmin"], "tmax_C": ex[k]["tmax"], "max_budget_discrepancy_pct": ex[k]["disc"]} for k in ex}
(HERE / "verify.json").write_text(json.dumps(out, indent=1, default=float))
print(json.dumps({k: out[k] for k in ("energy_balance", "states")}, indent=1, default=float))

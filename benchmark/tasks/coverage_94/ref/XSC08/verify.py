"""XSC08 verification. Writes verify.json.
 1. time step: 24 and 48 steps per year; alternative formulation of the change of 1 January 2028: no later PERIOD
    block, two time series (northern and southern cells) that switch on that date
 2. by hand: infiltrated volume and delivered heat from the table, the area in use and the infiltration capacity
 3. stored heat: the hand formula, evaluated from 0 C, against the storage terms of the MF6 energy budget of the site model
 4. energy balance of both models over the five years
"""
import csv, json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model

TOL = {"temp_mw1_permit_C": ("abs", 0.2), "temp_change_mw1_C": ("abs", 0.1), "infiltrated_winter_1000m3": ("rel", 0.03),
       "heat_delivered_change_MWh": ("rel", 0.03), "head_change_basin_march_m": ("abs", 0.06), "river_volume_change_1000m3": ("rel", 0.06),
       "heat_stored_site_change_MWh": ("rel", 0.05)}
t0 = time.time()
ref, ex = model.run()
out = {"reference": ref, "runtime_reference_s": round(time.time() - t0, 1), "variants": {}}
for name, kw in {"24_steps_per_year": dict(steps=24), "48_steps_per_year": dict(steps=48),
                 "two_time_series_instead_of_a_period_3_block": dict(retire="two_series")}.items():
    a, _ = model.run(**kw)
    out["variants"][name] = {k: {"value": round(float(a[k]), 4), "change_in_tol": round(float((a[k] - ref[k]) / (abs(ref[k]) * t if kind == "rel" else t)), 3)}
                             for k, (kind, t) in TOL.items()}
    print(name, {k: v["change_in_tol"] for k, v in out["variants"][name].items()}, flush=True)
tab = list(csv.DictReader(open(model.INP / "basin_operation.csv")))
month, vks, area = 365.0 / 12.0, 1.00, 3000.0          # 2030: northern half only
hand = {}
for col, key in (("permitted_flow_L_per_s", "permit"), ("winter_only_flow_L_per_s", "winter")):
    rate = np.minimum(np.array([float(r[col]) for r in tab]) * 86.4 / area, vks)        # m/d that the floor accepts
    dT = np.array([float(r["water_temperature_C"]) for r in tab]) - 11.0
    hand[key] = {"infiltrated_m3": float((rate * area * month).sum()), "model_m3": ex[key]["vol_in"],
                 "heat_MWh": float((rate * area * month * dT).sum() * 1000.0 * 4184.0 / 3.6e9), "model_MWh": ex[key]["heat_in"]}
out["infiltration_by_hand_2030"] = hand
out["stored_heat_check_MWh"] = {k: {"hand_above_11C_end_2030": ex[k]["stored_site_MWh"],
                                    "budget_storage_gain_cells_from_0C": ex[k]["budget_storage_gain_cells_MWh"],
                                    "budget_storage_gain_unsaturated_water_from_0C": ex[k]["budget_storage_gain_uze_MWh"],
                                    "hand_from_0C_end_minus_start": ex[k]["stored_site_from0_gain_MWh"]} for k in ex}
out["states"] = {k: {"site_T_min_C": ex[k]["t_site_min"], "site_T_max_C": ex[k]["t_site_max"], "regional_T_max_C": ex[k]["t_reg_max"],
                     "highest_head_at_basin_centre_m": ex[k]["h_centre_max"], "basin_floor_m": 30.0,
                     "max_energy_budget_discrepancy_of_a_time_step_pct": max(ex[k]["disc_gwe_reg"], ex[k]["disc_gwe_site"]),
                     "cumulative_energy_budget_discrepancy_site_pct": ex[k]["cum_disc_gwe_site"],
                     "flow_budget_discrepancy_pct": max(ex[k]["disc_gwf_reg"], ex[k]["disc_gwf_site"])} for k in ex}
(HERE / "verify.json").write_text(json.dumps(out, indent=1, default=float))
print(json.dumps({k: out[k] for k in ("infiltration_by_hand_2030", "stored_heat_check_MWh", "states")}, indent=1, default=float))

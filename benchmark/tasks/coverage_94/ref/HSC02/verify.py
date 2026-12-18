"""HSC02 verification. Writes verify.json.
 1. time-step refinement (12 and 24 steps per half-year instead of 6)
 2. grid refinement: every 50 m cell split into 2 x 2 cells (same K blocks, boundary totals, pit cells, well footprint)
 3. alternative formulation of the pit filling: no storage-change integration, the water that fills the new storage
    ((1.0 - 0.2) x saturated thickness before the opening x area) is pumped out of the new lake cells during the first
    time step after each opening
 4. water balance by hand of the difference pit - reference over the whole run
 5. choices the text leaves open (SY also given to the confined silt cells, SS of water)
"""
import json, shutil, sys, tempfile, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model, make_inputs

TOL = {"head_p12_ref_m": ("abs", 0.03), "river_volume_change_1000m3": ("rel", 0.05),
       "drawdown_p7_end_m": ("rel", 0.07), "river_gain_change_Ls": ("rel", 0.05)}


def shifts(a, ref):
    return {k: {"value": round(float(a[k]), 4),
                "change_in_tol": round(float((a[k] - ref[k]) / (abs(ref[k]) * t if kind == "rel" else t)), 3)}
            for k, (kind, t) in TOL.items()}


t0 = time.time()
ref, ex = model.run()
out = {"reference": {k: float(v) for k, v in ref.items()}, "runtime_reference_s": round(time.time() - t0, 1), "variants": {}}
for name, kw in {"nstp_12": dict(nstp_mult=2), "nstp_24": dict(nstp_mult=4), "sy_also_in_silt_cells": dict(sy_layer2=True),
                 "ss_of_water_4.6e-6": dict(ss_water=4.6e-6)}.items():
    a, _ = model.run(**kw)
    out["variants"][name] = shifts(a, ref)
# grid refinement
tmp = Path(tempfile.mkdtemp(prefix="fine_", dir=str(HERE)))
make_inputs.write_model(tmp / "model", refine=2)
a, _ = model.run(model_dir=tmp / "model", refine=2)
out["variants"]["grid_25m"] = shifts(a, ref)
a, _ = model.run(model_dir=tmp / "model", refine=2, nstp_mult=2)
out["variants"]["grid_25m_nstp_12"] = shifts(a, ref)
shutil.rmtree(tmp, ignore_errors=True)
# alternative formulation
p = ex["pit"]
c1, c2 = p["pit_cells"]
sat = {"s1": {c: float(p["h_before"]["s1"][c] - 418.0) for c in c1}, "s2": {c: float(p["h_before"]["s2"][c] - 418.0) for c in c2}}
a, _ = model.run(alt_wel=sat)
out["variants"]["alternative_fill_by_wells"] = shifts(a, ref)
out["fill_volume_m3"] = {"stage1": 0.8 * 2500.0 * sum(sat["s1"].values()), "stage2": 0.8 * 2500.0 * sum(sat["s2"].values())}
# water balance by hand of the difference (pit - reference), 1 Nov 2024 (after the steady period) to 31 Oct 2030
r = ex["ref"]
sy = np.full((40, 50), 0.20)
for c in c1 + c2:
    sy[c] = 1.0
stor_pit = float((sy * (p["h_end"][0] - 418.0)).sum() * 2500.0)
stor_ref = float((0.20 * (r["h_end"][0] - 418.0)).sum() * 2500.0)
ss_term = float(1.0e-5 * 2500.0 * ((p["h_end"] - r["h_end"]) * np.array([12.0, 3.0, 15.0])[:, None, None]).sum())
d_in = (p["chd_vol"] - r["chd_vol"]) + (p["rch_vol"] - r["rch_vol"]) - (p["river_vol"] - r["river_vol"])
out["water_balance_difference_m3"] = {
    "d_chd_inflow": p["chd_vol"] - r["chd_vol"], "d_recharge": p["rch_vol"] - r["rch_vol"],
    "d_river_outflow": p["river_vol"] - r["river_vol"], "net_inflow_difference": d_in,
    "storage_difference_at_end_by_hand_from_heads": stor_pit - stor_ref + ss_term,
    "closure_error_m3": d_in - (stor_pit - stor_ref + ss_term)}
out["states"] = {k: {"hmin_layer1": ex[k]["hmin_l1"], "hmax": ex[k]["hmax"], "max_budget_discrepancy_pct": ex[k]["maxdisc"]} for k in ex}
out["states"]["lake_level_end_m"] = p["lake_end"]
(HERE / "verify.json").write_text(json.dumps(out, indent=1, default=float))
for k, v in out["variants"].items():
    print(k, {a: b["change_in_tol"] for a, b in v.items()})
print(json.dumps({k: out[k] for k in ("fill_volume_m3", "water_balance_difference_m3", "states")}, indent=1, default=float))

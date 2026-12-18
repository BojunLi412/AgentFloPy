"""MSC01 verification: time-step and grid refinement, mass balance of the graded flows, Newton formulation,
default solver settings. Writes verify.json."""
import json, time
from pathlib import Path
import model
HERE = Path(__file__).resolve().parent
TOL = {"outflow_base_Ls": 0.01, "gain_change_drought_Ls": 0.05, "depletion_emergency_Ls": 0.06, "drawdown_obs_m": 0.05}
t0 = time.time()
ref, ex = model.run()
t_ref = time.time() - t0
out = {"reference": ref, "runtime_reference_s": round(t_ref, 1), "variants": {}}
for name, kw in {"nstp_12": dict(nstp=12), "nstp_48": dict(nstp=48), "nstp_96": dict(nstp=96), "grid_100m": dict(refine=2), "grid_50m": dict(refine=4),
                 "grid_50m_nstp_96": dict(refine=4, nstp=96), "newton": dict(newton=True), "flopy_default_ims": dict(tight=False),
                 "isotropic_k33": dict(k33_default=True)}.items():
    a, _ = model.run(**kw)
    out["variants"][name] = {k: {"value": round(float(a[k]), 4), "change_in_tol": round(float((a[k] - ref[k]) / (abs(ref[k]) * TOL[k])), 3)} for k in ref}
# mass balance of the graded flows (situation A, steady): recharge - wells - underflow = stream gain; outflow = inflow + gain
b = ex["base"]
rch = 180.0 / 1000 / 365 * 4000 * 6000 / 86.4
out["mass_balance_A_Ls"] = {"recharge_by_hand": rch, "recharge_model": b["budget_Ls"]["RCHA"], "wells": b["budget_Ls"]["WEL"],
                            "ghb": b["budget_Ls"]["GHB"], "gain_from_budget": rch - 36.0 + b["budget_Ls"]["GHB"],
                            "gain_from_sfr": b["gain"], "outflow_from_balance": 250.0 + rch - 36.0 + b["budget_Ls"]["GHB"],
                            "outflow_from_sfr": b["outflow"]}
# end of B: storage release + recharge - wells - ghb = gain
d = ex["drought"]["budget_Ls"]
out["mass_balance_B_end_Ls"] = {"sum_gw_terms_without_sfr": d["RCHA"] + d["WEL"] + d["GHB"] + d["STO-SS"] + d["STO-SY"],
                                "gain_from_sfr": ex["drought"]["gain"]}
out["states"] = {s: {"hmax": ex[s]["hmax"], "hmin_layer1": ex[s]["hmin_l1"], "max_budget_discrepancy_pct": ex[s]["maxdisc"]} for s in ex}
(HERE / "verify.json").write_text(json.dumps(out, indent=1, default=float))
print(json.dumps(out, indent=1, default=float))

"""MFW04 verification: 4x finer time steps, water balance of the basin (infiltration = recharge + vadose
storage).  The 20 m grid is prescribed in the task text."""
import json
import model
out = {"reference": model.run("reference", 1), "steps_x4": model.run("reference", 4)}
r = out["reference"]
out["water_balance"] = {"applied_m3": 6000.0 * 40, "uzf_infiltration_m3": r["cum_infiltration_m3"],
                        "recharge_to_gw_m3": r["cum_recharge_m3"], "rejected_m3": r["cum_rejected_m3"]}
print(json.dumps(out, indent=1))
(model.HERE / "verify.json").write_text(json.dumps(out, indent=1))

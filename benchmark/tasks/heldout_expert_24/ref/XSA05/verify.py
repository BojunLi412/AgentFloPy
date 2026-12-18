"""XSA05 verification: unit-system independence (ft-s with CDB width compensation), time-step and grid refinement,
water balance (rain = runoff + infiltration + end storage) and GWF storage gain = infiltration."""
import json, os, sys
import numpy as np
import flopy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import model as M
HERE = os.path.dirname(os.path.abspath(__file__))
root = os.path.join(HERE, "verify_runs")
out = {}
r = M.compute_answer(os.path.join(root, "ref"))
ref = r["ans"]; out["reference_SI"] = ref
# water balance
ws = os.path.join(root, "ref")
lb = flopy.utils.Mf6ListBudget(os.path.join(ws, "gwf.lst")).get_cumulative()
gwf_sto_in = float(lb["STO-SY_OUT"][-1] + lb["STO-SS_OUT"][-1] - lb["STO-SY_IN"][-1] - lb["STO-SS_IN"][-1]) / M.FT ** 3
area = r["area"]
out["water_balance_in"] = dict(rain=r["rain_depth_in"], runoff=ref["runoff_depth_in"], infiltration=ref["infiltration_depth_in"],
                               olf_storage_end=r["rain_depth_in"] - ref["runoff_depth_in"] - ref["infiltration_depth_in"],
                               gwf_storage_gain=gwf_sto_in / area * 12.0)
out["ft_seconds_cdb_width_compensated"] = M.compute_answer(os.path.join(root, "fts"), units=("ft", "seconds"))["ans"]
out["dt_15s"] = M.compute_answer(os.path.join(root, "dt15"), dt_s=15.0)["ans"]
out["dt_60s"] = M.compute_answer(os.path.join(root, "dt60"), dt_s=60.0)["ans"]
out["grid_10ft"] = M.compute_answer(os.path.join(root, "g2"), refine=2)["ans"]
rel = {}
for c in ["ft_seconds_cdb_width_compensated", "dt_15s", "dt_60s", "grid_10ft"]:
    rel[c] = {k: (out[c][k] - ref[k]) / abs(ref[k]) for k in ref}
out["relative_change_vs_reference"] = rel
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)

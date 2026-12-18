"""XSA03 verification: (1) half-day MF6 steps (daily rates, weekly decisions), (2) 3x grid refinement,
(3) replay of the logged daily well rates as a WEL time series in a plain mf6 run (no API), (4) budget closure."""
import json, os, sys, subprocess
import numpy as np
import flopy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import model as M
HERE = os.path.dirname(os.path.abspath(__file__))
root = os.path.join(HERE, "verify_runs")
out = {}
ref, log = M.compute_answer(os.path.join(root, "ref"))
out["reference"] = ref
lb = flopy.utils.Mf6ListBudget(os.path.join(root, "ref", "springs.lst") if os.path.exists(os.path.join(root, "ref", "springs.lst")) else os.path.join(root, "ref", "aq.lst"))
out["max_percent_discrepancy"] = float(np.abs(lb.get_incremental()["PERCENT_DISCREPANCY"]).max())
out["dt_half_day"] = M.compute_answer(os.path.join(root, "dt2"), build_kw=dict(nstp_scale=2))[0]
out["grid_refine3"] = M.compute_answer(os.path.join(root, "g3"), build_kw=dict(refine=3))[0]
M.GRID["refine"] = 1
# replay: daily applied rates (planned x factor) as STEPWISE WEL time series, no API
rates, _ = M.planned()
fac = np.array([e["factor"] for e in log])
applied = {w: rates[w] * fac for w in M.P["wells"]}
ws = os.path.join(root, "replay")
M.build(ws, wel_mode="ts", rates=applied)
r = subprocess.run([M.LIB.replace("libmf6.so", "mf6")], cwd=ws, capture_output=True, text=True)
assert "Normal termination" in r.stdout
cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "aq.cbc"))
sp = np.array([-float(x["q"].sum()) for x in cbc.get_data(text="DRN")]) / 86400.0
times = np.array(cbc.get_times()); dtv = np.diff(np.concatenate([[0.0], times]))
wel = np.array([-float(x["q"].sum()) for x in cbc.get_data(text="WEL")])
tr = times > 1.0 + 1e-9
out["replay_without_api"] = dict(total_pumped_acft=float(np.sum(wel[tr] * dtv[tr]) / M.ACFT), min_spring_cfs=float(sp[1:].min()),
                                 spring_jul31_cfs=float(sp[1:][211]), factor_week_aug04=ref["factor_week_aug04"],
                                 spring_dec31_cfs=float(sp[-1]))
rel = {c: {k: out[c][k] - ref[k] for k in ref} for c in ["dt_half_day", "grid_refine3", "replay_without_api"]}
out["absolute_change_vs_reference"] = rel
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)

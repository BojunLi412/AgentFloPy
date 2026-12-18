"""XSA01 verification: (1) half-day MF6 steps with daily decisions, (2) 3x grid refinement, (3) replay of the logged
daily rates as a WEL time series in a plain mf6 run (no API) -> identical heads/seepage, (4) the same controller
implemented with modflowapi callbacks (timestep_start + stress_period_data), (5) volumetric budget closure."""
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
lb = flopy.utils.Mf6ListBudget(os.path.join(root, "ref", "gwf.lst"))
out["max_percent_discrepancy"] = float(np.abs(lb.get_incremental()["PERCENT_DISCREPANCY"]).max())
out["dt_half_day"] = M.compute_answer(os.path.join(root, "dt2"), build_kw=dict(nstp_scale=2))[0]
out["grid_refine3"] = M.compute_answer(os.path.join(root, "g3"), build_kw=dict(refine=3))[0]
M.REF["refine"] = 1
# (3) replay without the API
ts = [(0.0, 0.0)] + [(float(d), -q / 4.0 * M.GPM) for d, q, _ in log] + [(float(len(log) + 1), -log[-1][1] / 4.0 * M.GPM)]
ws = os.path.join(root, "replay")
M.build(ws, wel_ts=ts)
r = subprocess.run([M.LIB.replace("libmf6.so", "mf6")], cwd=ws, capture_output=True, text=True)
assert "Normal termination" in r.stdout
out["replay_without_api"] = M.results(ws, log)
# (4) modflowapi callbacks
import modflowapi
from modflowapi import Callbacks
ws = os.path.join(root, "mfapi"); M.build(ws)
state = dict(q=M.P["q0"], h=None, day=0)
pz = M.cell_of(*M.P["pz1"])
def cb(sim, step):
    gwf = sim.get_model("gwf")
    if step == Callbacks.timestep_start:
        if state["day"] >= 1:
            target = M.P["target1"] if state["day"] < M.P["day_deep"] else M.P["target2"]
            state["q"] = float(np.clip(state["q"] + M.P["gain"] * (state["h"] - target), 0.0, M.P["qmax"]))
            spd = gwf.wel.stress_period_data.values
            spd["q"] = -state["q"] / 4.0 * M.GPM
            gwf.wel.stress_period_data.values = spd
    elif step == Callbacks.timestep_end:
        state["h"] = float(gwf.X[2, pz[0], pz[1]])
        state["day"] += 1
modflowapi.run_simulation(M.LIB, ws, cb, verbose=False)
out["modflowapi_callbacks"] = M.results(ws, log)
rel = {c: {k: (out[c][k] - ref[k]) / abs(ref[k]) for k in ref} for c in ["dt_half_day", "grid_refine3", "replay_without_api", "modflowapi_callbacks"]}
out["relative_change_vs_reference"] = rel
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)

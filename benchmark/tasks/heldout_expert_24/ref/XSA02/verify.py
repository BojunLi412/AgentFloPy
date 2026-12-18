"""XSA02 verification: (1) half-day and quarter-day MF6 steps with daily weir decisions, (2) the same rule written
after prepare_solve but also forcing X at the CHD cells (modflowapi-compatible fix) -> identical, (3) replay of the
logged weir levels as a CHD time series in a plain mf6 run (no API) -> identical, (4) budget closure."""
import json, os, sys, subprocess
import numpy as np
import flopy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import model as M
HERE = os.path.dirname(os.path.abspath(__file__))
root = os.path.join(HERE, "verify_runs")
out = {}
ref, (levels, hs) = M.compute_answer(os.path.join(root, "ref"))
out["reference"] = ref
lb = flopy.utils.Mf6ListBudget(os.path.join(root, "ref", "field.lst"))
out["max_percent_discrepancy"] = float(np.abs(lb.get_incremental()["PERCENT_DISCREPANCY"]).max())
out["dt_half_day"] = M.compute_answer(os.path.join(root, "dt2"), build_kw=dict(nsub=2))[0]
out["dt_quarter_day"] = M.compute_answer(os.path.join(root, "dt4"), build_kw=dict(nsub=4))[0]
out["grid_half_metre"] = M.compute_answer(os.path.join(root, "g2"), build_kw=dict(refine=2))[0]
out["post_prepare_solve_with_X"] = M.compute_answer(os.path.join(root, "postx"), run_kw=dict(when="post_prepare_solve", set_x=True))[0]
# replay: CHD heads from a STEPWISE time series of the logged levels, run with the mf6 executable
ws = os.path.join(root, "replay")
M.build(ws)
sim = flopy.mf6.MFSimulation.load(sim_ws=ws, verbosity_level=0)
gwf = sim.get_model("field")
gwf.remove_package("DITCH")
chd = flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [[(0, 0, 0), "lev"], [(0, 0, M.P["ncol"] - 1), "lev"]]}, pname="DITCH")
M.GRID["refine"] = 1
ts = [(0.0, M.P["L0"])] + [(float(d + 1), lv) for d, lv in enumerate(levels)] + [(float(len(levels) + 1), levels[-1])]
chd.ts.initialize(filename="ditch.ts", timeseries=ts, time_series_namerecord="lev", interpolation_methodrecord="stepwise")
sim.write_simulation(silent=True)
r = subprocess.run([M.LIB.replace("libmf6.so", "mf6")], cwd=ws, capture_output=True, text=True)
assert "Normal termination" in r.stdout
hds = flopy.utils.HeadFile(os.path.join(ws, "field.hds")).get_alldata()[:, 0, 0, M.P["mw_col"] - 1]
out["replay_without_api"] = M.results(ws, levels, list(hds))
keys = list(ref)
rel = {c: {k: (out[c][k] - ref[k]) for k in keys} for c in ["dt_half_day", "dt_quarter_day", "grid_half_metre", "post_prepare_solve_with_X", "replay_without_api"]}
out["absolute_change_vs_reference"] = rel
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)

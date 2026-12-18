"""XSA06 verification: (1) 15-min MF6 steps with hourly gate decisions, (2) 3x grid refinement (GWF cells and
reaches), (3) ft-s model with the CDB width scaled by sqrt(32.174/9.80665) (approximate for a trapezoid),
(4) replay of the logged gate flows as a STEPWISE FLW time series in a plain develop-build mf6 run (no API),
(5) seepage from the CHF water balance vs the CHF-GWF term of the GWF list budget."""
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
lb = flopy.utils.Mf6ListBudget(os.path.join(root, "ref", "gwf.lst")).get_cumulative()
seep_gwf = (lb["FLOW-JA-FACE_IN"][-1] - lb["FLOW-JA-FACE_OUT"][-1]) / M.FT ** 3 / 43560.0
out["seepage_from_gwf_list_budget_acft"] = float(seep_gwf)
out["dt_15min"] = M.compute_answer(os.path.join(root, "dt4"), build_kw=dict(steps_per_hour=4))[0]
out["grid_refine3"] = M.compute_answer(os.path.join(root, "g3"), build_kw=dict(refine=3))[0]
out["ft_seconds_cdb_width_scaled"] = M.compute_answer(os.path.join(root, "fts"), build_kw=dict(units=("ft", "seconds")))[0]
# replay without the API
ws = os.path.join(root, "replay")
meta = M.build(ws)
q3 = M.FT ** 3
ts = [(0.0, M.P["q0"] * q3)] + [((e["hour"] - 1) * 3600.0, e["qin"] * q3) for e in log] + [(M.P["hours"] * 3600.0 + 1.0, log[-1]["qin"] * q3)]
ts = sorted(dict(ts).items())
open(os.path.join(ws, "chf.flw.ts"), "w").write("BEGIN attributes\n  NAME gate\n  METHOD STEPWISE\nEND attributes\nBEGIN timeseries\n" + "".join(f"  {t:.3f} {v:.12g}\n" for t, v in ts) + "END timeseries\n")
open(os.path.join(ws, "chf.flw"), "w").write("BEGIN options\n  TS6 FILEIN chf.flw.ts\nEND options\nBEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  1 gate\nEND period 1\n")
r = subprocess.run([M.NIGHTLY_DIR + "/mf6"], cwd=ws, capture_output=True, text=True)
assert "Normal termination" in r.stdout
out["replay_without_api"] = M.results(ws, meta, log)
rel = {c: {k: (out[c][k] - ref[k]) / abs(ref[k]) for k in ref} for c in ["dt_15min", "grid_refine3", "ft_seconds_cdb_width_scaled", "replay_without_api"]}
out["relative_change_vs_reference"] = rel
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)

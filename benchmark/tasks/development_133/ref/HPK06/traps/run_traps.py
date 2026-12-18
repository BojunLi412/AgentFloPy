"""Run each HPK06 trap variant in its own folder and compare against the reference answer."""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(here))
import model
TOL = {"pond_stage_3yr_m": ("abs", 0.15), "pond_sulfate_3yr_mg_per_L": ("rel", 0.04)}
TRAPS = {"bedleak_k": "lakebed leakance = liner K (5e-9 m/s = 4.32e-4 m/d) instead of K / 0.5 m thickness",
         "vertical_walls": "pond simulated with vertical walls (no stage-volume-area table for the 3H:1V side slopes)",
         "mvr_upto": "MVR UPTO 750 m3/d (pond gets the mill's 750 m3/d) instead of EXCESS 750 (pond gets the surplus)",
         "runoff_conc0": "LKT RUNOFF concentration (1,800 mg/L) not set, dump runoff enters at 0 mg/L"}
def f(t):
    return t, model.run(os.path.join(here, t), trap=t)
if __name__ == "__main__":
    ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
    with ProcessPoolExecutor(4) as ex:
        out = dict(ex.map(f, TRAPS))
    res = {}
    for t, a in out.items():
        row = {"description": TRAPS[t], "normal_termination": "Normal termination" in open(os.path.join(here, t, "mfsim.lst")).read()}
        for k, (kind, tol) in TOL.items():
            sh = (a[k] - ref[k]) / ref[k] if kind == "rel" else a[k] - ref[k]
            row[k] = {"answer": a[k], "shift": sh, "shift_over_tol": abs(sh) / tol}
        res[t] = row
    print(json.dumps(res, indent=1))
    json.dump(res, open(os.path.join(here, "trap_results.json"), "w"), indent=1)

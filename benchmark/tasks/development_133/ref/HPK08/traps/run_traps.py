"""Run each HPK08 trap variant in its own folder and compare against the reference answer."""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(here))
import model
TOL = {"pumped_no3n_20yr_mg_per_L": ("rel", 0.06), "time_exceed_3mgL_yr": ("abs", 0.75)}
TRAPS = {"uzf_ssm": "no UZT: nitrate attached to UZF infiltration (auxiliary + SSM), so it reaches the water table with the kinematic-wave water front instead of travelling with the vadose-zone pore water",
         "no3_not_n": "leachate entered as 155 mg/L (as NO3) instead of 35.0 mg/L NO3-N",
         "steady_flow": "flow run as steady state during the 40-yr irrigation/pumping period (stresses are constant), which disables UZF vadose routing and storage",
         "cell_conc": "concentration of the layer-3 well cell reported instead of the flow-weighted pumped (MWT) concentration"}
def f(t):
    try:
        return t, model.run(os.path.join(here, t), trap=t)
    except Exception as e:
        return t, {"error": str(e)}
if __name__ == "__main__":
    ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
    with ProcessPoolExecutor(4) as ex:
        out = dict(ex.map(f, TRAPS))
    res = {}
    for t, a in out.items():
        row = {"description": TRAPS[t], "normal_termination": "Normal termination" in open(os.path.join(here, t, "mfsim.lst")).read()}
        if "error" in a:
            row["error"] = a["error"]
        else:
            for k, (kind, tol) in TOL.items():
                sh = (a[k] - ref[k]) / ref[k] if kind == "rel" else a[k] - ref[k]
                row[k] = {"answer": a[k], "shift": sh, "shift_over_tol": abs(sh) / tol}
        res[t] = row
    print(json.dumps(res, indent=1))
    json.dump(res, open(os.path.join(here, "trap_results.json"), "w"), indent=1)

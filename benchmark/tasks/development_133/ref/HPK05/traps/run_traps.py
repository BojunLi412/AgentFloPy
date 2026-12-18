"""Run each HPK05 trap variant in its own folder and compare against the reference answer."""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(here))
import model
TOL = {"bore_downflow_m3_per_d": ("rel", 0.05), "wellbore_head_m": ("abs", 0.03), "conc_mw_10yr_ug_per_L": ("rel", 0.08)}
TRAPS = {"diameter_as_radius": "8-inch casing diameter used as the MAW radius (pack outer radius 11 in instead of 7 in)",
         "thiem_no_pack": "THIEM conductance (filter-pack / encrustation loss ignored) instead of Thiem + skin (CUMULATIVE)",
         "no_mwt": "no MWT package: water leaving the bore into the gravel carries no perchlorate",
         "cell_head": "head of the upper-sand cell reported instead of the well-bore head"}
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

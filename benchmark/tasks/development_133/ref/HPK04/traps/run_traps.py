"""Run each HPK04 trap variant in its own folder and compare against the reference answer."""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(here))
import model
TOL = {"cum_mass_to_creek_1975_2030_kg": ("rel", 0.06), "peak_conc_gauge_ug_per_L": ("rel", 0.06)}
TRAPS = {"grain_density": "bulk density taken as the 2.65 g/cm3 grain density instead of (1-n)*2.65 = 1.80 g/cm3",
         "decay_sorbed": "decay applied to the sorbed phase too (decay_sorbed = decay)",
         "lagoon_no_ssm": "lagoon leachate recharge concentration not listed in SSM",
         "no_time_conv": "SFR TIME_CONVERSION not set (Manning n in SI seconds, model in days)"}
def f(t):
    return t, model.run(os.path.join(here, t), trap=t)
if __name__ == "__main__":
    ref = json.load(open(os.path.join(os.path.dirname(here), "answer.json")))
    res = {}
    with ProcessPoolExecutor(4) as ex:
        out = dict(ex.map(f, TRAPS))
    for t, a in out.items():
        row = {"description": TRAPS[t], "normal_termination": "Normal termination" in open(os.path.join(here, t, "mfsim.lst")).read()}
        for k, (kind, tol) in TOL.items():
            sh = (a[k] - ref[k]) / ref[k] if kind == "rel" else a[k] - ref[k]
            row[k] = {"answer": a[k], "shift": sh, "shift_over_tol": abs(sh) / tol}
        res[t] = row
    print(json.dumps(res, indent=1))
    json.dump(res, open(os.path.join(here, "trap_results.json"), "w"), indent=1)

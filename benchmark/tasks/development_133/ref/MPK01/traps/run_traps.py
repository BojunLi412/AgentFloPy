"""MPK01 trap runs: each wrong setup still terminates normally; record shift vs tol."""
import json, os, sys
d = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(d))
from model import run
TOL = {"well_water_level_m": ("abs", 0.25), "lower_sand_fraction": ("abs", 0.03)}
ref = json.load(open(os.path.join(os.path.dirname(d), "answer.json")))
traps = {"condeqn_thiem": "thiem", "condeqn_skin_only": "skin_only",
         "diameter_as_radius": "diameter_as_radius", "partial_screen_one_layer": "one_layer_C"}
res = {}
for name, t in traps.items():
    a = run(os.path.join(d, name), trap=t)
    res[name] = {"answer": a, "shift": {k: a[k] - ref[k] for k in a},
                 "shift_over_tol": {k: abs(a[k] - ref[k]) / TOL[k][1] for k in a}}
json.dump(res, open(os.path.join(d, "trap_results.json"), "w"), indent=1)
print(json.dumps(res, indent=1))

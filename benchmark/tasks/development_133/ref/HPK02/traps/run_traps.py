"""HPK02 trap runs (each re-optimised with the wrong setup)."""
import json, os, sys
from multiprocessing import Pool
d = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(d))
from model import optimise
TOL = {"max_rate_L_per_s": ("rel", 0.03), "depletion_at_max_rate_L_per_s": ("rel", 0.05)}
TRAPS = ["thiem", "skin_only", "cell_head", "iconvert0", "one_layer"]
def f(t):
    return t, optimise(os.path.join(d, t), trap=t)
if __name__ == "__main__":
    ref = json.load(open(os.path.join(os.path.dirname(d), "answer.json")))
    with Pool(5) as p:
        out = dict(p.map(f, TRAPS))
    res = {}
    for t, a in out.items():
        a = {k: v for k, v in a.items() if not k.startswith("_")} | {"_well_level": a["_well_level"]}
        sh = {k: a[k] - ref[k] for k in ref}
        res[t] = {"answer": a, "shift": sh, "shift_over_tol": {k: abs(sh[k]) / (TOL[k][1] * abs(ref[k])) for k in ref}}
    json.dump(res, open(os.path.join(d, "trap_results.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))

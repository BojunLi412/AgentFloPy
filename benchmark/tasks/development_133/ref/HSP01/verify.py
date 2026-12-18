"""Verification for HSP01: grid/time refinement and advection scheme."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import model

CASES = {"dx2.5_dz0.5_dt7.5": dict(dx=2.5, dz=0.5, dt=7.5), "dt7.5": dict(dt=7.5),
         "dx2.5_dz0.5": dict(dx=2.5, dz=0.5), "upstream": dict(scheme="upstream")}


def one(name):
    r = model.run(os.path.join(here, "verify_runs", name), **CASES[name])
    return name, {k: v for k, v in r.items() if not k.startswith("_")}


if __name__ == "__main__":
    with Pool(len(CASES)) as p:
        res = dict(p.map(one, CASES))
    res["reference"] = json.load(open(os.path.join(here, "answer.json")))
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))

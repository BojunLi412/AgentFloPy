"""Verification for MSP04: grid and time-step refinement."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import model

CASES = {"dx1": dict(dx0=1.0), "dt0.25": dict(dt=0.25), "dx1_dt0.25": dict(dx0=1.0, dt=0.25),
         "dx4": dict(dx0=4.0)}


def one(name):
    r = model.run(os.path.join(here, "verify_runs", name), **CASES[name])
    return name, {k: v for k, v in r.items() if not k.startswith("_")}


if __name__ == "__main__":
    with Pool(len(CASES)) as p:
        res = dict(p.map(one, CASES))
    res["reference"] = json.load(open(os.path.join(here, "answer.json")))
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))

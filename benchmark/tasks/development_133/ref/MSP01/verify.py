"""Verification for MSP01: grid/time refinement and advection-scheme sensitivity."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import model

CASES = {
    "refined_dx1.25_dz0.5_dt10": dict(dx=1.25, dz=0.5, dt=10.0),
    "dt10": dict(dt=10.0),
    "upstream_scheme": dict(scheme="upstream"),
    "coarse_dx5_dz2": dict(dx=5.0, dz=2.0),
}


def one(name):
    r = model.run(os.path.join(here, "verify_runs", name), **CASES[name])
    r.pop("_toe_history", None)
    return name, r


if __name__ == "__main__":
    with Pool(len(CASES)) as p:
        res = dict(p.map(one, CASES))
    res["reference"] = json.load(open(os.path.join(here, "answer.json")))
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))

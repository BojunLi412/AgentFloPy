"""Verification for HSP06: grid (1 m instead of 2 m near the excavation), time-step refinement, and well placement
(wells snapped to the other neighbouring cell centres around (+-10, +-7))."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import model as m

CASES = {"dx1": dict(dx=1.0), "dt0.25": dict(dt_max=0.25), "dx1_dt0.25": dict(dx=1.0, dt_max=0.25), "dt1": dict(dt_max=1.0),
         "wells_in_outer_neighbour_cells": dict(wells_xy=[(-11.0, -8.4), (11.0, -8.4), (-11.0, 8.4), (11.0, 8.4)])}


def one(name):
    r = m.run(os.path.join(here, "verify_runs", name), **CASES[name])
    return name, {k: v for k, v in r.items() if not k.startswith("_")}


if __name__ == "__main__":
    with Pool(len(CASES)) as p:
        res = dict(p.map(one, CASES))
    res["reference"] = json.load(open(os.path.join(here, "answer.json")))
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))

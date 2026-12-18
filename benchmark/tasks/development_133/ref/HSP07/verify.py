"""Verification for HSP07: grid/time refinement, run length and advection scheme."""
import json, os, sys
from multiprocessing import Pool
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import model as m

CASES = {"dx2.5_dz1": dict(dx=2.5, dz=1.0), "dt7.5": dict(dt=7.5), "dt30": dict(dt=30.0), "years300": dict(years=300.0),
         "dx10_dz4": dict(dx=10.0, dz=4.0), "upstream": dict(scheme="upstream"), "dt180_oscillating": dict(dt=180.0)}


def one(name):
    r = m.run(os.path.join(here, "verify_runs", name), **CASES[name])
    h = r.pop("_hist")
    r["_last_10pct_depth_range"] = [min(d for t, d in h[-3:]), max(d for t, d in h[-3:])]
    return name, r


if __name__ == "__main__":
    with Pool(len(CASES)) as p:
        res = dict(p.map(one, CASES))
    res["reference"] = json.load(open(os.path.join(here, "answer.json")))
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))

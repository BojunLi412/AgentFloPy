"""HPK02 verification: re-optimise on refined grids / layers / time steps (parallel)."""
import json, os, sys
from multiprocessing import Pool
from model import optimise
d = os.path.dirname(os.path.abspath(__file__))
cases = {"ref": {}, "dmin2.5": dict(dmin=2.5), "dmin10": dict(dmin=10.0), "growth1.1_dmax25": dict(growth=1.1, dmax=25.0),
         "lower_unit_3_sublayers": dict(nsub=3), "nstp80": dict(nstp=80, tsmult=1.04)}
def f(item):
    k, kw = item
    return k, optimise(os.path.join(d, "verify", k), **kw)
if __name__ == "__main__":
    with Pool(6) as p:
        out = dict(p.map(f, list(cases.items())))
    json.dump(out, open(os.path.join(d, "verify.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))

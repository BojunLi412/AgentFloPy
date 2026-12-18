"""HPK04 verification: grid refinement, time-step refinement, advection scheme; source mass balance."""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import model
CASES = {"base": {}, "grid_12.5m": {"refine": 2}, "dt_0.125yr": {"dt_yr": 0.125},
         "grid_12.5m_dt_0.125yr": {"refine": 2, "dt_yr": 0.125}, "upstream_adv": {"scheme": "UPSTREAM"},
         "grid_12.5m_upstream": {"refine": 2, "scheme": "UPSTREAM"}}
def f(item):
    name, kw = item
    return name, model.run(os.path.join(here, "verify", name), **kw)
if __name__ == "__main__":
    with ProcessPoolExecutor(6) as ex:
        out = dict(ex.map(f, CASES.items()))
    b = out["base"]
    rel = {n: {k: (r[k] - b[k]) / b[k] for k in b if k != "_peak_year"} for n, r in out.items()}
    res = {"results": out, "rel_change_vs_base": rel}
    print(json.dumps(rel, indent=1))
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)

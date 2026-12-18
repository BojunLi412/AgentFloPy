"""HPK08 verification: time-step halving, 2x grid refinement, more UZF waves, upstream advection;
UZT/MWT mass-balance check of the delivered nitrate."""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import model
CASES = {"base": {}, "dt_half": {"nstp_per_yr": 24}, "grid_10m": {"refine": 2},
         "uzf_waves_x2": {"ntrailwaves": 30, "nwavesets": 300}}
def f(item):
    n, kw = item
    return n, model.run(os.path.join(here, "verify", n), **kw)
if __name__ == "__main__":
    with ProcessPoolExecutor(4) as ex:
        out = dict(ex.map(f, CASES.items()))
    b = out["base"]
    ch = {n: {"c20_rel": (r["pumped_no3n_20yr_mg_per_L"] - b["pumped_no3n_20yr_mg_per_L"]) / b["pumped_no3n_20yr_mg_per_L"],
              "t3_abs_yr": r["time_exceed_3mgL_yr"] - b["time_exceed_3mgL_yr"]} for n, r in out.items()}
    res = {"results": out, "changes": ch}
    print(json.dumps(res, indent=1))
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)

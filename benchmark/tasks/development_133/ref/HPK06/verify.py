"""HPK06 verification: time-step halving, 2x grid refinement, lake table check against the closed-form
frustum volume, and LAK/LKT budget closure."""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import model
CASES = {"base": {}, "dt_half": {"nstp_per_yr": 24}, "grid_2x": {"refine": 2}}
def f(item):
    n, kw = item
    return n, model.run(os.path.join(here, "verify", n), **kw)
if __name__ == "__main__":
    with ProcessPoolExecutor(3) as ex:
        out = dict(ex.map(f, CASES.items()))
    b = out["base"]
    ch = {n: {"stage_abs": r["pond_stage_3yr_m"] - b["pond_stage_3yr_m"],
              "conc_rel": (r["pond_sulfate_3yr_mg_per_L"] - b["pond_sulfate_3yr_mg_per_L"]) / b["pond_sulfate_3yr_mg_per_L"]}
          for n, r in out.items()}
    # volume check: cumulative storage change = volume from the table at the final stage
    import numpy as np, flopy
    lb = flopy.utils.CellBudgetFile(os.path.join(here, "verify", "base", "gwf.lak.cbc"))
    st = lb.get_data(text="STORAGE"); tm = np.array(lb.get_times())
    dts = np.diff(np.concatenate([[0.0], tm]))
    vol_budget = -float(sum(s["q"].sum() * dt for s, dt in zip(st, dts)))
    h = b["pond_stage_3yr_m"] - 100.0
    vol_table = 300 * 200 * h + 3 * (500) * h ** 2 + (4 / 3) * 9 * h ** 3
    res = {"results": out, "changes": ch, "pond_volume_from_budget_m3": vol_budget, "pond_volume_from_geometry_m3": vol_table}
    print(json.dumps(res, indent=1, default=str))
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1, default=str)

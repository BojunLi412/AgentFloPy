"""HHT05 verification: time-step halving, grid refinement 10 -> 10/3 m (lake edges and the monitoring-well
centre coincide), and an energy balance of the lake (LKE budget: MVE inflow + GWF exchange + conduction +
outlet = storage change)."""
import json, os, re
from model import *
import sys
out = {}
if "--budget-only" in sys.argv:
    out = json.load(open(os.path.join(HERE, "verification.json")))
for k, kw in {"ref": {}, "dt0.25": dict(dt=0.25), "dx3.33": dict(dx=10.0 / 3), "upstream": dict(scheme="upstream")}.items():
    if k not in out:
        out[k] = run(os.path.join(HERE, "v_" + k), **kw)
    print(k, out[k], flush=True)
lines = open(os.path.join(HERE, "v_ref", "gwe.lst")).read().split("LKE BUDGET FOR ENTIRE MODEL")[-1].splitlines()
cum, side = {}, None
for l in lines:
    if l.strip().startswith("IN:"):
        side = "IN"
    elif l.strip().startswith("OUT:"):
        side = "OUT"
    elif "TOTAL OUT" in l:
        break
    m = re.match(r"^\s+([A-Z\-]+) =\s*([0-9.E+\-]+)", l)
    if side and m:
        cum[f"{side}_{m.group(1)}"] = float(m.group(2))
out["lke_cumulative_budget_J"] = cum
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))

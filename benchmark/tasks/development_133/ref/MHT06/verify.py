"""MHT06 verification: grid (5 -> 5/3 m, same cell centres) and time refinement, advection scheme, and an
energy balance: ESL energy input over 3 yr vs (storage gain + net advective/CHD export) from the GWE budget."""
import json, os, re
from model import *
out = {}
import sys
CASES = {"ref": {}, "dt2.5": dict(dt=2.5), "dx1.667": dict(dx=5.0 / 3), "upstream": dict(scheme="upstream")}
for k, kw in CASES.items():
    if os.path.exists(os.path.join(HERE, "verification.json")) and "--budget-only" in sys.argv:
        out = json.load(open(os.path.join(HERE, "verification.json"))); break
    out[k] = run(os.path.join(HERE, "v_" + k), **kw)
lines = open(os.path.join(HERE, "v_ref", "gwe.lst")).read().split("ENERGY BUDGET FOR ENTIRE MODEL")[-1].splitlines()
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
out["cumulative_energy_budget_J"] = cum
out["esl_expected_J"] = QV_W * 60 * 40 * 10 * 86400 * TEND
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))

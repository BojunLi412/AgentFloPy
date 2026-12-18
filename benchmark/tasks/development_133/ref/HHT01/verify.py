"""HHT01 verification: grid (central cell 2 m -> 1 m, growth 1.15 -> 1.12, half-width 300 -> 400 m) and time
step (2 d -> 1 d) refinement, advection scheme, and an energy balance (injected energy relative to 11 degC vs
recovered + energy left in the ground + losses), using the MWE budget in the listing."""
import json, os
from model import *
out = {}
for k, kw in {"ref": {}, "dt1": dict(dt=1.0), "fine_grid_dt1": dict(dmin=1.0, growth=1.12, half=400.0, dt=1.0),
              "half400": dict(half=400.0), "upstream": dict(scheme="upstream")}.items():
    out[k] = run(os.path.join(HERE, "v_" + k), **kw)
    print(k, out[k], flush=True)
out["injected_energy_rel_11C_MWh"] = Q * 120 * 1000 * 4184 * (TINJ - T0) / 3.6e9
out["recovery_efficiency"] = out["ref"]["recovered_energy_MWh"] / out["injected_energy_rel_11C_MWh"]
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))

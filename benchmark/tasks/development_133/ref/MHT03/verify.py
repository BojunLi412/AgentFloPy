"""MHT03 verification: grid and time refinement, and an energy balance: heat lost by the pit
(rho_w c_w V dT) vs cumulative LAKEBED-COND energy in the LKE budget."""
import json, os
import numpy as np
import flopy
from model import *
out = {}
for k, kw in {"ref": {}, "dt0.5": dict(dt=0.5), "dx1.5": dict(dx=1.5), "dz0.5": dict(dz=0.5),
              "domain_L130": None}.items():
    if kw is None:
        import model as m
        m.L = 130.0
        out[k] = m.run(os.path.join(HERE, "v_" + k))
        m.L = 90.0
        continue
    out[k] = run(os.path.join(HERE, "v_" + k), **kw)
# cumulative LKE budget (last LKE budget table in the GWE listing): OUT LAKEBED-COND
lines = open(os.path.join(HERE, "v_ref", "gwe.lst")).read().split("LKE BUDGET FOR ENTIRE MODEL")[-1].splitlines()
iout = [i for i, l in enumerate(lines) if l.strip().startswith("OUT:")][0]
cond = [l for l in lines[iout:] if "LAKEBED-COND" in l][0].split()[2]
out["energy_lost_conduction_J"] = float(cond)
out["energy_lost_from_pit_dT_J"] = float(1000 * 4184 * PIT * PIT * DEPTH * (T_PIT0 - out["ref"]["pit_temp_180d_C"]))
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))

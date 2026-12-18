"""EHT05 verification: thermal-front (plug-flow energy balance) radius, grid/time refinement, domain size,
advection scheme, and the trap (volumetric 2.2 MJ/m3/K entered directly as heat_capacity_solid)."""
import json, os
import numpy as np
from model import *
rcb = POR * 4.184e6 + (1 - POR) * RHOC_S
out = {"plug_flow_front_time_d": np.pi * B * ROBS ** 2 * rcb / (Q * 4.184e6)}
cases = {
    "ref": {},
    "fine_dx1_dt0.25": dict(dx=1.0, half=160, dt=0.25),
    "coarse_dx3_dt1": dict(dx=3.0, half=54, dt=1.0),
    "domain_x1.5": dict(half=120),
    "upstream_scheme": dict(scheme="upstream"),
    "trap_cs_2.2e6": dict(cs=2.2e6, tend=400.0),
    "trap_cs_2200": dict(cs=2200.0, tend=400.0),
}
for k, kw in cases.items():
    out[k] = run(os.path.join(HERE, "v_" + k), **kw)["time_to_15C_at_30m_d"]
json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1)
print(json.dumps(out, indent=1))

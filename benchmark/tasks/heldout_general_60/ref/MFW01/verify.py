"""MFW01 verification: time-step refinement, grid refinement (12.5 m cells, same extent +-12.5 m) and an
independent reconstruction of the well-bore head from the cell heads and connection flows with the
Thiem + skin formula (r_eff = 0.28*sqrt(2)*dx/2 / 2 ... Peaceman 0.198 dx), plus the MAW budget closure."""
import json
import numpy as np
import model
from model import *

out = {"reference": run("reference", 40, 1.12), "steps_80": run("reference", 80, 1.06),
       "grid_12p5m": run("reference", 40, 1.12, n=401, dx=12.5)}
r = out["reference"]
reff = 0.28 * np.sqrt(2.0 * DX * DX) / 2.0          # MAW effective radius for a square DIS cell
rec = {}
for lay, q, hcell, k, b in ((1, r["q_conn1"], r["cell_h1"], KH[0], TOPS[0] - TOPS[1]),
                             (3, r["q_conn3"], r["cell_h3"], KH[2], TOPS[2] - TOPS[3])):
    skin = (k * b / (KSK * b) - 1.0) * np.log(RSK / RW)
    csat = 2 * np.pi * k * b / (np.log(reff / RW) + skin)       # saturated conductance (Thiem + skin)
    hw = hcell
    for _ in range(100):                                       # convertible layer: MAW scales by the
        sat = 1.0 if lay == 3 else ((0.5 * (hcell + hw)) - TOPS[1]) / b   # saturation at the mean head
        hw = hcell - q / (sat * csat)
    rec[f"layer{lay}"] = {"hw_from_thiem_skin": hw}
out["thiem_skin_reconstruction"] = rec
out["maw_budget_closure_m3_per_d"] = r["q_conn1"] + r["q_conn3"] - Q
print(json.dumps(out, indent=1, default=float))
(model.HERE / "verify.json").write_text(json.dumps(out, indent=1, default=float))

"""EFL01 reference: Dupuit flow in an unconfined strip between two canals with recharge.

run(ws, dx=1.0, confined=False) -> answer dict.  confined=True is the trap (flopy icelltype default 0).
"""
import json
import os
import sys

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
L = 1500.0
H1, H2 = 25.0, 18.0
K = 5.0e-5 * 86400.0          # m/s -> m/d
R = 0.300 / 365.0             # mm/yr -> m/d
TOP, BOT = 40.0, 0.0
W = 1.0                       # model width (m) -> per-metre answers


def run(ws, dx=1.0, confined=False):
    n = int(round(L / dx)) + 1          # cell centres at x = 0, dx, ..., L
    sim = flopy.mf6.MFSimulation(sim_name="efl01", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-9, inner_dvclose=1e-10,
                         outer_maximum=500, inner_maximum=500,
                         linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="newton", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=n, delr=dx, delc=W, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0 if confined else 1, k=K, save_flows=True)
    flopy.mf6.ModflowGwfic(gwf, strt=22.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), H1], [(0, 0, n - 1), H2]])
    # recharge on the strip 0..L: interior cells full width, end cells half width
    rch = np.full(n, R)
    rch[0] = rch[-1] = 0.0
    rspd = [[(0, 0, j), rch[j]] for j in range(n) if rch[j] > 0]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rspd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    h = gwf.output.head().get_data()[0, 0, :]
    x = np.arange(n) * dx
    # divide = head maximum, parabolic refinement around the max node
    i = int(np.argmax(h))
    if 0 < i < n - 1:
        a, b, c = h[i - 1], h[i], h[i + 1]
        den = a - 2 * b + c
        off = 0.5 * (a - c) / den if den != 0 else 0.0
        xd = x[i] + off * dx
    else:
        xd = x[i]
    cbc = gwf.output.budget()
    chd = cbc.get_data(text="CHD")[0]
    qB = -float(chd["q"][chd["node"] == n][0]) / W      # flow out of aquifer into canal B
    # interior recharge cell nearest canal B covers only half its width (dx/2 near x=L is in the CHD cell)
    qB += R * dx / 2.0
    hmid = float(np.interp(750.0, x, h))
    return {"x_divide_m": float(xd), "q_canalB_m2_per_d": float(qB), "h_x750_m": hmid}


def analytic():
    a = (H2**2 - H1**2) / L
    xd = (a + R / K * L) / (2 * R / K)
    xd = L / 2 + a * K / (2 * R)
    qB = -(K / 2) * (a + (R / K) * (L - 2 * L))
    h750 = np.sqrt(H1**2 + a * 750 + R / K * 750 * (L - 750))
    return {"x_divide_m": xd, "q_canalB_m2_per_d": qB, "h_x750_m": float(h750)}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans, analytic())

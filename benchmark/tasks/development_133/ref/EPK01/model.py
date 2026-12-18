"""EPK01 reference: steady MAW (THIEM) at the centre of a circular island, confined aquifer.
Answer: water level inside the pumping well and drawdown at an observation well 100 m east."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
GPM = 3.785411784e-3 * 1440.0  # m3/d per US gpm
FT = 0.3048

Q = 350.0 * GPM               # m3/d
K = 45.0 * FT                 # m/d
TOP, BOT = 285.0, 267.0       # confined sandstone
H0 = 312.40                   # reservoir level (m)
RISL = 1200.0                 # island radius (m)
RW = 5.0 * 0.0254             # well radius (m)
XOBS = 100.0


def run(ws, trap=None, dx=10.0, half=1300.0):
    n = int(round(2 * half / dx))
    if n % 2 == 0:
        n += 1                      # well in the centre cell
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-6, inner_dvclose=1e-8, linear_acceleration="cg")
    g = flopy.mf6.ModflowGwf(sim, modelname="isl", save_flows=True)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=n, ncol=n, delr=dx, delc=dx, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=K)
    flopy.mf6.ModflowGwfic(g, strt=H0)
    c = (n - 1) / 2
    xc = (np.arange(n) - c) * dx
    X, Y = np.meshgrid(xc, xc)
    R = np.hypot(X, Y)
    chd = [((0, i, j), H0) for i in range(n) for j in range(n) if R[i, j] >= RISL]
    flopy.mf6.ModflowGwfchd(g, stress_period_data=chd)
    ic = int(c)
    flopy.mf6.ModflowGwfmaw(g, save_flows=True, head_filerecord="isl.maw.hds", budget_filerecord="isl.maw.cbc",
                            packagedata=[(0, RW, BOT, H0, "THIEM", 1)],
                            connectiondata=[(0, 0, (0, ic, ic), TOP, BOT, 0.0, 0.0)],
                            perioddata={0: [(0, "RATE", -Q)]})
    flopy.mf6.ModflowGwfoc(g, head_filerecord="isl.hds", budget_filerecord="isl.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    h = flopy.utils.HeadFile(os.path.join(ws, "isl.hds")).get_data()[0]
    hw = flopy.utils.HeadFile(os.path.join(ws, "isl.maw.hds"), text="HEAD").get_data().ravel()[0]
    # obs 100 m east: interpolate linearly between cell centres along the row
    jx = c + XOBS / dx
    j0 = int(np.floor(jx)); f = jx - j0
    hobs = (1 - f) * h[ic, j0] + f * h[ic, j0 + 1]
    well_level = hw if trap != "cell_head" else h[ic, ic]
    return {"well_water_level_m": float(well_level), "drawdown_obs_100m_m": float(H0 - hobs)}


if __name__ == "__main__":
    d = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(d, "run"))
    json.dump(ans, open(os.path.join(d, "answer.json"), "w"), indent=1)
    print(ans)

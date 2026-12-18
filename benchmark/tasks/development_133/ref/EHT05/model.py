"""EHT05 reference: warm-water injection into a confined aquifer; arrival of the mid-point temperature
(15 degC) at an observation well 30 m away (GWF-GWE, steady flow, transient heat).

Units: m, days, J, degC. Solid volumetric heat capacity 2.2 MJ/m3/K with grain density 2650 kg/m3
-> heat_capacity_solid = 2.2e6/2650 = 830.19 J/kg/K.  5 L/s = 432 m3/d.
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

B, K = 20.0, 25.0
POR, RHOS, RHOC_S = 0.25, 2650.0, 2.2e6
KTS_W, KTW_W = 2.8, 0.6
Q = 5.0e-3 * 86400.0
T0, TINJ, TTHR = 10.0, 20.0, 15.0
ROBS = 30.0


def run(ws, dx=2.0, half=80, dt=0.5, tend=140.0, cs=RHOC_S / RHOS, scheme="tvd"):
    n = 2 * half + 1
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(tend, int(round(tend / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", inner_dvclose=1e-9, outer_dvclose=1e-8)
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=1, nrow=n, ncol=n, delr=dx, delc=dx, top=B, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=0)
    c = half
    flopy.mf6.ModflowGwfwel(gwf, auxiliary="TEMP", stress_period_data=[((0, c, c), Q, TINJ)], pname="WEL")
    edge = [(0, i, j) for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary="TEMP", stress_period_data=[(e, 50.0, T0) for e in edge], pname="CHD")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab",
                                inner_dvclose=1e-7, outer_dvclose=1e-6, outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(ims2, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=cs, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, ktw=KTW_W * 86400, kts=KTS_W * 86400)
    flopy.mf6.ModflowGwessm(gwe, sources=[("WEL", "AUX", "TEMP"), ("CHD", "AUX", "TEMP")])
    off = int(round(ROBS / dx))
    flopy.mf6.ModflowUtlobs(gwe, continuous={"obs.csv": [("tobs", "temperature", (0, c, c + off))]},
                            pname="obs", filename="gwe.obs")
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    d = np.genfromtxt(os.path.join(ws, "obs.csv"), delimiter=",", names=True)
    t, T = np.r_[0.0, d["time"]], np.r_[T0, d["TOBS"]]
    i = np.argmax(T >= TTHR)
    if T[i] < TTHR:
        return {"time_to_15C_at_30m_d": float("nan")}
    tt = t[i - 1] + (TTHR - T[i - 1]) / (T[i] - T[i - 1]) * (t[i] - t[i - 1])
    return {"time_to_15C_at_30m_d": float(tt)}


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)

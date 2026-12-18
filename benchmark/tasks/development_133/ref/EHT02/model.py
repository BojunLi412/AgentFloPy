"""EHT02 reference: 1-D advection + conduction of a warm infiltration front along an aquifer strip (GWF-GWE).

Units: m, days, J, degC. Solid specific heat 0.84 kJ/kg/K -> 840 J/kg/K; conductivities W/m/K x 86400.
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

L, B, W = 150.0, 5.0, 1.0          # strip length, aquifer thickness, width (m)
K = 30.0                            # m/d
Q_DARCY = 0.30                      # m/d
POR, RHOS = 0.30, 2650.0
CS_KJ = 0.84                        # kJ/kg/K
KTS_W, KTW_W = 2.6, 0.6             # W/m/K
T0, TIN = 9.0, 18.0
TEND, XOBS = 100.0, 45.0


def run(ws, dx=0.5, dt=0.5, cs=CS_KJ * 1000.0, scheme="tvd", inlet="flux"):
    ncol = int(round(L / dx))
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TEND, int(round(TEND / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", inner_dvclose=1e-10, outer_dvclose=1e-9)
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=1, nrow=1, ncol=ncol, delr=dx, delc=W, top=B, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=0)
    qin = Q_DARCY * B * W
    flopy.mf6.ModflowGwfwel(gwf, auxiliary="TEMP", stress_period_data=[((0, 0, 0), qin, TIN)], pname="WEL")
    flopy.mf6.ModflowGwfchd(gwf, auxiliary="TEMP", stress_period_data=[((0, 0, ncol - 1), 10.0, T0)], pname="CHD")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", head_filerecord="gwf.hds",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab",
                                inner_dvclose=1e-10, outer_dvclose=1e-9)
    sim.register_ims_package(ims2, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=cs, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, ktw=KTW_W * 86400, kts=KTS_W * 86400)
    if inlet == "flux":
        flopy.mf6.ModflowGwessm(gwe, sources=[("WEL", "AUX", "TEMP"), ("CHD", "AUX", "TEMP")])
    else:  # Dirichlet: hold the inlet cell at TIN
        flopy.mf6.ModflowGwessm(gwe, sources=[("WEL", "AUX", "TEMP"), ("CHD", "AUX", "TEMP")])
        flopy.mf6.ModflowGwectp(gwe, stress_period_data=[((0, 0, 0), TIN)])
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    T = gwe.output.temperature().get_data()[0, 0, :]
    xc = dx * (np.arange(ncol) + 0.5)
    return {"temp_x45m_100d_C": float(np.interp(XOBS, xc, T))}


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)

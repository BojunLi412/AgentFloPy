"""EHT01 reference: 1-D transient conduction below a heated slab (GWE only, no flow model).

Units: m, days, J, degC. Conductivities given in W/m/K are converted to J/d/m/K (x 86400).
"""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

POR, KTS_W, KTW_W, RHOS, CS = 0.35, 2.9, 0.6, 2650.0, 840.0
T0, TS, TEND = 8.0, 20.0, 60.0
ZOBS = 1.5


def run(ws, dz=0.05, depth=10.0, dt=0.5, wpk=86400.0):
    """wpk = factor applied to W/m/K values (86400 is correct for days)."""
    nl = int(round(depth / dz))
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TEND, int(round(TEND / dt)), 1.0)])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    flopy.mf6.ModflowIms(sim, linear_acceleration="bicgstab", inner_dvclose=1e-9, outer_dvclose=1e-8)
    flopy.mf6.ModflowGwedis(gwe, nlay=nl, nrow=1, ncol=1, delr=1.0, delc=1.0, top=0.0,
                            botm=-dz * np.arange(1, nl + 1))
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=CS, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, ktw=KTW_W * wpk, kts=KTS_W * wpk)
    flopy.mf6.ModflowGwectp(gwe, stress_period_data=[((0, 0, 0), TS)])
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    T = gwe.output.temperature().get_data()[:, 0, 0]
    zc = dz * (np.arange(nl) + 0.5)
    return {"temp_1p5m_60d_C": float(np.interp(ZOBS, zc, T))}


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)

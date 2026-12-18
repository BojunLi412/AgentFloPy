"""EHT04 reference: single borehole heat exchanger (line sink) in a stagnant confined aquifer, GWE only.

Units: m, days, J, degC. 60 W/m over 25 m of aquifer = 1500 W = 1.296e8 J/d removed from one cell.
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

B = 25.0
POR, KTS_W, KTW_W, RHOS, CS = 0.25, 3.0, 0.6, 2650.0, 800.0
Q_WPM = 60.0
T0, TEND, ROBS = 12.0, 180.0, 3.0


def run(ws, dx=0.5, n=201, dt=1.0, rate=None):
    if rate is None:
        rate = -Q_WPM * B * 86400.0
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TEND, int(round(TEND / dt)), 1.0)])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    flopy.mf6.ModflowIms(sim, linear_acceleration="bicgstab", inner_dvclose=1e-10, outer_dvclose=1e-9)
    flopy.mf6.ModflowGwedis(gwe, nlay=1, nrow=n, ncol=n, delr=dx, delc=dx, top=B, botm=0.0)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=CS, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, ktw=KTW_W * 86400, kts=KTS_W * 86400)
    c = n // 2
    flopy.mf6.ModflowGweesl(gwe, stress_period_data=[((0, c, c), rate)])
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    T = gwe.output.temperature().get_data()[0]
    off = int(round(ROBS / dx))
    return {"temp_drop_r3m_180d_K": float(T0 - T[c, c + off])}


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)

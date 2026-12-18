"""EHT03 reference: steady 1-D conduction around a buried heating mat (GWE only, ESL + CTP).

Units: m, days, J, degC. The stated conductivity is the BULK value, so ktw = kts = 2.2 W/m/K.
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

NL, DZ = 41, 0.25
POR, KB_W, RHOS, CS = 0.30, 2.2, 2700.0, 820.0
Q_WM2 = 12.0          # W per m2 of mat
T0 = 10.0
HEATER_LAY = 20       # zero-based (layer 21)


def run(ws, ktw_w=KB_W, kts_w=KB_W, years=10.0, nstp=200, wfac=86400.0):
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(years * 365.0, nstp, 1.05)])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    flopy.mf6.ModflowIms(sim, linear_acceleration="bicgstab", inner_dvclose=1e-10, outer_dvclose=1e-9)
    flopy.mf6.ModflowGwedis(gwe, nlay=NL, nrow=1, ncol=1, delr=1.0, delc=1.0, top=0.0,
                            botm=-DZ * np.arange(1, NL + 1))
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=CS, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, ktw=ktw_w * 86400, kts=kts_w * 86400)
    flopy.mf6.ModflowGwectp(gwe, stress_period_data=[((0, 0, 0), T0), ((NL - 1, 0, 0), T0)])
    flopy.mf6.ModflowGweesl(gwe, stress_period_data=[((HEATER_LAY, 0, 0), Q_WM2 * 1.0 * wfac)])
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    T = gwe.output.temperature().get_data()[:, 0, 0]
    return {"mat_layer_temp_steady_C": float(T[HEATER_LAY])}


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)

"""MHT06 reference: heat-generating buried waste body (1.2 W/m3) in a 3-layer saturated aquifer with
regional flow (GWF-GWE, ESL). Units: m, days, J, degC.

ESL per cell = 1.2 W/m3 x cell volume (layer thicknesses 4 m and 6 m differ) x 86400 s/d.
Bulk conductivity 2.0 W/m/K is the saturated-medium value -> ktw = kts = 2.0 W/m/K.
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

LX, LY = 400.0, 200.0
TOP, BOTM = 0.0, [-4.0, -10.0, -20.0]
KH = [3.0, 15.0, 35.0]
H_W, H_E = 12.0, 11.0
WASTE_X, WASTE_Y, WASTE_LAY = (100.0, 160.0), (80.0, 120.0), (0, 1)
QV_W = 1.2           # W/m3
POR, RHOS, CS = 0.30, 2600.0, 900.0
KB_W = 2.0
T0 = 10.0
TEND = 3 * 365.0
MW = (192.5, 102.5, 1)    # x, y, layer index (layer 2)


def run(ws, dx=5.0, dt=5.0, esl_mode="volume", ktw_w=KB_W, kts_w=KB_W, scheme="tvd", mw_lay=MW[2]):
    ncol, nrow = int(round(LX / dx)), int(round(LY / dx))
    xc = dx * (np.arange(ncol) + 0.5)
    yc = LY - dx * (np.arange(nrow) + 0.5)
    thk = -np.diff([TOP] + BOTM)
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TEND, int(round(TEND / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", inner_dvclose=1e-9, outer_dvclose=1e-8,
                               inner_maximum=1000, outer_maximum=100, linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=3, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    flopy.mf6.ModflowGwfnpf(gwf, k=KH, k33=[k / 10 for k in KH], icelltype=0)
    chd = [((k, i, 0), H_W, T0) for k in range(3) for i in range(nrow)] + \
          [((k, i, ncol - 1), H_E, T0) for k in range(3) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary="TEMP", stress_period_data=chd, pname="CHD")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", inner_dvclose=1e-5,
                                outer_dvclose=1e-4, outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(ims2, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=CS, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, alh=2.0, ath1=0.2, ath2=0.05, atv=0.05,  # ath2 fix 2026-10-01
                           ktw=ktw_w * 86400, kts=kts_w * 86400)
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD", "AUX", "TEMP")])
    ix = np.where((xc > WASTE_X[0]) & (xc < WASTE_X[1]))[0]
    iy = np.where((yc > WASTE_Y[0]) & (yc < WASTE_Y[1]))[0]
    esl = []
    for k in WASTE_LAY:
        if esl_mode == "volume":
            vol = dx * dx * thk[k]
        elif esl_mode == "area":          # W/m3 applied per m2 of cell area
            vol = dx * dx
        elif esl_mode == "uniform":        # layer-1 thickness used for every layer
            vol = dx * dx * thk[0]
        else:                              # whole 10-m waste column assigned to each layer cell
            vol = dx * dx * (thk[0] + thk[1])
        esl += [((k, i, j), QV_W * vol * 86400.0) for i in iy for j in ix]
    flopy.mf6.ModflowGweesl(gwe, stress_period_data=esl, pname="ESL")
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    T = gwe.output.temperature().get_data()
    i, j = int(np.argmin(abs(yc - MW[1]))), int(np.argmin(abs(xc - MW[0])))
    return {"temp_mw_layer2_3yr_C": float(T[mw_lay, i, j]), "max_temp_3yr_C": float(T.max())}


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)

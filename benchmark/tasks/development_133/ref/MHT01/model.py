"""MHT01 reference: warm cooling-water reinjection into a heterogeneous (paleochannel) confined aquifer.
GWF-GWE, steady flow, transient heat. Units: m, days, J, degC.

Conversions: 8 L/s = 691.2 m3/d; K_channel 1.0e-3 m/s = 86.4 m/d; 0.85 kJ/kg/K = 850 J/kg/K;
W/m/K x 86400 -> J/d/m/K.
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

LX, LY, B = 600.0, 300.0, 15.0
K_BG, K_CH = 12.0, 1.0e-3 * 86400.0
CH_Y = (120.0, 180.0)
H_W, H_E = 30.0, 27.0
POR, RHOS, CS = 0.25, 2650.0, 850.0
KTS_W, KTW_W = 3.2, 0.6
ALH, ATH = 2.0, 0.2
Q_INJ = 2.5e-3 * 86400.0
T0, TINJ = 11.0, 26.0
XW, YW = 62.5, 152.5
OBS = {"mw1": (302.5, 152.5), "mw2": (202.5, 112.5)}
TEND = 730.0


def run(ws, dx=5.0, dt=5.0, cs=CS, wpk=86400.0, chd_in_ssm=True, scheme="tvd"):
    ncol, nrow = int(round(LX / dx)), int(round(LY / dx))
    xc = dx * (np.arange(ncol) + 0.5)
    yc = LY - dx * (np.arange(nrow) + 0.5)   # row 0 at north (y = LY)
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TEND, int(round(TEND / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", inner_dvclose=1e-9, outer_dvclose=1e-8,
                               inner_maximum=1000, outer_maximum=100)
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=B, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    k = np.full((nrow, ncol), K_BG)
    k[(yc > CH_Y[0]) & (yc < CH_Y[1]), :] = K_CH
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    flopy.mf6.ModflowGwfnpf(gwf, k=k, icelltype=0)
    iw, jw = int(np.argmin(abs(yc - YW))), int(np.argmin(abs(xc - XW)))
    flopy.mf6.ModflowGwfwel(gwf, auxiliary="TEMP", stress_period_data=[((0, iw, jw), Q_INJ, TINJ)], pname="WEL")
    chd = [((0, i, 0), H_W, T0) for i in range(nrow)] + [((0, i, ncol - 1), H_E, T0) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary="TEMP", stress_period_data=chd, pname="CHD")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab",
                                inner_dvclose=1e-7, outer_dvclose=1e-6, outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(ims2, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=cs, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, alh=ALH, ath1=ATH, ktw=KTW_W * wpk, kts=KTS_W * wpk)
    src = [("WEL", "AUX", "TEMP")] + ([("CHD", "AUX", "TEMP")] if chd_in_ssm else [])
    flopy.mf6.ModflowGwessm(gwe, sources=src)
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    T = gwe.output.temperature().get_data()[0]
    from scipy.interpolate import RegularGridInterpolator
    f = RegularGridInterpolator((yc[::-1], xc), T[::-1, :])
    return {f"temp_{k}_2yr_C": float(f((y, x))) for k, (x, y) in OBS.items()}


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)

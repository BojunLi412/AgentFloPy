"""MHT04 reference: warm treated-effluent infiltration basin over a thick unsaturated zone; UZF + UZE
(GWF-GWE, transient). Units: m, days, J, degC.

Conversions: 18.5 L/s over a 40 m x 40 m basin -> 18.5e-3*86400/1600 = 0.999 m/d per unit area;
vertical Ksat 1.75e-5 m/s = 1.512 m/d; aquifer K 1.2e-4 m/s = 10.368 m/d.
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

LX = 300.0
TOP, BOT = 30.0, 0.0
K_AQ = 1.2e-4 * 86400.0
SY, SS = 0.20, 1.0e-5
H_W, H_E = 15.0, 14.4
BASIN = (130.0, 170.0)         # x and y extent of the basin
Q_LPS = 18.5
VKS = 1.75e-5 * 86400.0
THTR, THTS, THTI, EPS, SURFDEP = 0.05, 0.32, 0.10, 4.0, 0.5
POR, RHOS, CS = 0.32, 2650.0, 850.0
KTS_W, KTW_W = 2.5, 0.6
T_GW, T_INF = 11.0, 24.0
TEND = 150.0
OBS = {"mw1": (222.5, 147.5), "mw2": (152.5, 212.5)}


def run(ws, dx=5.0, dt=1.0, finf=None, vks=VKS, set_inf_temp=True, scheme="tvd"):
    n = int(round(LX / dx))
    xc = dx * (np.arange(n) + 0.5)
    yc = LX - dx * (np.arange(n) + 0.5)
    inb_x = (xc > BASIN[0]) & (xc < BASIN[1])
    inb_y = (yc > BASIN[0]) & (yc < BASIN[1])
    area = (BASIN[1] - BASIN[0]) ** 2
    if finf is None:
        finf = Q_LPS * 1e-3 * 86400.0 / area
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TEND, int(round(TEND / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="moderate", linear_acceleration="bicgstab",
                               inner_maximum=500, outer_maximum=200)
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=1, nrow=n, ncol=n, delr=dx, delc=dx, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W - (H_W - H_E) * (xc - xc[0]) / (xc[-1] - xc[0]) * np.ones((n, n)))
    flopy.mf6.ModflowGwfnpf(gwf, k=K_AQ, icelltype=1)
    flopy.mf6.ModflowGwfsto(gwf, sy=SY, ss=SS, iconvert=1, transient={0: True})
    chd = [((0, i, 0), H_W, T_GW) for i in range(n)] + [((0, i, n - 1), H_E, T_GW) for i in range(n)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary="TEMP", stress_period_data=chd, pname="CHD")
    cells = [(i, j) for i in np.where(inb_y)[0] for j in np.where(inb_x)[0]]
    pd = [(k, (0, i, j), 1, -1, SURFDEP, vks, THTR, THTS, THTI, EPS) for k, (i, j) in enumerate(cells)]
    per = [(k, finf, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0) for k in range(len(cells))]
    flopy.mf6.ModflowGwfuzf(gwf, pname="UZF", nuzfcells=len(cells), ntrailwaves=15, nwavesets=40,
                            packagedata=pd, perioddata={0: per}, budget_filerecord="gwf.uzf.cbc")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", inner_dvclose=1e-7,
                                outer_dvclose=1e-6, outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(ims2, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=T_GW)
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=CS, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, ktw=KTW_W * 86400, kts=KTS_W * 86400)
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD", "AUX", "TEMP")])
    uper = [(k, "INFILTRATION", T_INF) for k in range(len(cells))] if set_inf_temp else []
    flopy.mf6.ModflowGweuze(gwe, flow_package_name="UZF", pname="UZE", packagedata=[(k, T_GW) for k in range(len(cells))],
                            uzeperioddata=uper, temperature_filerecord="gwe.uze.bin")
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    T = gwe.output.temperature().get_data()[0]
    from scipy.interpolate import RegularGridInterpolator
    f = RegularGridInterpolator((yc[::-1], xc), T[::-1, :])
    np.save(os.path.join(ws, "T.npy"), T)
    return {f"temp_{k}_150d_C": float(f((y, x))) for k, (x, y) in OBS.items()}


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)

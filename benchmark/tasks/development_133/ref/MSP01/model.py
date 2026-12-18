"""MSP01 reference: Henry-type seawater wedge in a confined coastal aquifer (GWF + GWT + BUY).
Sea face: CHD at sea level (MF6 BUY uses hydraulic head, so a hydrostatic seawater face has uniform head = sea level),
concentration 35 g/L carried in through SSM. Inland face: specified freshwater inflow (WEL, C = 0)."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LX, ZTOP, ZBOT = 300.0, -5.0, -45.0
K_H = 3.0e-11 * 1000.0 * 9.80665 / 1.002e-3 * 86400.0   # m/d from permeability 3.0e-11 m2 (freshwater, 20 C)
K_V = 6.0e-12 * 1000.0 * 9.80665 / 1.002e-3 * 86400.0   # m/d from 6.0e-12 m2
POR, AL, AT = 0.30, 2.0, 0.2
DM = 1.0e-9 * 86400.0                 # m2/d
Q_IN = 30.0e-3 * 86400.0 / 1000.0     # 30 L/s per km of shoreline -> m3/d per m
CS, RHO_S = 35.0, 1025.0
DRHODC = (RHO_S - 1000.0) / CS


def run(ws, dx=2.5, dz=1.0, dt=20.0, years=25.0, sea_head="hydraulic", ssm_sea=True, scheme="tvd"):
    ncol = int(round(LX / dx))
    nlay = int(round((ZTOP - ZBOT) / dz))
    botm = ZTOP - dz * np.arange(1, nlay + 1)
    zc = ZTOP - dz * (np.arange(nlay) + 0.5)
    tend = years * 365.25
    nstp = int(round(tend / dt))
    sim = flopy.mf6.MFSimulation(sim_name="msp01", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(tend, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-7, inner_dvclose=1e-9,
                                linear_acceleration="bicgstab", filename="gwf.ims")
    sim.register_ims_package(imsf, ["gwf"])
    dis = dict(nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=ZTOP, botm=botm)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=K_H, k33=K_V, icelltype=0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1.0e-5, transient=True)
    flopy.mf6.ModflowGwfbuy(gwf, denseref=1000.0, packagedata=[(0, DRHODC, 0.0, "gwt", "SALT")])
    chd = []
    for k in range(nlay):
        h = 0.0 if sea_head == "hydraulic" else (RHO_S / 1000.0) * 0.0 - (RHO_S - 1000.0) / 1000.0 * zc[k]
        chd.append([(k, 0, ncol - 1), h, CS])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["SALT"], pname="sea")
    wel = [[(k, 0, 0), Q_IN * dz / (ZTOP - ZBOT), 0.0] for k in range(nlay)]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, auxiliary=["SALT"], pname="inland")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-7, inner_dvclose=1e-9,
                                linear_acceleration="bicgstab", filename="gwt.ims")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=CS)   # aquifer initially saturated with seawater
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, atv=AT, diffc=DM)
    srcs = [("inland", "AUX", "SALT")]
    if ssm_sea:
        srcs.append(("sea", "AUX", "SALT"))
    flopy.mf6.ModflowGwtssm(gwt, sources=srcs)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn",
                           saverecord=[("CONCENTRATION", "FREQUENCY", max(1, nstp // 40))])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    ucn = gwt.output.concentration()
    times = ucn.get_times()
    xc = (np.arange(ncol) + 0.5) * dx
    def toe(c):
        cb = c[-1, 0, :]
        # first x (from the inland side) where the bottom-layer concentration reaches 17.5 g/L
        idx = np.where(cb >= 0.5 * CS)[0]
        if len(idx) == 0:
            return 0.0
        i = idx[0]
        if i == 0:
            return LX
        x = np.interp(0.5 * CS, [cb[i - 1], cb[i]], [xc[i - 1], xc[i]])
        return LX - x
    c_end = ucn.get_data(totim=times[-1])
    hist = [(t, toe(ucn.get_data(totim=t))) for t in times]
    h = gwf.output.head().get_data()
    kmid = nlay // 2
    hin = float(0.5 * (h[kmid - 1, 0, 0] + h[kmid, 0, 0]))
    return {"toe_distance_m": float(toe(c_end)), "inland_head_m": hin, "_toe_history": hist}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    hist = ans.pop("_toe_history")
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans)
    for t, x in hist[::4]:
        print(round(t / 365.25, 1), round(x, 2))

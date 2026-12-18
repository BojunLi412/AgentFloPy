"""MTR07 reference: TCE back-diffusion from a clay aquitard after source removal (2-D cross-section).

Units: m, days, mg/L. diffc = tortuosity factor x free-solution diffusion coefficient (converted to m2/d).
Source zone: fixed concentration (CNC) in the sand cells x = 0-10 m during the 20-yr loading period; after
excavation the source is gone (CNC removed; clean groundwater keeps entering from upgradient).
"""
import json
from pathlib import Path

import numpy as np
import flopy
from trcommon import MF6, YEAR, ims_gwf, ims_gwt, run_sim, first_crossing

HERE = Path(__file__).resolve().parent

LX, DX = 200.0, 2.0
SAND_TOP, SAND_BOT, CLAY_BOT = 9.0, 4.0, 0.0
K_SAND, K_CLAY = 15.0, 1e-5
H_IN, H_OUT = 10.6, 10.0
POR_SAND, POR_CLAY = 0.30, 0.40
RHOB_SAND, RHOB_CLAY = 1800.0, 1600.0
KD_SAND, KD_CLAY = 0.05e-3, 0.4e-3
D0 = 1.0e-9          # m2/s
TAU_SAND, TAU_CLAY = 0.7, 0.2
AL, ATV = 1.0, 0.01
C_SRC = 1.1
SRC_X = 10.0
T_LOAD = 20.0
T_AFTER = 60.0
XW = 100.0
MCL = 0.005


def layering(fac=1):
    dz = [0.5 / fac] * (10 * fac) + [0.05 / fac] * (20 * fac) + [0.25 / fac] * (12 * fac)
    botm = SAND_TOP - np.cumsum(dz)
    return np.array(dz), botm


def run(ws, dt=10.0, fac=1, dx=DX, d0=None, tau=True, time_from_start=False):
    ws = Path(ws)
    d0 = D0 * 86400.0 if d0 is None else d0
    dz, botm = layering(fac)
    nlay = len(dz)
    ncol = int(round(LX / dx))
    xc = (np.arange(ncol) + 0.5) * dx
    zc = botm + dz / 2
    is_sand = zc > SAND_BOT
    kk = np.where(is_sand, K_SAND, K_CLAY)[:, None, None] * np.ones((nlay, 1, ncol))
    por = np.where(is_sand, POR_SAND, POR_CLAY)[:, None, None] * np.ones((nlay, 1, ncol))
    rhob = np.where(is_sand, RHOB_SAND, RHOB_CLAY)[:, None, None] * np.ones((nlay, 1, ncol))
    kd = np.where(is_sand, KD_SAND, KD_CLAY)[:, None, None] * np.ones((nlay, 1, ncol))
    taus = np.where(is_sand, TAU_SAND, TAU_CLAY) if tau else np.ones(nlay)
    diffc = (taus * d0)[:, None, None] * np.ones((nlay, 1, ncol))
    sim = flopy.mf6.MFSimulation(sim_name="bd", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=2,
                          perioddata=[(T_LOAD * YEAR, int(round(T_LOAD * YEAR / dt)), 1.0),
                                      (T_AFTER * YEAR, int(round(T_AFTER * YEAR / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_gwf(sim, gwf)
    dis = dict(nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=SAND_TOP, botm=botm)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=kk, k33=kk, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_IN)
    sand_lays = [k for k in range(nlay) if is_sand[k]]
    chd = [((k, 0, 0), H_IN, 0.0) for k in sand_lays] + [((k, 0, ncol - 1), H_OUT, 0.0) for k in sand_lays]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_gwt(sim, gwt)
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, alv=AL, ath1=ATV, ath2=ATV, atv=ATV, diffc=diffc)
    flopy.mf6.ModflowGwtmst(gwt, porosity=por, sorption="linear", bulk_density=rhob, distcoef=kd)
    src_cols = [c for c in range(ncol) if xc[c] < SRC_X]
    cnc = [((k, 0, c), C_SRC) for k in sand_lays for c in src_cols]
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data={0: cnc, 1: []})
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run_sim(sim)
    ucn = gwt.output.concentration()
    kw = max(sand_lays)                     # bottom sand layer: screen in the 0.5 m above the clay
    zw = SAND_BOT + 0.25
    lays = [k for k in sand_lays if abs(zc[k] - zw) < 0.25 + 1e-9]
    allc = ucn.get_alldata()[:, :, 0, :]
    times = np.array(ucn.get_times())
    cw = np.array([np.mean([np.interp(XW, xc, allc[i, k, :]) for k in lays]) for i in range(len(times))])
    after = times >= T_LOAD * YEAR - 1e-6
    t_rel = (times[after] - T_LOAD * YEAR) / YEAR
    tc = first_crossing(t_rel, cw[after], MCL, rising=False)
    if time_from_start:
        tc += T_LOAD
    c5 = float(np.interp(5.0, t_rel, cw[after]))
    return {"years_after_removal_to_5ug": tc, "tce_5yr_after_removal_ug_per_L": 1000.0 * c5}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

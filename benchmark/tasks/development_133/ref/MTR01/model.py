"""MTR01 reference: MCPP (mecoprop) leachate from a landfill in a layered aquifer cross-section,
Freundlich sorption, vertical transverse dispersivity.

Units: m, days, g/m3 (= mg/L). Bulk density in kg/m3, so the Freundlich constant given in
mg/kg per (mg/L)^(1/n) becomes 1e-3 x that in g/kg per (g/m3)^(1/n). Exponent = 1/n.
"""
import json
from pathlib import Path

import numpy as np
import flopy
from trcommon import MF6, YEAR, ims_gwf, ims_gwt, run_sim, first_crossing

HERE = Path(__file__).resolve().parent

LX, NLAY, DZ = 600.0, 20, 1.0
TOP = 20.0
K_UP, K_SILT, K_LOW = 30.0, 0.05, 80.0
ANIS = 10.0
SILT_LAYS = (8, 9, 10)          # 0-based layers 9-11 (8-11 m below top)
WINDOW = (250.0, 300.0)         # silt absent between these x
H_W, H_E = 20.0, 18.2
RCH_MM = 250.0
LEACH_MM = 150.0
LANDFILL = (80.0, 180.0)
C_LEACH = 3.0                   # mg/L (3000 ug/L)
POR = 0.30
RHOB = 1750.0                   # kg/m3
KF = 0.6                        # mg/kg per (mg/L)^(1/n)
INV_N = 0.70                    # Freundlich exponent 1/n
AL, ATH, ATV_ = 5.0, 0.5, 0.01  # longitudinal, horizontal transverse, vertical transverse
XW, LAYW = 300.0, 3             # monitoring well MW-3: x = 300 m, screen 3-4 m below top (layer 4)
T_KEY = 20.0                    # years
THR = 0.1                       # mg/L (100 ug/L)
TEND = 30.0


def run(ws, dx=5.0, dt=10.0, exponent=None, kf=None, ath2=None, atv=None, nlay_fac=1):
    ws = Path(ws)
    exponent = INV_N if exponent is None else exponent
    kf = KF * 1e-3 if kf is None else kf
    ath2 = ATV_ if ath2 is None else ath2
    atv = ATH if atv is None else atv
    ncol = int(round(LX / dx))
    nlay = NLAY * nlay_fac
    dz = DZ / nlay_fac
    xc = (np.arange(ncol) + 0.5) * dx
    zc = TOP - (np.arange(nlay) + 0.5) * dz
    botm = TOP - (np.arange(nlay) + 1) * dz
    kh = np.full((nlay, 1, ncol), K_UP)
    depth = TOP - zc
    for k in range(nlay):
        if depth[k] > 11.0:
            kh[k] = K_LOW
        elif depth[k] > 8.0:
            kh[k, 0, :] = np.where((xc > WINDOW[0]) & (xc < WINDOW[1]), K_UP, K_SILT)
    nper = 1
    nstp = int(round(TEND * YEAR / dt))
    sim = flopy.mf6.MFSimulation(sim_name="lf", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=nper, perioddata=[(TEND * YEAR, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_gwf(sim, gwf)
    dis = dict(nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=TOP, botm=botm)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=kh, k33=kh / ANIS, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    chd = [((k, 0, 0), H_W) for k in range(nlay)] + [((k, 0, ncol - 1), H_E) for k in range(nlay)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD-1")
    inlf = (xc > LANDFILL[0]) & (xc < LANDFILL[1])
    rch = np.where(inlf, LEACH_MM, RCH_MM) / 1000.0 / YEAR
    conc = np.where(inlf, C_LEACH, 0.0)
    rspd = [((0, 0, j), rch[j], conc[j]) for j in range(1, ncol - 1)]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rspd, auxiliary=["CONCENTRATION"], pname="RCH-1")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_gwt(sim, gwt)
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, alv=AL, ath1=ATH, ath2=ath2, atv=atv, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR, sorption="freundlich", bulk_density=RHOB, distcoef=kf, sp2=exponent)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("RCH-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run_sim(sim)
    ucn = gwt.output.concentration()
    times = np.array(ucn.get_times())
    allc = ucn.get_alldata()[:, :, 0, :]
    zw = TOP - (LAYW + 0.5) * DZ
    cw = np.array([np.interp(XW, xc, [np.interp(-zw, -zc, allc[i, :, j]) for j in range(ncol)]) for i in range(len(times))])
    c20 = float(np.interp(T_KEY * YEAR, times, cw))
    t01 = first_crossing(times, cw, THR) / YEAR
    return {"mcpp_mw3_20yr_ug_per_L": 1000.0 * c20, "time_mw3_exceeds_100ug_yr": t01}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

"""MTR02 reference: phosphate from a wastewater infiltration basin, Langmuir sorption, heterogeneous plan-view
aquifer, time for a domestic well to exceed 0.10 mg/L P.

Units: m, days, g/m3 (= mg/L). Bulk density kg/m3 = particle density x (1 - porosity).
Langmuir: S = Smax*KL*C/(1+KL*C);  MF6 DISTCOEF = KL (L/mg = m3/g), SP2 = Smax in g/kg (= mg/kg / 1000).
"""
import json
from pathlib import Path

import numpy as np
import flopy
from trcommon import MF6, YEAR, GPM, ims_gwf, ims_gwt, run_sim, first_crossing

HERE = Path(__file__).resolve().parent

LX, LY = 800.0, 500.0
B = 15.0
K_SAND, K_GRAVEL, K_SILT = 15.0, 70.0, 1.5
H_W, H_E = 30.0, 27.6
POR = 0.32
RHO_S = 2650.0                  # kg/m3 particle density
BASIN = (150.0, 250.0, 200.0, 300.0)   # x0, x1, y0, y1
Q_EFF = 600.0                   # m3/d effluent
C_EFF = 6.0                     # mg/L P
SMAX = 30.0                     # mg P / kg
KL = 0.05                       # L / mg
AL, AT = 8.0, 0.8
WELL = (550.0, 235.0)
Q_WELL_GPM = 5.0
THR = 0.10
C_BG = 0.04                     # mg/L P ambient groundwater (also in regional inflow)
TEND = 40.0
T_KEY = 8.0


def kfield(xc, yc):
    X, Y = np.meshgrid(xc, yc)
    k = np.full(X.shape, K_SAND)
    # buried gravel channel running from the basin area to the east, slightly rising northward
    yc_ch = 215.0 + 0.04 * (X - 200.0)
    k[(np.abs(Y - yc_ch) < 35.0) & (X > 180.0) & (X < 760.0)] = K_GRAVEL
    # silt lens south-east of the basin
    k[(X > 300.0) & (X < 450.0) & (Y > 80.0) & (Y < 170.0)] = K_SILT
    return k


def run(ws, d=10.0, dt=10.0, rhob=None, smax=None, kl=None, swap=False, ic=C_BG, c_in=C_BG):
    ws = Path(ws)
    rhob = RHO_S * (1 - POR) if rhob is None else rhob
    smax = SMAX * 1e-3 if smax is None else smax
    kl = KL if kl is None else kl
    ncol, nrow = int(LX / d), int(LY / d)
    xc = (np.arange(ncol) + 0.5) * d
    yc = LY - (np.arange(nrow) + 0.5) * d
    k = kfield(xc, yc)
    nstp = int(round(TEND * YEAR / dt))
    sim = flopy.mf6.MFSimulation(sim_name="pbasin", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TEND * YEAR, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_gwf(sim, gwf)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=B, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=k, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    chd = [((0, r, 0), H_W, c_in) for r in range(nrow)] + [((0, r, ncol - 1), H_E, c_in) for r in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    x0, x1, y0, y1 = BASIN
    cells = [(r, c) for r in range(nrow) for c in range(ncol) if x0 < xc[c] < x1 and y0 < yc[r] < y1]
    rate = Q_EFF / (len(cells) * d * d)
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[((0, r, c), rate, C_EFF) for r, c in cells],
                            auxiliary=["CONCENTRATION"], pname="BASIN")
    rw = int((LY - WELL[1]) // d)
    cw = int(WELL[0] // d)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, rw, cw), -Q_WELL_GPM * GPM)], pname="WEL-1")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_gwt(sim, gwt)
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=ic)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, diffc=0.0)
    if swap:
        dist, sp2 = smax, kl
    else:
        dist, sp2 = kl, smax
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR, sorption="langmuir", bulk_density=rhob, distcoef=dist, sp2=sp2)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("BASIN", "AUX", "CONCENTRATION"), ("CHD-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run_sim(sim)
    ucn = gwt.output.concentration()
    times = np.array(ucn.get_times())
    cwell = ucn.get_ts((0, rw, cw))[:, 1]
    return {"time_well_exceeds_0p10_mgP_yr": first_crossing(times, cwell, THR) / YEAR,
            "p_well_8yr_mg_per_L": float(np.interp(T_KEY * YEAR, times, cwell))}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

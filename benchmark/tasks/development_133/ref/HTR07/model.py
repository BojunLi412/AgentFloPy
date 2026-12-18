"""HTR07 reference: nitrate beneath farmland with a zero-order denitrification zone (peat-rich sediments),
two-well wellfield. Outputs after 25 years: flow-weighted wellfield nitrate in mg/L as NO3, and the
denitrification removal rate in kg N/yr during the 25th year.

Units: m, days, g/m3 as N internally. The zero-order rate is given per m3 of AQUIFER per year; MF6 zero-order
DECAY is per volume of water (multiplied by porosity in the cell), so DECAY = rate / porosity / 365.25.
"""
import json
from pathlib import Path

import numpy as np
import flopy
from trcommon import MF6, YEAR, GPM, ims_gwf, ims_gwt, run_sim

HERE = Path(__file__).resolve().parent

LX, LY, D, B = 1500.0, 1000.0, 20.0, 25.0
H_W, H_E = 42.0, 39.0
POR = 0.30
RCH_MM = 280.0
C_FARM, C_FOREST, C_WEST, C_INIT = 22.0, 1.0, 3.0, 3.0
FARM_YMIN = 500.0
ZONE = (600.0, 900.0, 300.0, 750.0)
DENIT_G_M3AQ_YR = 0.6
W1 = (1100.0, 620.0, 350.0)
W2 = (1150.0, 380.0, 550.0)
N_TO_NO3 = 62.0049 / 14.0067
AL, AT = 15.0, 1.5
T_KEY = 25.0


def run(ws, dt=10.0, d=D, per_water=True, per_day=True, as_no3=True, blend="flow"):
    ws = Path(ws)
    rate = DENIT_G_M3AQ_YR / (POR if per_water else 1.0) / (YEAR if per_day else 1.0)
    ncol, nrow = int(LX / d), int(LY / d)
    xc = (np.arange(ncol) + 0.5) * d
    yc = LY - (np.arange(nrow) + 0.5) * d
    X, Y = np.meshgrid(xc, yc)
    k = np.full(X.shape, 25.0)
    k[(X > 300) & (X < 700) & (Y > 600)] = 60.0
    k[(X > 650) & (X < 950) & (Y > 250) & (Y < 800)] = 12.0
    x0, x1, y0, y1 = ZONE
    zone = (X > x0) & (X < x1) & (Y > y0) & (Y < y1)
    nstp = int(round(T_KEY * YEAR / dt))
    sim = flopy.mf6.MFSimulation(sim_name="denit", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=2,
                          perioddata=[((T_KEY - 1) * YEAR, nstp - int(round(YEAR / dt)), 1.0),
                                      (YEAR, int(round(YEAR / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_gwf(sim, gwf)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=B, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=k, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    chd = [((0, r, 0), H_W, C_WEST) for r in range(nrow)] + [((0, r, ncol - 1), H_E, 0.0) for r in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    rch = [((0, r, c), RCH_MM / 1000 / YEAR, C_FARM if yc[r] > FARM_YMIN else C_FOREST)
           for r in range(nrow) for c in range(1, ncol - 1)]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch, auxiliary=["CONCENTRATION"], pname="RCH-1")
    wells = [((0, int((LY - y) // d), int(x // d)), -g * GPM) for x, y, g in (W1, W2)]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wells, pname="WEL-1")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_gwt(sim, gwt)
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=C_INIT)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR, zero_order_decay=True, decay=np.where(zone, rate, 0.0))
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION"), ("RCH-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run_sim(sim)
    c = gwt.output.concentration().get_data()
    q = np.array([-w[1] for w in wells])
    cw = np.array([c[w[0]] for w in wells])
    cb = float(np.dot(q, cw) / q.sum()) if blend == "flow" else float(cw.mean())
    # denitrification during year 25: sum DECAY-AQUEOUS over the time steps of stress period 2
    cbf = flopy.utils.CellBudgetFile(ws / "gwt.cbc")
    kstpkper = [kk for kk in cbf.get_kstpkper() if kk[1] == 1]
    times = cbf.get_times()
    tot = 0.0
    tprev = (T_KEY - 1) * YEAR
    for kk, t in zip(cbf.get_kstpkper(), times):
        if kk[1] != 1:
            continue
        arr = cbf.get_data(kstpkper=kk, text="DECAY-AQUEOUS")[0]
        tot += -float(np.sum(arr)) * (t - tprev)
        tprev = t
    fac = N_TO_NO3 if as_no3 else 1.0
    return {"wellfield_nitrate_25yr_mg_per_L_as_NO3": cb * fac, "denitrification_year25_kgN_per_yr": float(tot) / 1000.0}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

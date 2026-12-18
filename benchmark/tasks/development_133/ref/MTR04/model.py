"""MTR04 reference: nitrate blend at a water-treatment plant fed by two supply wells in a two-layer aquifer,
with three nitrate sources: regional inflow (north CHD), losing river (south RIV) and agricultural recharge.

Units: m, days, mg/L (nitrate as N).
"""
import json
from pathlib import Path

import numpy as np
import flopy
from trcommon import MF6, YEAR, GPM, ims_gwf, ims_gwt, run_sim

HERE = Path(__file__).resolve().parent

LX, LY = 1000.0, 800.0
TOP, MID, BOT = 30.0, 15.0, 0.0
K1, K2, KV_RATIO = 25.0, 40.0, 0.1
POR = 0.25
H_NORTH = 32.5
C_NORTH = 12.0
RIV_STAGE, RIV_BOT, RIV_COND_PER_M = 31.0, 28.0, 50.0   # m2/d per m of river length (layer 1)
C_RIV = 4.0
RCH_MM = 200.0
C_RCH_AG, C_RCH_OTHER = 30.0, 1.0
AG_YMIN = 450.0                                       # agricultural land north of y = 450 m
C_INIT = 5.0
PW1 = (400.0, 550.0, 150.0)                           # x, y, gpm (layer 1 only)
PW2 = (650.0, 90.0, 600.0)                            # x, y, gpm (both layers, split by transmissivity)
AL, AT, ATV = 10.0, 1.0, 0.1
T_KEY = 15.0


def run(ws, d=20.0, dt=10.0, chd_ssm=True, riv_ssm=True, blend="flow"):
    ws = Path(ws)
    ncol, nrow = int(LX / d), int(LY / d)
    xc = (np.arange(ncol) + 0.5) * d
    yc = LY - (np.arange(nrow) + 0.5) * d
    nstp = int(round(T_KEY * YEAR / dt))
    sim = flopy.mf6.MFSimulation(sim_name="blend", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(T_KEY * YEAR, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_gwf(sim, gwf)
    dis = dict(nlay=2, nrow=nrow, ncol=ncol, delr=d, delc=d, top=TOP, botm=[MID, BOT])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    kh = np.array([K1, K2])[:, None, None] * np.ones((2, nrow, ncol))
    flopy.mf6.ModflowGwfnpf(gwf, k=kh, k33=kh * KV_RATIO, icelltype=0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=H_NORTH)
    chd = [((k, 0, c), H_NORTH, C_NORTH) for k in range(2) for c in range(ncol)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-N")
    riv = [((0, nrow - 1, c), RIV_STAGE, RIV_COND_PER_M * d, RIV_BOT, C_RIV) for c in range(ncol)]
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv, auxiliary=["CONCENTRATION"], pname="RIV-1")
    rch = []
    for r in range(1, nrow):
        for c in range(ncol):
            rch.append(((0, r, c), RCH_MM / 1000 / YEAR, C_RCH_AG if yc[r] > AG_YMIN else C_RCH_OTHER))
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch, auxiliary=["CONCENTRATION"], pname="RCH-1")
    t1, t2 = K1 * (TOP - MID), K2 * (MID - BOT)
    def cell(x, y):
        return int((LY - y) // d), int(x // d)
    r1, c1 = cell(PW1[0], PW1[1])
    r2, c2 = cell(PW2[0], PW2[1])
    q1 = PW1[2] * GPM
    q2 = PW2[2] * GPM
    wells = [((0, r1, c1), -q1), ((0, r2, c2), -q2 * t1 / (t1 + t2)), ((1, r2, c2), -q2 * t2 / (t1 + t2))]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wells, pname="WEL-1")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_gwt(sim, gwt)
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=C_INIT)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, ath2=ATV, atv=AT, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    src = [("RCH-1", "AUX", "CONCENTRATION")]
    if chd_ssm:
        src.append(("CHD-N", "AUX", "CONCENTRATION"))
    if riv_ssm:
        src.append(("RIV-1", "AUX", "CONCENTRATION"))
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run_sim(sim)
    c = gwt.output.concentration().get_data()
    cw = [c[w] for w, _ in wells]
    qs = [-q for _, q in wells]
    if blend == "flow":
        cb = float(np.dot(qs, cw) / np.sum(qs))
    else:  # arithmetic mean of the two wells (PW-2 itself flow-weighted over its two screens)
        cpw2 = (qs[1] * cw[1] + qs[2] * cw[2]) / (qs[1] + qs[2])
        cb = float(0.5 * (cw[0] + cpw2))
    cpw2 = float((qs[1] * cw[1] + qs[2] * cw[2]) / (qs[1] + qs[2]))
    return {"plant_blend_no3n_15yr_mg_per_L": cb, "pw2_no3n_15yr_mg_per_L": cpw2}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

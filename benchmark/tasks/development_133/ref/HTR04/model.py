"""HTR04 reference: chloride at a two-well wellfield with four chloride sources (regional background inflow,
landfill leachate, highway road salt, induced river infiltration); flow-weighted wellfield chloride after
20 years and the share of that chloride derived from road salt.

Units: m, days, mg/L Cl-. Road salt: tonnes NaCl/yr -> g Cl/d (x 35.453/58.443) x infiltrating fraction,
applied with SRC spread evenly over the drainage-strip cells. Conservative solute, so the road-salt share is
obtained by superposition: a second run with only the road-salt source (all other concentrations zero, IC 0).
"""
import json
from pathlib import Path

import numpy as np
import flopy
from trcommon import MF6, YEAR, GPM, ims_gwf, ims_gwt, run_sim

HERE = Path(__file__).resolve().parent

LX, LY, D, B = 1500.0, 1000.0, 20.0, 20.0
H_W = 34.0
RIV_X, RIV_STAGE, RIV_BOT, RIV_COND = 1490.0, 30.0, 27.0, 60.0 * 20.0
C_BG, C_RIV = 25.0, 45.0
RCH_MM, C_RCH = 250.0, 5.0
LANDFILL = (300.0, 460.0, 600.0, 760.0)
LEACH_MM, C_LEACH = 120.0, 900.0
STRIP = (600.0, 640.0, 180.0, 1000.0)          # x0, x1, y0, y1 (highway drainage strip)
SALT_T_NACL_YR = 20.0
INFIL_FRAC = 0.6
CL_IN_NACL = 35.453 / 58.443
W1 = (900.0, 510.0, 300.0)
W2 = (1250.0, 310.0, 500.0)
POR = 0.25
AL, AT = 15.0, 1.5
T_KEY = 20.0


def salt_g_per_d(as_cl=True):
    f = CL_IN_NACL if as_cl else 1.0
    return SALT_T_NACL_YR * 1e6 * f * INFIL_FRAC / YEAR


def model(ws, dt, only_salt=False, riv_ssm=True, chd_ssm=True, salt_as_cl=True):
    ncol, nrow = int(LX / D), int(LY / D)
    xc = (np.arange(ncol) + 0.5) * D
    yc = LY - (np.arange(nrow) + 0.5) * D
    X, Y = np.meshgrid(xc, yc)
    k = np.full(X.shape, 30.0)
    k[(X > 700) & (X < 1100) & (Y > 650)] = 10.0
    k[(Y > 250) & (Y < 450) & (X > 800)] = 60.0
    nstp = int(round(T_KEY * YEAR / dt))
    sim = flopy.mf6.MFSimulation(sim_name="cl", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(T_KEY * YEAR, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_gwf(sim, gwf)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=D, delc=D, top=B, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=k, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    z = 0.0 if only_salt else 1.0
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, r, 0), H_W, z * C_BG) for r in range(nrow)],
                            auxiliary=["CONCENTRATION"], pname="CHD-W")
    cr = int(RIV_X // D)
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[((0, r, cr), RIV_STAGE, RIV_COND, RIV_BOT, z * C_RIV)
                                                     for r in range(nrow)], auxiliary=["CONCENTRATION"], pname="RIV-1")
    x0, x1, y0, y1 = LANDFILL
    rch = []
    for r in range(nrow):
        for c in range(1, ncol):
            if c == cr:
                continue
            if x0 < xc[c] < x1 and y0 < yc[r] < y1:
                rch.append(((0, r, c), LEACH_MM / 1000 / YEAR, z * C_LEACH))
            else:
                rch.append(((0, r, c), RCH_MM / 1000 / YEAR, z * C_RCH))
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch, auxiliary=["CONCENTRATION"], pname="RCH-1")
    wells = [((0, int((LY - y) // D), int(x // D)), -g * GPM) for x, y, g in (W1, W2)]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wells, pname="WEL-1")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_gwt(sim, gwt)
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=z * C_BG)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    sx0, sx1, sy0, sy1 = STRIP
    sc = [(r, c) for r in range(nrow) for c in range(ncol) if sx0 < xc[c] < sx1 and sy0 < yc[r] < sy1]
    per = salt_g_per_d(salt_as_cl) / len(sc)
    flopy.mf6.ModflowGwtsrc(gwt, stress_period_data=[((0, r, c), per) for r, c in sc], pname="SALT")
    src = [("RCH-1", "AUX", "CONCENTRATION")]
    if chd_ssm:
        src.append(("CHD-W", "AUX", "CONCENTRATION"))
    if riv_ssm:
        src.append(("RIV-1", "AUX", "CONCENTRATION"))
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run_sim(sim)
    c = gwt.output.concentration().get_data()
    q = np.array([-w[1] for w in wells])
    cw = np.array([c[w[0]] for w in wells])
    return q, cw


def run(ws, dt=10.0, blend="flow", **kw):
    ws = Path(ws)
    q, cw = model(ws / "total", dt, **kw)
    q, cs = model(ws / "salt_only", dt, only_salt=True, **kw)
    if blend == "flow":
        tot = float(np.dot(q, cw) / q.sum())
        salt = float(np.dot(q, cs) / q.sum())
    else:
        tot = float(cw.mean())
        salt = float(cs.mean())
    return {"wellfield_chloride_20yr_mg_per_L": tot, "road_salt_share_20yr_percent": 100.0 * salt / tot}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

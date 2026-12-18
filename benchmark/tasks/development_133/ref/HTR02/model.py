"""HTR02 reference: minimum interception-well rate (L/s) keeping 1,2-DCA at the property-line monitoring well
at or below 5 ug/L at all times during the 30 years after a 4-year tank leak starts.

Units: m, days, g/m3 (= mg/L). Kd = Koc x foc (mL/g = L/kg) -> m3/kg with bulk density in kg/m3.
Decay acts on dissolved and sorbed DCA. Leak = SRC mass loading (kg/yr -> g/d) for 4 years, then zero.
Bisection on the pumping rate; the criterion is the maximum over all saved times (every time step).
"""
import json
from pathlib import Path

import numpy as np
import flopy
from trcommon import MF6, YEAR, ims_gwf, ims_gwt, run_sim

HERE = Path(__file__).resolve().parent

LX, LY, D, B = 1000.0, 500.0, 10.0, 12.0
H_W, H_E = 25.0, 22.0
POR = 0.28
RHOB = 1850.0
KOC, FOC = 38.0, 0.004
THALF_YR = 3.0
LEAK = (200.0, 255.0)
LOAD_KG_YR = 3.0
T_LEAK = 4.0
T_END = 30.0
IW = (440.0, 245.0)
MW = (650.0, 255.0)
LIMIT = 0.005
AL, AT = 8.0, 0.8


def kfield(xc, yc):
    X, Y = np.meshgrid(xc, yc)
    k = np.full(X.shape, 18.0)
    k[(X > 300) & (X < 600) & (Y > 300)] = 6.0
    k[(X > 250) & (X < 750) & (Y > 200) & (Y < 300)] = 40.0
    k[(X > 500) & (X < 700) & (Y < 150)] = 8.0
    return k


def max_conc(ws, q_m3d, dt=15.0, kd=None, sorbed=True, load_g_d=None, metric="max"):
    ws = Path(ws)
    kd = KOC * FOC * 1e-3 if kd is None else kd
    load_g_d = LOAD_KG_YR * 1000.0 / YEAR if load_g_d is None else load_g_d
    lam = np.log(2) / (THALF_YR * YEAR)
    ncol, nrow = int(LX / D), int(LY / D)
    xc = (np.arange(ncol) + 0.5) * D
    yc = LY - (np.arange(nrow) + 0.5) * D
    sim = flopy.mf6.MFSimulation(sim_name="opt", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=2,
                          perioddata=[(T_LEAK * YEAR, int(round(T_LEAK * YEAR / dt)), 1.0),
                                      ((T_END - T_LEAK) * YEAR, int(round((T_END - T_LEAK) * YEAR / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_gwf(sim, gwf)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=D, delc=D, top=B, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=kfield(xc, yc), icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    chd = [((0, r, 0), H_W, 0.0) for r in range(nrow)] + [((0, r, ncol - 1), H_E, 0.0) for r in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    ri, ci = int((LY - IW[1]) // D), int(IW[0] // D)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, ri, ci), -q_m3d)], pname="WEL-1")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_gwt(sim, gwt)
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR, sorption="linear", bulk_density=RHOB, distcoef=kd,
                            first_order_decay=True, decay=lam, decay_sorbed=lam if sorbed else 0.0)
    rl, cl = int((LY - LEAK[1]) // D), int(LEAK[0] // D)
    flopy.mf6.ModflowGwtsrc(gwt, stress_period_data={0: [((0, rl, cl), load_g_d)], 1: []})
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run_sim(sim)
    rm, cm = int((LY - MW[1]) // D), int(MW[0] // D)
    ts = gwt.output.concentration().get_ts((0, rm, cm))
    return float(ts[:, 1].max() if metric == "max" else ts[-1, 1])


def run(ws, rtol=0.002, **kw):
    """Bisection for the minimum rate (L/s) with max conc <= LIMIT."""
    ws = Path(ws)
    to_m3d = 86.4
    lo, hi = 0.0, 1.0
    it = 0
    c0 = max_conc(ws / "q0", 0.0, **kw)
    hist = [(0.0, c0)]
    base = {"max_dca_mw_no_pumping_ug_per_L": 1000.0 * c0}
    if c0 <= LIMIT:
        return {"min_interception_rate_L_per_s": 0.0, **base}
    while True:
        c = max_conc(ws / f"hi{it}", hi * to_m3d, **kw)
        hist.append((hi, c))
        if c <= LIMIT:
            break
        lo, hi = hi, hi * 2
        it += 1
    k = 0
    while (hi - lo) / hi > rtol:
        mid = 0.5 * (lo + hi)
        c = max_conc(ws / f"bis{k % 2}", mid * to_m3d, **kw)
        hist.append((mid, c))
        if c <= LIMIT:
            hi = mid
        else:
            lo = mid
        k += 1
    (ws / "bisection_history.json").write_text(json.dumps(hist, indent=1))
    return {"min_interception_rate_L_per_s": 0.5 * (lo + hi), **base}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

"""HTR03 reference: two-well pump-and-treat of a PCE plume in a dual-domain aquifer with linear sorption in both
domains (IST). Outputs: time for the combined (flow-weighted) treatment influent to fall below 5 ug/L, and the
PCE mass extracted in the first 5 years.

Units: m, days, mg/L; bulk densities kg/m3, Kd m3/kg.
Conversion of aquifer-scale data to MF6 per-domain input (f_im = 0.40, f_m = 0.60):
  MST porosity = 0.15/0.60 = 0.25 ; IST porosity = (0.33-0.15)/0.40 = 0.45
  IST bulk density = 1450 (silt, per silt volume) ; MST bulk density = (1750 - 0.40*1450)/0.60 = 1950
  ZETAIM given directly per unit aquifer volume. Immobile water and both sorbed phases start in equilibrium.
"""
import json
from pathlib import Path

import numpy as np
import flopy
from trcommon import MF6, YEAR, GPM, ims_gwf, ims_gwt, run_sim, first_crossing

HERE = Path(__file__).resolve().parent

LX, LY, D, B = 500.0, 400.0, 10.0, 10.0
H_W, H_E = 20.0, 19.0
THETA_T, THETA_M, F_IM = 0.33, 0.15, 0.40
RHOB_ALL, RHOB_SILT = 1750.0, 1450.0
KD = 0.4e-3
ZETA = 2.0e-4          # 1/d
C0 = 0.8
PLUME = (200.0, 200.0, 110.0, 45.0)
EW1 = (200.0, 205.0, 20.0)
EW2 = (325.0, 195.0, 45.0)
AL, AT = 5.0, 0.5
THR = 0.005
TEND = 60.0


def run(ws, d=D, dt=15.0, por_m=None, por_im=None, rhob_m=None, rhob_im=None, cim_eq=True, blend="flow"):
    ws = Path(ws)
    por_m = THETA_M / (1 - F_IM) if por_m is None else por_m
    por_im = (THETA_T - THETA_M) / F_IM if por_im is None else por_im
    rhob_im = RHOB_SILT if rhob_im is None else rhob_im
    rhob_m = (RHOB_ALL - F_IM * RHOB_SILT) / (1 - F_IM) if rhob_m is None else rhob_m
    ncol, nrow = int(LX / d), int(LY / d)
    xc = (np.arange(ncol) + 0.5) * d
    yc = LY - (np.arange(nrow) + 0.5) * d
    X, Y = np.meshgrid(xc, yc)
    px, py, ax, ay = PLUME
    c0 = np.where(((X - px) / ax) ** 2 + ((Y - py) / ay) ** 2 <= 1.0, C0, 0.0)
    k = np.full(X.shape, 25.0)
    k[(X > 250) & (Y > 240)] = 8.0
    k[(X < 180) & (Y < 150)] = 50.0
    sim = flopy.mf6.MFSimulation(sim_name="pt2", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1,
                          perioddata=[(TEND * YEAR, int(round(TEND * YEAR / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_gwf(sim, gwf)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=B, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=k, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    chd = [((0, r, 0), H_W, 0.0) for r in range(nrow)] + [((0, r, ncol - 1), H_E, 0.0) for r in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    wells = []
    for x, y, gpm in (EW1, EW2):
        wells.append(((0, int((LY - y) // d), int(x // d)), -gpm * GPM))
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wells, pname="WEL-1")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_gwt(sim, gwt)
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=por_m, sorption="linear", bulk_density=rhob_m, distcoef=KD)
    flopy.mf6.ModflowGwtist(gwt, sorption="linear", porosity=por_im, volfrac=F_IM, zetaim=ZETA,
                            cim=c0 if cim_eq else 0.0, bulk_density=rhob_im, distcoef=KD)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run_sim(sim)
    ucn = gwt.output.concentration()
    tss = [ucn.get_ts(w[0]) for w in wells]
    times = tss[0][:, 0]
    qs = np.array([-w[1] for w in wells])
    cws = np.array([t[:, 1] for t in tss])
    if blend == "flow":
        cb = (qs[:, None] * cws).sum(0) / qs.sum()
    else:
        cb = cws.mean(0)
    t_thr = first_crossing(times, cb, THR, rising=False) / YEAR
    # mass extracted in first 5 years: integrate Q*C with end-of-step concentrations (implicit scheme)
    sel = times <= 5 * YEAR + 1e-6
    dts = np.diff(np.concatenate([[0.0], times]))
    mass_g = float(np.sum((qs[:, None] * cws)[:, sel] * dts[sel]))
    c2 = float(np.interp(2.0 * YEAR, times, cb))
    return {"time_influent_below_5ug_yr": t_thr, "influent_pce_2yr_ug_per_L": 1000.0 * c2,
            "pce_mass_removed_5yr_kg": mass_g / 1000.0}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

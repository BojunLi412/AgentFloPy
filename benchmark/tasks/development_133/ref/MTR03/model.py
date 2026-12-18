"""MTR03 reference: pump-and-treat of a TCE plume in a dual-porosity aquifer (sand + silt lenses), IST package.

Units: m, days, mg/L.
Porosities supplied per aquifer volume are converted to the MF6 per-domain basis:
  f_im = 0.40, theta_m = 0.12, theta_im = 0.30 - 0.12 = 0.18
  MST porosity = theta_m / (1 - f_im) = 0.20 ; IST porosity = theta_im / f_im = 0.45 ; IST volfrac = 0.40
Mass transfer: dCim/dt = alpha (C - Cim) per unit immobile water  ->  zeta = alpha * theta_im.
The immobile water starts in equilibrium with the mobile plume (CIM = initial C).
"""
import json
from pathlib import Path

import numpy as np
import flopy
from trcommon import MF6, YEAR, GPM, ims_gwf, ims_gwt, run_sim, first_crossing

HERE = Path(__file__).resolve().parent

LX, LY = 600.0, 400.0
B = 12.0
H_W, H_E = 40.0, 38.8
THETA_T, THETA_M, F_IM = 0.30, 0.12, 0.40
ALPHA_YR = 0.8
C_PLUME = 1.2
PLUME = (250.0, 200.0, 120.0, 50.0)      # xc, yc, semi-axis x, semi-axis y
WELL = (300.0, 200.0)
Q_GPM = 60.0
AL, AT = 6.0, 0.6
MCL = 0.005
TEND = 40.0


def kfield(xc, yc):
    X, Y = np.meshgrid(xc, yc)
    k = np.full(X.shape, 20.0)
    k[(Y > 240.0) & (X > 150.0)] = 6.0          # finer-grained northern facies
    k[(X > 380.0) & (X < 460.0) & (Y < 150.0)] = 45.0
    return k


def run(ws, d=10.0, dt=10.0, tsmult=1.0, por_m=None, por_im=None, zeta=None, cim_eq=True):
    ws = Path(ws)
    theta_im = THETA_T - THETA_M
    por_m = THETA_M / (1 - F_IM) if por_m is None else por_m
    por_im = theta_im / F_IM if por_im is None else por_im
    zeta = ALPHA_YR / YEAR * theta_im if zeta is None else zeta
    ncol, nrow = int(LX / d), int(LY / d)
    xc = (np.arange(ncol) + 0.5) * d
    yc = LY - (np.arange(nrow) + 0.5) * d
    X, Y = np.meshgrid(xc, yc)
    px, py, ax, ay = PLUME
    c0 = np.where(((X - px) / ax) ** 2 + ((Y - py) / ay) ** 2 <= 1.0, C_PLUME, 0.0)
    if tsmult == 1.0:
        nstp = int(round(TEND * YEAR / dt))
    else:
        nstp = int(np.ceil(np.log(1 + TEND * YEAR * (tsmult - 1) / dt) / np.log(tsmult)))
    sim = flopy.mf6.MFSimulation(sim_name="pt", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TEND * YEAR, nstp, tsmult)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_gwf(sim, gwf)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=B, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=kfield(xc, yc), icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    chd = [((0, r, 0), H_W, 0.0) for r in range(nrow)] + [((0, r, ncol - 1), H_E, 0.0) for r in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    rw, cw = int((LY - WELL[1]) // d), int(WELL[0] // d)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, rw, cw), -Q_GPM * GPM)], pname="WEL-1")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_gwt(sim, gwt)
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=por_m)
    flopy.mf6.ModflowGwtist(gwt, porosity=por_im, volfrac=F_IM, zetaim=zeta, cim=c0 if cim_eq else 0.0)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run_sim(sim)
    ucn = gwt.output.concentration()
    ts = ucn.get_ts((0, rw, cw))
    times, cwell = ts[:, 0], ts[:, 1]
    return {"time_to_mcl_5ug_yr": first_crossing(times, cwell, MCL, rising=False) / YEAR,
            "tce_pumped_3yr_ug_per_L": 1000.0 * float(np.interp(3.0 * YEAR, times, cwell))}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

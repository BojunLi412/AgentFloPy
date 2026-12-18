"""MTR05 reference: steady ammonium -> nitrate chain downgradient of a leaking wastewater lagoon.

Units: m, days, mg/L. Ammonium is carried as mg/L NH4+, nitrate as mg/L NO3-.
Nitrification acts on dissolved NH4+ only (sorbed NH4+ is not nitrified): MST decay = lam_nh4, decay_sorbed = 0.
Each mole of NH4+ nitrified gives one mole of NO3-: mass yield 62.004/18.038.
Steady-state chain solved sequentially: (1) GWF + GWT(NH4) to steady state; (2) GWT(NO3) with an SRC mass
source in every cell equal to yield * lam_nh4 * theta * C_nh4 * cell volume.
"""
import json
from pathlib import Path

import numpy as np
import flopy
from trcommon import MF6, YEAR, GPM, ims_gwf, ims_gwt, run_sim

HERE = Path(__file__).resolve().parent

LX, LY, B = 800.0, 400.0, 10.0
H_W, H_E = 20.0, 18.4
POR = 0.30
RHOB = 1700.0
KD_NH4 = 1.5e-3            # 1.5 L/kg -> m3/kg
THALF_NH4_D = 300.0
THALF_NO3_YR = 2.0
LAGOON = (100.0, 160.0, 180.0, 220.0)    # x0, x1, y0, y1
Q_LAGOON = 150.0
C_NH4 = 40.0
MW_NH4, MW_NO3 = 18.038, 62.004
WELL = (400.0, 205.0, 20.0)              # x, y, gpm
AL, AT = 10.0, 1.0
TSTEADY = 150.0 * YEAR


def kfield(xc, yc):
    X, Y = np.meshgrid(xc, yc)
    k = np.full(X.shape, 18.0)
    k[(X > 200.0) & (X < 330.0) & (Y > 230.0)] = 4.0
    k[(X > 250.0) & (X < 600.0) & (Y > 150.0) & (Y < 230.0)] = 35.0
    return k


def build(ws, species, d, src=None, lam=0.0, lam_sorbed=0.0, kd=0.0, nstp=60, scheme="TVD"):
    ncol, nrow = int(LX / d), int(LY / d)
    xc = (np.arange(ncol) + 0.5) * d
    yc = LY - (np.arange(nrow) + 0.5) * d
    sim = flopy.mf6.MFSimulation(sim_name=species, sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TSTEADY, nstp, 1.1)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_gwf(sim, gwf)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=B, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=kfield(xc, yc), icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    chd = [((0, r, 0), H_W, 0.0) for r in range(nrow)] + [((0, r, ncol - 1), H_E, 0.0) for r in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    x0, x1, y0, y1 = LAGOON
    cells = [(r, c) for r in range(nrow) for c in range(ncol) if x0 < xc[c] < x1 and y0 < yc[r] < y1]
    rate = Q_LAGOON / (len(cells) * d * d)
    cl = C_NH4 if species == "nh4" else 0.0
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[((0, r, c), rate, cl) for r, c in cells],
                            auxiliary=["CONCENTRATION"], pname="LAGOON")
    rw, cw = int((LY - WELL[1]) // d), int(WELL[0] // d)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, rw, cw), -WELL[2] * GPM)], pname="WEL-1")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_gwt(sim, gwt)
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, diffc=0.0)
    if kd > 0:
        flopy.mf6.ModflowGwtmst(gwt, porosity=POR, sorption="linear", bulk_density=RHOB, distcoef=kd,
                                first_order_decay=True, decay=lam, decay_sorbed=lam_sorbed)
    else:
        flopy.mf6.ModflowGwtmst(gwt, porosity=POR, first_order_decay=True, decay=lam)
    if src is not None:
        spd = [((0, r, c), float(src[r, c])) for r in range(nrow) for c in range(ncol) if src[r, c] > 0]
        flopy.mf6.ModflowGwtsrc(gwt, stress_period_data=spd, pname="SRC-NIT")
    flopy.mf6.ModflowGwtssm(gwt, sources=[("LAGOON", "AUX", "CONCENTRATION"), ("CHD-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run_sim(sim)
    return gwt.output.concentration().get_data()[0], (rw, cw)


def run(ws, d=10.0, nstp=80, yield_=None, nh4_sorbed_decay=False, lam_nh4=None, lam_no3=None):
    ws = Path(ws)
    yield_ = MW_NO3 / MW_NH4 if yield_ is None else yield_
    lam_nh4 = np.log(2) / THALF_NH4_D if lam_nh4 is None else lam_nh4
    lam_no3 = np.log(2) / (THALF_NO3_YR * YEAR) if lam_no3 is None else lam_no3
    c_nh4, (rw, cw) = build(ws / "nh4", "nh4", d, lam=lam_nh4, lam_sorbed=lam_nh4 if nh4_sorbed_decay else 0.0,
                            kd=KD_NH4, nstp=nstp)
    vol = d * d * B
    rate = lam_nh4 * POR * c_nh4 * vol
    if nh4_sorbed_decay:
        rate = rate + lam_nh4 * RHOB * KD_NH4 * c_nh4 * vol
    src = yield_ * rate
    c_no3, _ = build(ws / "no3", "no3", d, src=src, lam=lam_no3, nstp=nstp)
    return {"nh4_well_steady_mg_per_L": float(c_nh4[rw, cw]), "no3_well_steady_mg_per_L": float(c_no3[rw, cw])}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

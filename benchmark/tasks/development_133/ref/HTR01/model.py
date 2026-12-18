"""HTR01 reference: steady PCE -> TCE -> cis-DCE reductive dechlorination chain in a two-layer aquifer,
flow-weighted cis-DCE in a two-screen supply well and TCE mass discharge to a creek.

Units: m, days, mg/L (= g/m3); bulk density kg/m3 with Kd in m3/kg.
Every species decays in both the dissolved and the sorbed phase (MST decay = decay_sorbed = k).
The daughter source in each cell is  yield * k_parent * (theta + rhob*Kd_parent) * C_parent * V  (g/d), with
molar-mass yields 131.39/165.83 (PCE->TCE) and 96.94/131.39 (TCE->DCE).
Steady chain solved sequentially (each species run to steady state with the same steady flow field).
"""
import json
from pathlib import Path

import numpy as np
import flopy
from trcommon import MF6, YEAR, GPM, ims_gwf, ims_gwt, run_sim

HERE = Path(__file__).resolve().parent

LX, LY, D = 900.0, 600.0, 15.0
TOP, MID, BOT = 25.0, 15.0, 0.0
H_WEST = 30.0
CREEK_X, CREEK_STAGE, CREEK_BOT, CREEK_COND = 802.5, 26.0, 24.0, 40.0 * 15.0   # m2/d per cell (40 m2/d per m)
POR = 0.30
RHOB = 1750.0
MW = {"pce": 165.83, "tce": 131.39, "dce": 96.94}
KD = {"pce": 0.60e-3, "tce": 0.25e-3, "dce": 0.10e-3}       # m3/kg
LEAK = (200.0, 290.0, 6.0, 150.0)          # x, y, m3/d, mg/L PCE (layer 1)
WELL = (500.0, 380.0, 150.0, 0.35)         # x, y, gpm total, fraction from layer 1
AL, ATH, ATV = 10.0, 1.0, 0.05
TSTEADY = 200.0 * YEAR


def rates(units_ok=True):
    k_pce = 6.0e-4                                      # 1/d (given as a rate constant)
    k_tce = np.log(2) / (4.0 * YEAR)                    # half-life 4 yr
    k_dce = np.log(2) / (30.0 * 30.4375)                # half-life 30 months
    if not units_ok:  # trap: half-lives used directly as rate constants (in their stated units, then per day)
        k_tce = 1.0 / (4.0 * YEAR)
        k_dce = 1.0 / (30.0 * 30.4375)
    return {"pce": k_pce, "tce": k_tce, "dce": k_dce}


def kfield(xc, yc):
    X, Y = np.meshgrid(xc, yc)
    k1 = np.full(X.shape, 12.0)
    k1[(X > 450) & (X < 800) & (Y > 380)] = 3.0
    k2 = np.full(X.shape, 30.0)
    k2[(X > 350) & (X < 900) & (Y > 230) & (Y < 360)] = 60.0
    return np.array([k1, k2])


def species_run(ws, sp, k, src=None, sorbed=True, nstp=60, ath2=ATV):
    ncol, nrow = int(LX / D), int(LY / D)
    xc = (np.arange(ncol) + 0.5) * D
    yc = LY - (np.arange(nrow) + 0.5) * D
    sim = flopy.mf6.MFSimulation(sim_name=sp, sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TSTEADY, nstp, 1.12)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_gwf(sim, gwf)
    dis = dict(nlay=2, nrow=nrow, ncol=ncol, delr=D, delc=D, top=TOP, botm=[MID, BOT])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    kh = kfield(xc, yc)
    flopy.mf6.ModflowGwfnpf(gwf, k=kh, k33=kh * 0.1, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_WEST)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((l, r, 0), H_WEST, 0.0) for l in range(2) for r in range(nrow)],
                            auxiliary=["CONCENTRATION"], pname="CHD-W")
    cc = int(CREEK_X // D)
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[((0, r, cc), CREEK_STAGE, CREEK_COND, CREEK_BOT, 0.0)
                                                     for r in range(nrow)], auxiliary=["CONCENTRATION"], pname="CREEK")
    rl, cl = int((LY - LEAK[1]) // D), int(LEAK[0] // D)
    rw, cw = int((LY - WELL[1]) // D), int(WELL[0] // D)
    q = WELL[2] * GPM
    wel = [((0, rl, cl), LEAK[2], LEAK[3] if sp == "pce" else 0.0),
           ((0, rw, cw), -q * WELL[3], 0.0), ((1, rw, cw), -q * (1 - WELL[3]), 0.0)]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, auxiliary=["CONCENTRATION"], pname="WEL-1")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_gwt(sim, gwt)
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, alv=AL, ath1=ATH, ath2=ath2, atv=ATH, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR, sorption="linear", bulk_density=RHOB, distcoef=KD[sp],
                            first_order_decay=True, decay=k, decay_sorbed=k if sorbed else 0.0)
    if src is not None:
        spd = [((l, r, c), float(src[l, r, c])) for l in range(2) for r in range(nrow) for c in range(ncol)
               if src[l, r, c] > 1e-12]
        flopy.mf6.ModflowGwtsrc(gwt, stress_period_data=spd, pname="SRC-CHAIN")
    flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL-1", "AUX", "CONCENTRATION"), ("CHD-W", "AUX", "CONCENTRATION"),
                                          ("CREEK", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run_sim(sim)
    c = gwt.output.concentration().get_data()
    creek = gwt.output.budget().get_data(text="RIV")[-1]["q"].sum() if False else None
    cb = flopy.utils.CellBudgetFile(Path(ws) / "gwt.cbc")
    rec = [n.decode().strip() for n in cb.get_unique_record_names()]
    ssm = cb.get_data(text="SSM")[-1] if "SSM" in rec else None
    return c, (rw, cw), ssm


def creek_mass(ws):
    """Mass rate (g/d) leaving the aquifer to the creek, from the GWT listing budget (SSM_CREEK OUT)."""
    txt = (Path(ws) / "gwt.lst").read_text().split("MASS BUDGET FOR ENTIRE MODEL")[-1]
    lines = [ln for ln in txt.splitlines() if "SSM_CREEK" in ln]
    if len(lines) >= 2:
        return float(lines[1].split()[-2])   # second occurrence = OUT section, rate column
    raise RuntimeError("creek budget not found")


def run(ws, nstp=60, yields=True, sorbed=True, units_ok=True, blend="flow", ath2=ATV):
    ws = Path(ws)
    k = rates(units_ok)
    vol = np.array([D * D * (TOP - MID), D * D * (MID - BOT)])[:, None, None]
    y1 = MW["tce"] / MW["pce"] if yields else 1.0
    y2 = MW["dce"] / MW["tce"] if yields else 1.0
    c_p, (rw, cw), _ = species_run(ws / "pce", "pce", k["pce"], sorbed=sorbed, nstp=nstp, ath2=ath2)
    cap = POR + (RHOB * KD["pce"] if sorbed else 0.0)
    src_t = y1 * k["pce"] * cap * np.maximum(c_p, 0.0) * vol
    c_t, _, _ = species_run(ws / "tce", "tce", k["tce"], src=src_t, sorbed=sorbed, nstp=nstp, ath2=ath2)
    cap = POR + (RHOB * KD["tce"] if sorbed else 0.0)
    src_d = y2 * k["tce"] * cap * np.maximum(c_t, 0.0) * vol
    c_d, _, _ = species_run(ws / "dce", "dce", k["dce"], src=src_d, sorbed=sorbed, nstp=nstp, ath2=ath2)
    f1 = WELL[3]
    if blend == "flow":
        dce_w = f1 * c_d[0, rw, cw] + (1 - f1) * c_d[1, rw, cw]
    else:
        dce_w = 0.5 * (c_d[0, rw, cw] + c_d[1, rw, cw])
    tce_creek = creek_mass(ws / "tce") * YEAR / 1000.0      # kg/yr
    return {"cis_dce_supply_well_ug_per_L": 1000.0 * float(dce_w), "tce_to_creek_kg_per_yr": float(tce_creek)}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

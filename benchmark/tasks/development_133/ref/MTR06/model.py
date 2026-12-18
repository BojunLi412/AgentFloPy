"""MTR06 reference: steady-state mean groundwater age of water pumped from a confined aquifer under a leaky
aquitard. Age is simulated as a GWT "concentration" with zero-order production of 1 day/day (MST zero-order
decay = -1) in a model whose time unit is days; answers converted to years.

Boundary ages (SSM concentrations, in days): recharge enters with the unsaturated-zone delay of 4 yr;
regional inflow across the western boundary of the deep aquifer is 60 yr old.
"""
import json
from pathlib import Path

import numpy as np
import flopy
from trcommon import MF6, YEAR, GPM, ims_gwf, ims_gwt, run_sim

HERE = Path(__file__).resolve().parent

LX, LY = 2000.0, 1000.0
TOPS = [60.0, 45.0, 40.0, 20.0]       # top, bottom of L1, L2, L3
KH = [20.0, 0.05, 35.0]
KV = [2.0, 0.002, 3.5]
POR = [0.30, 0.45, 0.25]
H_WEST_DEEP = 52.0
H_EAST = 50.0
RCH_MM = 300.0
AGE_RCH_YR = 4.0
AGE_WEST_YR = 60.0
WELL = (1300.0, 500.0, 500.0)          # x, y, gpm (deep aquifer, layer 3)
OBS = (700.0, 500.0)                   # shallow observation well, layer 1
AL, AT, ATV = 20.0, 2.0, 0.2
TTOT = 3000.0 * YEAR


def run(ws, d=25.0, nstp=300, tsmult=1.0, west_ssm=True, age_west=None, age_rch=None, scheme="TVD", ath2=ATV):
    ws = Path(ws)
    age_west = AGE_WEST_YR * YEAR if age_west is None else age_west
    age_rch = AGE_RCH_YR * YEAR if age_rch is None else age_rch
    ncol, nrow = int(LX / d), int(LY / d)
    nlay = 3
    sim = flopy.mf6.MFSimulation(sim_name="age", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TTOT, nstp, tsmult)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_gwf(sim, gwf)
    dis = dict(nlay=nlay, nrow=nrow, ncol=ncol, delr=d, delc=d, top=TOPS[0], botm=TOPS[1:])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    kh = np.array(KH)[:, None, None] * np.ones((nlay, nrow, ncol))
    kv = np.array(KV)[:, None, None] * np.ones((nlay, nrow, ncol))
    flopy.mf6.ModflowGwfnpf(gwf, k=kh, k33=kv, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_EAST)
    chd = [((2, r, 0), H_WEST_DEEP, age_west) for r in range(nrow)]
    chd += [((k, r, ncol - 1), H_EAST, 0.0) for k in (0, 2) for r in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    rch = [((0, r, c), RCH_MM / 1000 / YEAR, age_rch) for r in range(nrow) for c in range(ncol - 1)]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch, auxiliary=["CONCENTRATION"], pname="RCH-1")
    rw, cw = int((LY - WELL[1]) // d), int(WELL[0] // d)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((2, rw, cw), -WELL[2] * GPM)], pname="WEL-1")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", head_filerecord="gwf.hds",
                           saverecord=[("BUDGET", "LAST"), ("HEAD", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_gwt(sim, gwt)
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, alv=AL, ath1=AT, ath2=ath2, atv=AT, diffc=0.0)
    por = np.array(POR)[:, None, None] * np.ones((nlay, nrow, ncol))
    flopy.mf6.ModflowGwtmst(gwt, porosity=por, zero_order_decay=True, decay=-1.0)
    src = [("RCH-1", "AUX", "CONCENTRATION")]
    if west_ssm:
        src.append(("CHD-1", "AUX", "CONCENTRATION"))
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    run_sim(sim)
    c = gwt.output.concentration().get_data()
    ro, co = int((LY - OBS[1]) // d), int(OBS[0] // d)
    return {"age_supply_well_yr": float(c[2, rw, cw] / YEAR), "age_shallow_obs_yr": float(c[0, ro, co] / YEAR)}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

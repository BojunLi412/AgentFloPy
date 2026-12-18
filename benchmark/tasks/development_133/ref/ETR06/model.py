"""ETR06 reference: long-term nitrate-N in a supply well fed by regional inflow across a constant-head boundary
and by recharge carrying nitrate. Units: m, days, mg/L."""
import json
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

LX, LY, D = 1500.0, 800.0, 20.0
B, K, POR = 30.0, 15.0, 0.25
HWEST = 50.0
C_WEST = 4.0
RCH_MM_YR = 250.0
C_RCH = 18.0
Q_GPM = 300.0
GPM = 3.785411784e-3 * 1440.0     # m3/d per gpm
XW, YW = 1000.0, 400.0


def run(ws, rch_ssm=True, years=300.0, nstp=150):
    ws = Path(ws)
    ncol, nrow = int(LX / D), int(LY / D)
    sim = flopy.mf6.MFSimulation(sim_name="mix", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(years * 365.25, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="MODERATE", inner_maximum=500, outer_maximum=100,
                               inner_dvclose=1e-8, outer_dvclose=1e-7, rcloserecord=[1e-4, "STRICT"])
    sim.register_ims_package(ims, [gwf.name])
    dis_kw = dict(nlay=1, nrow=nrow, ncol=ncol, delr=D, delc=D, top=B, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis_kw)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=HWEST)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, r, 0), HWEST, C_WEST) for r in range(nrow)],
                            auxiliary=["CONCENTRATION"], pname="CHD-1")
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH_MM_YR / 1000.0 / 365.25, auxiliary=["CONCENTRATION"],
                             aux={0: [C_RCH]}, pname="RCH-1")
    rw, cw = int((LY - YW) // D), int(XW // D)
    qw = Q_GPM * GPM
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, rw, cw), -qw)], pname="WEL-1")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", head_filerecord="gwf.hds",
                           saverecord=[("BUDGET", "LAST"), ("HEAD", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", complexity="MODERATE", linear_acceleration="BICGSTAB",
                                inner_maximum=1000, outer_maximum=50, inner_dvclose=1e-8, outer_dvclose=1e-7, preconditioner_levels=4, preconditioner_drop_tolerance=1e-5, rcloserecord=[1e-5, "STRICT"])
    sim.register_ims_package(imst, [gwt.name])
    flopy.mf6.ModflowGwtdis(gwt, **dis_kw)
    flopy.mf6.ModflowGwtic(gwt, strt=C_WEST)
    flopy.mf6.ModflowGwtadv(gwt, scheme="UPSTREAM")
    flopy.mf6.ModflowGwtdsp(gwt, alh=10.0, ath1=1.0, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    src = [("CHD-1", "AUX", "CONCENTRATION")]
    if rch_ssm:
        src.append(("RCH-1", "AUX", "CONCENTRATION"))
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    c = gwt.output.concentration().get_data()[0]
    chdq = gwf.output.budget().get_data(text="CHD", totim=years * 365.25)[0]["q"]
    return {"no3n_well_longterm_mg_per_L": float(c[rw, cw])}, chdq, qw


if __name__ == "__main__":
    ans, _, _ = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

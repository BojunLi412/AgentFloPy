"""ETR03 reference: long-term (steady) benzene concentration at a well downgradient of a refinery
boundary, linear sorption and first-order biodegradation acting on dissolved AND sorbed benzene.

Units: m, days, mg/L; bulk density kg/m3 with Kd in m3/kg.
"""
import json
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

LSTRIP = 600.0
B = 12.0
K = 45.0
GRAD = 0.002
POR = 0.30
ALPHA = 8.0
C0 = 5.0
KD = 0.25e-3        # 0.25 L/kg -> m3/kg
RHOB = 1600.0       # 1.6 g/cm3
THALF_YR = 2.0
XWELL = 150.0


def run(ws, dx=2.0, ttot=20000.0, nstp=400, sorbed_decay=True, lam=None):
    ws = Path(ws)
    if lam is None:
        lam = np.log(2) / (THALF_YR * 365.25)
    ncol = int(round(LSTRIP / dx)) + 1
    h0 = 30.0
    h1 = h0 - GRAD * LSTRIP
    sim = flopy.mf6.MFSimulation(sim_name="benz", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(ttot, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="SIMPLE", inner_dvclose=1e-10, outer_dvclose=1e-9)
    sim.register_ims_package(ims, [gwf.name])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=B, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=h0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), h0, C0), ((0, 0, ncol - 1), h1, 0.0)],
                            auxiliary=["CONCENTRATION"], pname="CHD-1")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", complexity="SIMPLE", linear_acceleration="BICGSTAB",
                                inner_dvclose=1e-10, outer_dvclose=1e-9)
    sim.register_ims_package(imst, [gwt.name])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=B, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=ALPHA, ath1=0.8, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR, sorption="linear", bulk_density=RHOB, distcoef=KD,
                            first_order_decay=True, decay=lam, decay_sorbed=lam if sorbed_decay else 0.0)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    c = gwt.output.concentration().get_data()[0, 0, :]
    xc = np.arange(ncol) * dx
    return {"benzene_well_steady_mg_per_L": float(np.interp(XWELL, xc, c))}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

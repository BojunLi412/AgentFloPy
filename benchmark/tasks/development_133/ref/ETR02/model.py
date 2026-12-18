"""ETR02 reference: atrazine from an irrigation canal through a 1-D confined sand strip with linear sorption.

Units: m, days, ug/L (any consistent mass unit; Kd and bulk density must be consistent: m3/kg and kg/m3).
"""
import json
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

LSTRIP = 300.0     # m between canal and ditch (cell centres)
B = 10.0           # m thickness
K = 25.0           # m/d
H_CANAL, H_DITCH = 20.0, 19.4
POR = 0.30
ALPHA = 4.0
C0 = 20.0          # ug/L
KOC = 100.0        # mL/g = L/kg
FOC = 0.002
RHOB = 1650.0      # kg/m3
XWELL = 40.0
TOUT = 540.0


def run(ws, dx=1.0, dt=2.0, kd_m3_per_kg=None):
    ws = Path(ws)
    if kd_m3_per_kg is None:
        kd_m3_per_kg = KOC * FOC * 1e-3   # 0.2 mL/g = 2e-4 m3/kg
    ncol = int(round(LSTRIP / dx)) + 1
    sim = flopy.mf6.MFSimulation(sim_name="strip", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TOUT, int(round(TOUT / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="SIMPLE", inner_dvclose=1e-10, outer_dvclose=1e-9)
    sim.register_ims_package(ims, [gwf.name])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=B, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_CANAL)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), H_CANAL, C0), ((0, 0, ncol - 1), H_DITCH, 0.0)],
                            auxiliary=["CONCENTRATION"], pname="CHD-1")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", complexity="SIMPLE", linear_acceleration="BICGSTAB",
                                inner_dvclose=1e-10, outer_dvclose=1e-9)
    sim.register_ims_package(imst, [gwt.name])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=B, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=ALPHA, ath1=0.4, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR, sorption="linear", bulk_density=RHOB, distcoef=kd_m3_per_kg)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    c = gwt.output.concentration().get_data()[0, 0, :]
    xc = np.arange(ncol) * dx
    return {"atrazine_well_540d_ug_per_L": float(np.interp(XWELL, xc, c))}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

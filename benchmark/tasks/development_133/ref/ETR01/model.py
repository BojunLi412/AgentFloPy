"""ETR01 reference: bromide breakthrough at a sampling port of a laboratory column.

Units: cm, minutes, mg/L. Feed solution enters through a pump (flux-type / Cauchy inlet), so the
inlet is a WEL injection with an SSM concentration, not a fixed concentration.
"""
import json
import sys
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

L = 30.0            # cm
DIAM = 5.0          # cm
QPUMP = 2.0         # mL/min = cm3/min
POR = 0.38
ALPHA = 1.0         # cm
C0 = 100.0          # mg/L
XPORT = 4.0         # cm from inlet face
TOUT = 15.0         # min


def run(ws, dx=0.1, dt=0.05, inlet="flux", scheme="TVD"):
    ws = Path(ws)
    ncol = int(round(L / dx))
    area = np.pi * DIAM**2 / 4.0
    side = np.sqrt(area)
    sim = flopy.mf6.MFSimulation(sim_name="col", sim_ws=str(ws), exe_name=MF6)
    nstp = int(round(TOUT / dt))
    flopy.mf6.ModflowTdis(sim, time_units="minutes", nper=1, perioddata=[(TOUT, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="SIMPLE", inner_dvclose=1e-10, outer_dvclose=1e-9)
    sim.register_ims_package(ims, [gwf.name])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=ncol, delr=dx, delc=side, top=side, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, 0, 0), QPUMP, C0)], auxiliary=["CONCENTRATION"], pname="WEL-1")
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, ncol - 1), 10.0)], pname="CHD-1")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", complexity="SIMPLE", linear_acceleration="BICGSTAB",
                                inner_dvclose=1e-10, outer_dvclose=1e-9)
    sim.register_ims_package(imst, [gwt.name])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=ncol, delr=dx, delc=side, top=side, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=ALPHA, ath1=ALPHA * 0.1, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    if inlet == "flux":
        flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL-1", "AUX", "CONCENTRATION")])
    else:  # trap: fixed concentration in the inlet cell
        flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL-1", "AUX", "CONCENTRATION")])
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[((0, 0, 0), C0)])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    c = gwt.output.concentration().get_data()[0, 0, :]
    xc = (np.arange(ncol) + 0.5) * dx
    cport = float(np.interp(XPORT, xc, c))
    return {"conc_port_15min_mg_per_L": cport}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

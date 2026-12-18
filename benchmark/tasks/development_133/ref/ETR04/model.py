"""ETR04 reference: 20-day chloride pulse from a leaking brine-ditch, peak concentration and time of peak at
a well 50 m downgradient (1-D, third-type inlet through the constant-head ditch cell).

Units: m, days, mg/L.
"""
import json
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

LSTRIP = 400.0
B = 6.0
K = 60.0
GRAD = 0.0025
POR = 0.30
ALPHA = 2.0
C0 = 800.0
TPULSE = 20.0
TEND = 250.0
XWELL = 50.0


def run(ws, dx=0.5, steps_per_day=10, nstp=None):
    ws = Path(ws)
    ncol = int(round(LSTRIP / dx)) + 1
    h0 = 25.0
    h1 = h0 - GRAD * LSTRIP
    if nstp is None:
        nstp = (int(TPULSE * steps_per_day), int((TEND - TPULSE) * steps_per_day))
    sim = flopy.mf6.MFSimulation(sim_name="pulse", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=2,
                          perioddata=[(TPULSE, nstp[0], 1.0), (TEND - TPULSE, nstp[1], 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="SIMPLE", inner_dvclose=1e-10, outer_dvclose=1e-9)
    sim.register_ims_package(ims, [gwf.name])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=B, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=h0)
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONCENTRATION"], pname="CHD-1",
                            stress_period_data={0: [((0, 0, 0), h0, C0), ((0, 0, ncol - 1), h1, 0.0)],
                                                1: [((0, 0, 0), h0, 0.0), ((0, 0, ncol - 1), h1, 0.0)]})
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", complexity="SIMPLE", linear_acceleration="BICGSTAB",
                                inner_dvclose=1e-10, outer_dvclose=1e-9)
    sim.register_ims_package(imst, [gwt.name])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=B, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=ALPHA, ath1=0.2, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    ucn = gwt.output.concentration()
    times = np.array(ucn.get_times())
    xc = np.arange(ncol) * dx
    cw = np.array([np.interp(XWELL, xc, ucn.get_data(totim=t)[0, 0, :]) for t in times])
    i = int(np.argmax(cw))
    return {"peak_conc_mg_per_L": float(cw[i]), "time_of_peak_d": float(times[i])}, times, cw


if __name__ == "__main__":
    ans, _, _ = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

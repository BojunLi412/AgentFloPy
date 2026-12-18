"""ETR05 reference: steady nitrate plume from a septic drain field treated as a continuous point mass source
in uniform 2-D flow (plan view). Loading given as kg N / yr; answers in mg/L as NO3.

Units: m, days, g/m3 (= mg/L).
"""
import json
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

K = 20.0
GRAD = 0.0025
POR = 0.25
B = 8.0
AL, AT = 10.0, 1.0
LOAD_KGN_YR = 1.2
N_TO_NO3 = 62.0049 / 14.0067
WELLS = {"no3_wellA_mg_per_L": (150.0, 0.0), "no3_wellB_mg_per_L": (100.0, 10.0)}
X0, X1, Y0, Y1 = -100.0, 400.0, -150.0, 150.0


def load_g_per_d(as_no3=True):
    g = LOAD_KGN_YR * 1000.0 / 365.25
    return g * N_TO_NO3 if as_no3 else g


def run(ws, d=2.0, ttot=8000.0, nstp=80, as_no3=True):
    ws = Path(ws)
    ncol = int(round((X1 - X0) / d)) + 1
    nrow = int(round((Y1 - Y0) / d)) + 1
    xc = X0 + np.arange(ncol) * d
    yc = Y1 - np.arange(nrow) * d          # row 0 at north
    h0 = 50.0
    sim = flopy.mf6.MFSimulation(sim_name="septic", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(ttot, nstp, 1.05)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="MODERATE", inner_maximum=500, outer_maximum=100, inner_dvclose=1e-8, outer_dvclose=1e-7, rcloserecord=[1e-4, "STRICT"])
    sim.register_ims_package(ims, [gwf.name])
    dis_kw = dict(nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=B, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis_kw)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=h0)
    chd = []
    for r in range(nrow):
        chd.append(((0, r, 0), h0, 0.0))
        chd.append(((0, r, ncol - 1), h0 - GRAD * (ncol - 1) * d, 0.0))
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="CHD-1")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", complexity="SIMPLE", linear_acceleration="BICGSTAB",
                                inner_maximum=500, outer_maximum=50, inner_dvclose=1e-9, outer_dvclose=1e-8)
    sim.register_ims_package(imst, [gwt.name])
    flopy.mf6.ModflowGwtdis(gwt, **dis_kw)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    isrc = int(round((0.0 - X0) / d))
    jsrc = int(round((Y1 - 0.0) / d))
    flopy.mf6.ModflowGwtsrc(gwt, stress_period_data=[((0, jsrc, isrc), load_g_per_d(as_no3))])
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    c = gwt.output.concentration().get_data()[0]
    from scipy.interpolate import RegularGridInterpolator
    f = RegularGridInterpolator((yc[::-1], xc), c[::-1, :])
    return {k: float(f((y, x))) for k, (x, y) in WELLS.items()}


if __name__ == "__main__":
    ans = run(HERE / "sim")
    (HERE / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)

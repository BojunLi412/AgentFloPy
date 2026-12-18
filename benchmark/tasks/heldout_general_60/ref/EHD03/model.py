"""EHD03 reference: steady temperature profile in a 300-m column with uniform upward groundwater
discharge (Bredehoeft & Papadopulos 1965), GWF + GWE.

Units: m, days, J, degC.  Steady state reached with one very long backward-Euler step.
Cells: 0.5-m-thick; the surface boundary cell and base boundary cell are thin (0.01 m) so that the
fixed temperatures act at z = 0 and z = 300 m.  Writes answer.json.
"""
import json
import os

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
# model workspaces go outside the (quota-limited) project tree
import tempfile
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "EHD03")

POR = 0.20
KTS_W, KTW_W = 2.6, 0.6
RHOS, CPS = 2700.0, 850.0
RHOW, CPW = 1000.0, 4184.0
QUP_MM_YR = 25.0
L = 300.0
TTOP, TBOT = 12.0, 32.0
ZOBS = (100.0, 150.0)


def run(ws, dz=0.5, kunit=86400.0, qup_m_d=QUP_MM_YR / 1000.0 / 365.25, tsteady=1.0e9, nstp=1, quiet=True):
    os.makedirs(ws, exist_ok=True)
    thin = 0.01
    dzs = np.array([thin] + [dz] * int(round((L) / dz)) + [thin])
    # centres: thin top cell centre at z=0.005 ~ 0; interior fills 0.01..300.01; base thin cell centre ~300.015
    top = 0.0
    botm = top - np.cumsum(dzs)
    zc = -(np.concatenate([[top], botm[:-1]]) + botm) / 2.0
    zc = (zc - zc[0]) * L / (zc[-1] - zc[0])  # boundary cell centres define z=0 and z=L
    nlay = len(dzs)
    sim = flopy.mf6.MFSimulation(sim_name="ehd03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(tsteady, nstp, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=1, delr=1.0, delc=1.0, top=top, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0, k33=1.0e-2, icelltype=0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(nlay - 1, 0, 0), qup_m_d, TBOT]], auxiliary=["TEMPERATURE"], pname="WEL")
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 0.0, TTOP]], auxiliary=["TEMPERATURE"], pname="CHD")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", head_filerecord="gwf.hds",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    imse = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", linear_acceleration="BICGSTAB", filename="gwe.ims")
    sim.register_ims_package(imse, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, nlay=nlay, nrow=1, ncol=1, delr=1.0, delc=1.0, top=top, botm=botm)
    flopy.mf6.ModflowGweic(gwe, strt=TTOP)
    flopy.mf6.ModflowGweadv(gwe, scheme="UPSTREAM")
    flopy.mf6.ModflowGwecnd(gwe, ktw=KTW_W * kunit, kts=KTS_W * kunit)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=CPS, density_solid=RHOS,
                            heat_capacity_water=CPW, density_water=RHOW)
    flopy.mf6.ModflowGwectp(gwe, stress_period_data=[[(0, 0, 0), TTOP], [(nlay - 1, 0, 0), TBOT]])
    flopy.mf6.ModflowGwessm(gwe, sources=[["WEL", "AUX", "TEMPERATURE"], ["CHD", "AUX", "TEMPERATURE"]])
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    T = gwe.output.temperature().get_data()[:, 0, 0]
    return {z: float(np.interp(z, zc, T)) for z in ZOBS}


def analytic(z, kunit=86400.0, qup_m_d=QUP_MM_YR / 1000.0 / 365.25):
    kb = (POR * KTW_W + (1 - POR) * KTS_W) * kunit
    pe = RHOW * CPW * qup_m_d * L / kb
    return TTOP + (TBOT - TTOP) * (1 - np.exp(-pe * z / L)) / (1 - np.exp(-pe))


if __name__ == "__main__":
    r = run(os.path.join(WSROOT, "ws"))
    ans = {"temp_100m_C": round(r[100.0], 3), "temp_150m_C": round(r[150.0], 3)}
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    print(ans)
    print("analytic", [float(analytic(z)) for z in ZOBS])

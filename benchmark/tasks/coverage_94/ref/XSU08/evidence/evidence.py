"""Minimal evidence for the two mf6_behavior traps of XSU08.
A. The temperature of water injected by a multi-aquifer well is the RATE setting of the MWE package; without it the
   well injects at 0 C. One cell, initial 11 C, injection for 50 days.
B. Settings of advanced packages persist: a MAW well with RATE in period 1 and no entry in period 2 keeps pumping in
   period 2; it stops only where RATE 0 is given (period 3)."""
import json
import shutil
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent


def run(inj_temp):
    ws = tempfile.mkdtemp(prefix="ev_")
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=3, perioddata=[(50.0, 10, 1.0)] * 3)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True)
    i1 = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10, filename="f.ims"); sim.register_ims_package(i1, ["f"])
    kw = dict(nlay=1, nrow=1, ncol=21, delr=10.0, delc=10.0, top=0.0, botm=-10.0)
    flopy.mf6.ModflowGwfdis(gwf, **kw)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=20.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["TEMPERATURE"], pname="CHD", stress_period_data=[((0, 0, 0), 10.0, 11.0), ((0, 0, 20), 10.0, 11.0)])
    maw = flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=[(0, 0.2, -10.0, 10.0, "THIEM", 1)],
                                  connectiondata=[(0, 0, (0, 0, 10), 0.0, -10.0, 0.0, 0.0)],
                                  perioddata={0: [(0, "RATE", 20.0)], 2: [(0, "RATE", 0.0)]}, pname="W")
    maw.obs.initialize(filename="f.maw.obs", digits=10, continuous={"q.csv": [("q", "rate", (0,))]})
    gwe = flopy.mf6.ModflowGwe(sim, modelname="e")
    i2 = flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB", filename="e.ims"); sim.register_ims_package(i2, ["e"])
    flopy.mf6.ModflowGwedis(gwe, **kw)
    flopy.mf6.ModflowGweic(gwe, strt=11.0)
    flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
    flopy.mf6.ModflowGwecnd(gwe, alh=1.0, ath1=0.1, ktw=0.58 * 86400, kts=3.0 * 86400)
    flopy.mf6.ModflowGweest(gwe, porosity=0.3, heat_capacity_water=4180.0, density_water=1000.0, heat_capacity_solid=830.0, density_solid=2650.0)
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD", "AUX", "TEMPERATURE")])
    flopy.mf6.ModflowGwemwe(gwe, flow_package_name="W", packagedata=[(0, 11.0, 0.0, 0.1)], pname="WT",
                            mweperioddata={0: [(0, "RATE", inj_temp)]} if inj_temp is not None else None)
    flopy.mf6.ModflowUtlobs(gwe, digits=10, continuous={"t.csv": [("t", "TEMPERATURE", (0, 0, 10))]})
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="f", exgmnameb="e")
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    t = np.genfromtxt(ws + "/t.csv", delimiter=",", names=True)
    q = np.genfromtxt(ws + "/q.csv", delimiter=",", names=True)
    shutil.rmtree(ws, ignore_errors=True)
    return float(t["T"][9]), [float(q["Q"][i]) for i in (9, 19, 29)]


if __name__ == "__main__":
    t24, q = run(24.0)
    t0, _ = run(None)
    out = {"A_well_cell_temperature_after_50_d_injection_RATE_24": t24, "A_well_cell_temperature_no_MWE_RATE": t0,
           "B_maw_rate_m3d_end_of_period_1_2_3": q,
           "reading": "A: without the MWE RATE setting the injected water has 0 C (cell cools from 11 C toward 0). "
                      "B: period 2 has no entry and the well keeps injecting 20 m3/d; RATE 0 in period 3 stops it."}
    (HERE / "evidence.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))

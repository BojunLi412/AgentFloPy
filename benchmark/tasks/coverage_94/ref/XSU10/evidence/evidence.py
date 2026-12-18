"""Minimal evidence for the two mf6_behavior traps of XSU10.
A strip of 6 cells: a 6-reach stream (SFR) with inflow 1,000 m3/d at 20 C and 200 m3/d of RUNOFF into reach 3; no
stream-aquifer exchange (streambed K 0). One soil cell (UZF) receives 0.1 m/d of water but can take only 0.02 m/d;
the rejected 200 m3/d go to reach 5 through the mover.
A. Without a RUNOFF temperature in SFE the runoff enters at 0 C.
B. Without an INFILTRATION temperature in UZE the rejected water arrives at 0 C."""
import json
import shutil
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent


def run(runoff_temp, inf_temp):
    ws = tempfile.mkdtemp(prefix="ev_")
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(20.0, 20, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True, newtonoptions="NEWTON")
    i1 = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-6, inner_dvclose=1e-7, linear_acceleration="BICGSTAB", filename="f.ims")
    sim.register_ims_package(i1, ["f"])
    kw = dict(nlay=1, nrow=2, ncol=6, delr=50.0, delc=50.0, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **kw)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=10.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=0.2, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 1, 0), 10.0)])
    pk = [(j, (0, 0, j), 50.0, 4.0, 0.002, 18.0 - 0.1 * j, 0.5, 0.0, 0.035, (1 if j in (0, 5) else 2), 1.0, 0) for j in range(6)]
    cn = [[j] + ([j - 1] if j > 0 else []) + ([-(j + 1)] if j < 5 else []) for j in range(6)]
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=6, packagedata=pk, connectiondata=cn, time_conversion=86400.0, mover=True,
                            perioddata={0: [(0, "INFLOW", 1000.0), (2, "RUNOFF", 200.0)]}, pname="S")
    flopy.mf6.ModflowGwfuzf(gwf, nuzfcells=1, ntrailwaves=7, nwavesets=40, mover=True, pname="U",
                            packagedata=[(0, (0, 1, 3), 1, -1, 0.5, 0.02, 0.05, 0.35, 0.1, 4.0)],
                            perioddata={0: [(0, 0.1, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)]})
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=1, maxpackages=2, packages=[("U",), ("S",)], perioddata={0: [("U", 0, "S", 4, "FACTOR", 1.0)]})
    gwe = flopy.mf6.ModflowGwe(sim, modelname="e")
    i2 = flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB", filename="e.ims"); sim.register_ims_package(i2, ["e"])
    flopy.mf6.ModflowGwedis(gwe, **kw)
    flopy.mf6.ModflowGweic(gwe, strt=10.0)
    flopy.mf6.ModflowGweadv(gwe)
    flopy.mf6.ModflowGwecnd(gwe, alh=1.0, ath1=0.1, ktw=0.58 * 86400, kts=2.5 * 86400)
    flopy.mf6.ModflowGweest(gwe, porosity=0.3, heat_capacity_water=4180.0, density_water=1000.0, heat_capacity_solid=800.0, density_solid=2650.0)
    flopy.mf6.ModflowGwessm(gwe)
    sp = [(0, "INFLOW", 20.0)] + ([(2, "RUNOFF", runoff_temp)] if runoff_temp is not None else [])
    sfe = flopy.mf6.ModflowGwesfe(gwe, flow_package_name="S", packagedata=[(j, 20.0, 0.0, 0.5) for j in range(6)],
                                  reachperioddata={0: sp}, pname="ST")
    sfe.obs.initialize(filename="e.sfe.obs", digits=10, continuous={"t.csv": [(f"t{j + 1}", "temperature", (j,)) for j in range(6)]})
    flopy.mf6.ModflowGweuze(gwe, flow_package_name="U", packagedata=[(0, 10.0)], pname="UT",
                            uzeperioddata={0: [(0, "INFILTRATION", inf_temp)]} if inf_temp is not None else None)
    flopy.mf6.ModflowGwemve(gwe)
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="f", exgmnameb="e")
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, "\n".join(buf[-15:])
    t = np.genfromtxt(ws + "/t.csv", delimiter=",", names=True)
    shutil.rmtree(ws, ignore_errors=True)
    return [round(float(t[f"T{j + 1}"][-1]), 4) for j in range(6)]


if __name__ == "__main__":
    out = {"reach_temperatures_all_set (runoff 12 C, infiltration 22 C)": run(12.0, 22.0),
           "A_no_RUNOFF_temperature": run(None, 22.0), "B_no_INFILTRATION_temperature": run(12.0, None),
           "mixing_by_hand": {"after_runoff_C": (1000 * 20 + 200 * 12) / 1200.0, "after_mover_C": (1000 * 20 + 200 * 12 + 200 * 22) / 1400.0,
                              "after_runoff_at_0C": 1000 * 20 / 1200.0, "after_mover_at_0C": (1000 * 20 + 200 * 12) / 1400.0}}
    (HERE / "evidence.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))

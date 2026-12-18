"""Tiny helper shared by the evidence models (MF6 6.8.1, flopy 3.11).  Runs go to ./runs/<name>."""
import os, shutil
import numpy as np
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(HERE, "runs"), exist_ok=True)
os.chdir(os.path.join(HERE, "runs"))


def run(sim, quiet=True):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=quiet, report=True)
    if not ok:
        print("\n".join(buff[-30:]))
        raise RuntimeError("mf6 failed")
    return ok


def newsim(ws, name="m", nper=1, perlen=(1.0,), nstp=(1,), tsmult=(1.0,), time_units="days", newton=False,
           complexity="moderate"):
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=nper, time_units=time_units,
                          perioddata=[(perlen[i], nstp[i], tsmult[i]) for i in range(nper)])
    flopy.mf6.ModflowIms(sim, complexity=complexity, outer_dvclose=1e-8, inner_dvclose=1e-9,
                         outer_maximum=500, inner_maximum=500, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name, save_flows=True,
                               newtonoptions="newton under_relaxation" if newton else None)
    return sim, gwf

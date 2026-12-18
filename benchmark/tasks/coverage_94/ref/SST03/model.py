import json
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
BINARY = {".hds", ".cbc", ".ucn", ".bud", ".trk", ".bin", ".grb"}


def make_sim(ws, perioddata):
    """New simulation in a clean folder; perioddata = [(perlen, nstp, tsmult), ...] in days."""
    ws = Path(ws)
    shutil.rmtree(ws, ignore_errors=True)
    ws.mkdir(parents=True)
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(perioddata), perioddata=perioddata)
    return sim


def add_ims(sim, model, tight=True, **extra):
    """tight=True: strict closure used by the reference; tight=False: the flopy/MF6 default solver settings."""
    kw = dict(outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=[1e-7, "strict"], outer_maximum=300,
              inner_maximum=500, linear_acceleration="BICGSTAB") if tight else {}
    kw.update(extra)
    ims = flopy.mf6.ModflowIms(sim, filename=f"{model.name}.ims", print_option="SUMMARY", **kw)
    sim.register_ims_package(ims, [model.name])


def run(sim):
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError("MF6 did not terminate normally")


def drop_binary(ws):
    """Delete MF6 binary output (disk quota); text inputs and listings stay."""
    for p in Path(ws).iterdir():
        if p.suffix.lower() in BINARY:
            p.unlink()


def finish(answer, t0):
    out = {k: float(v) for k, v in answer.items()}
    (HERE / "answer.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out))
    print("build_and_run_s", round(time.time() - t0, 2))


# SST03 reference: valley aquifer, recharge on the upland half, river (RIV) along the whole southern edge, steady.
TOL = {"river_gain_m3_per_d": ("rel", 0.02), "head_north_m": ("abs", 0.03)}


# The request states a starting head of 26 m and an outer and inner head-change closure of 1e-6 m; the reference
# run starts from 26 m and uses the tighter closure of add_ims.  strt and ims (IMS options, e.g. a COMPLEXITY
# preset) are varied only by verify.py.
def build_run(ws=HERE / "ws", tight=True, icelltype=0, strt=26.0, ims=None):
    nrow, ncol, d = 20, 30, 100.0
    sim = make_sim(ws, [(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight) if ims is None else add_ims(sim, gwf, False, **ims)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(gwf, k=15.0, icelltype=icelltype)
    riv = [((0, nrow - 1, j), 25.0, 150.0, 23.0) for j in range(ncol)]
    assert len(riv) == 30
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv)
    rch = np.zeros((nrow, ncol))
    rch[0:10, :] = 0.0006                       # rows 1-10 (the northern, upland half)
    assert abs(rch.sum() * d * d - 1800.0) < 1e-9
    flopy.mf6.ModflowGwfrcha(gwf, recharge=rch)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    run(sim)
    h = gwf.output.head().get_data()
    q = gwf.output.budget().get_data(text="RIV")[-1]["q"]
    mg = gwf.modelgrid
    assert (mg.xcellcenters[0, 14], mg.ycellcenters[0, 14]) == (1450.0, 1950.0)
    return {"river_gain_m3_per_d": -q.sum(), "head_north_m": h[0, 0, 14]}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    drop_binary(HERE / "ws")
    finish(ans, t0)

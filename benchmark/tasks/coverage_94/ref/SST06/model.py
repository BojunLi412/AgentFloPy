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


# SST06 reference: steady vertical leakage from a pond through silt and a clay liner into a drained sand
# (three layers, fixed head in all cells of layers 1 and 3).
TOL = {"leakage_m3_per_d": ("rel", 0.02), "head_clay_m": ("abs", 0.03)}


def build_run(ws=HERE / "ws", tight=True, icelltype=0):
    nlay, nrow, ncol, d = 3, 10, 10, 20.0
    sim = make_sim(ws, [(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=d, delc=d, top=30.0, botm=[26.0, 24.0, 14.0])
    flopy.mf6.ModflowGwfic(gwf, strt=28.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=[0.5, 0.002, 20.0], icelltype=icelltype)     # k33 defaults to k (isotropic)
    top = [((0, i, j), 32.0) for i in range(nrow) for j in range(ncol)]
    bot = [((2, i, j), 25.0) for i in range(nrow) for j in range(ncol)]
    assert len(top) == 100 and len(bot) == 100
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=top + bot)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    run(sim)
    h = gwf.output.head().get_data()
    q = gwf.output.budget().get_data(text="CHD")[-1]["q"]
    mg = gwf.modelgrid
    assert (mg.xcellcenters[4, 4], mg.ycellcenters[4, 4]) == (90.0, 110.0)     # cell (2, 5, 5) of the text
    assert abs(q[q > 0].sum() + q[q < 0].sum()) < 1e-6                         # inflow at layer 1 = outflow at layer 3
    assert h[0].min() > 30.0 and h[1].min() > 26.0 and h[2].min() > 24.0       # every layer above its own top
    return {"leakage_m3_per_d": q[q > 0].sum(), "head_clay_m": h[1, 4, 4]}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    drop_binary(HERE / "ws")
    finish(ans, t0)

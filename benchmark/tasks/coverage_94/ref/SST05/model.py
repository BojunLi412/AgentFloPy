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


# SST05 reference: wetland strip fed by a canal along the northern edge, evapotranspiration (EVT) from the
# shallow water table in rows 2-40, steady state.
TOL = {"head_south_m": ("abs", 0.02), "et_flow_m3_per_d": ("rel", 0.02)}


# The request states a starting head of 9.5 m and an outer and inner head-change closure of 1e-6 m; the reference
# run starts from 9.5 m and uses the tighter closure of add_ims.  strt and ims (IMS options, e.g. a COMPLEXITY
# preset) are varied only by verify.py.
def build_run(ws=HERE / "ws", tight=True, icelltype=0, evt=True, strt=9.5, ims=None, check=True):
    nrow, ncol, d = 40, 10, 25.0
    sim = make_sim(ws, [(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight) if ims is None else add_ims(sim, gwf, False, **ims)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=10.0, botm=-90.0)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(gwf, k=2.0, icelltype=icelltype)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, j), 9.5) for j in range(ncol)])
    if evt:
        spd = [((0, i, j), 10.0, 0.004, 2.0) for i in range(1, nrow) for j in range(ncol)]      # rows 2-40
        assert len(spd) == 390
        flopy.mf6.ModflowGwfevt(gwf, nseg=1, stress_period_data=spd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    run(sim)
    h = gwf.output.head().get_data()
    et = -gwf.output.budget().get_data(text="EVT")[-1]["q"].sum() if evt else 0.0
    mg = gwf.modelgrid
    assert (mg.xcellcenters[39, 4], mg.ycellcenters[39, 4]) == (112.5, 12.5)
    if check:
        assert h.max() <= 10.0 and h.min() >= 8.0       # everywhere between the ET surface and the extinction depth
    return {"head_south_m": h[0, 39, 4], "et_flow_m3_per_d": et}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    drop_binary(HERE / "ws")
    finish(ans, t0)

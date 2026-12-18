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


# SST02 reference: one pumping well in the centre of a square confined aquifer block with a fixed-head
# perimeter, steady state.  k = refinement factor (odd) used only by verify.py.
TOL = {"head_obs_east_m": ("abs", 0.03), "head_obs_north_m": ("abs", 0.03)}


def build_run(ws=HERE / "ws", tight=True, k=1, icelltype=0, q=1200.0):
    n0, d0 = 21, 100.0
    n, d = n0 * k, d0 / k
    size = n0 * d0
    sim = make_sim(ws, [(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=30.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0, icelltype=icelltype)
    xc = (np.arange(n) + 0.5) * d                       # x of column centres; y of row centres is size - xc
    eps = 1e-6
    edge = (xc <= d0 / 2 + eps) | (xc >= size - d0 / 2 - eps)   # on or outside the centre line of the outer ring
    chd = [((0, i, j), 50.0) for i in range(n) for j in range(n) if edge[i] or edge[j]]
    if k == 1:
        assert len(chd) == 80
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    def cell(row, col):                                 # centre sub-cell of coarse cell (row, col), 1-based
        return (0, (row - 1) * k + k // 2, (col - 1) * k + k // 2)

    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(cell(11, 11), -q)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    run(sim)
    h = gwf.output.head().get_data()
    mg = gwf.modelgrid
    if k == 1:                                          # coordinates stated in the task text
        assert (mg.xcellcenters[10, 10], mg.ycellcenters[10, 10]) == (1050.0, 1050.0)
        assert (mg.xcellcenters[10, 14], mg.ycellcenters[10, 14]) == (1450.0, 1050.0)
        assert (mg.xcellcenters[5, 10], mg.ycellcenters[5, 10]) == (1050.0, 1550.0)
    return {"head_obs_east_m": h[cell(11, 15)], "head_obs_north_m": h[cell(6, 11)]}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    drop_binary(HERE / "ws")
    finish(ans, t0)

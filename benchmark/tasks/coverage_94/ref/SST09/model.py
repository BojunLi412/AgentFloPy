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


# SST09 reference: recharge mound under a rectangular infiltration basin in a confined aquifer with a
# fixed-head perimeter, steady state.  k = refinement factor (odd), used only by verify.py.
TOL = {"head_basin_centre_m": ("abs", 0.03), "head_outside_m": ("abs", 0.03)}


def build_run(ws=HERE / "ws", tight=True, k=1, icelltype=0):
    nrow0, ncol0, d0 = 24, 36, 25.0
    nrow, ncol, d = nrow0 * k, ncol0 * k, d0 / k
    sim = make_sim(ws, [(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=15.0, botm=-15.0)
    flopy.mf6.ModflowGwfic(gwf, strt=20.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0, icelltype=icelltype)
    xc = (np.arange(ncol) + 0.5) * d
    yc = (np.arange(nrow) + 0.5) * d                        # distance from the northern edge
    eps = 1e-6
    ex = (xc <= d0 / 2 + eps) | (xc >= ncol0 * d0 - d0 / 2 - eps)
    ey = (yc <= d0 / 2 + eps) | (yc >= nrow0 * d0 - d0 / 2 - eps)
    chd = [((0, i, j), 20.0) for i in range(nrow) for j in range(ncol) if ey[i] or ex[j]]
    if k == 1:
        assert len(chd) == 2 * 36 + 2 * 22
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    rch = np.zeros((nrow, ncol))
    rch[8 * k:16 * k, 12 * k:24 * k] = 0.02                 # coarse rows 9-16, columns 13-24
    assert abs(rch.sum() * d * d - 0.02 * 200.0 * 300.0) < 1e-6
    flopy.mf6.ModflowGwfrcha(gwf, recharge=rch)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    run(sim)
    h = gwf.output.head().get_data()
    mg = gwf.modelgrid

    def cell(row, col):
        return (0, (row - 1) * k + k // 2, (col - 1) * k + k // 2)

    if k == 1:
        cc = lambda r, c: (float(mg.xcellcenters[r - 1, c - 1]), float(mg.ycellcenters[r - 1, c - 1]))
        assert cc(12, 18) == (437.5, 312.5) and cc(12, 28) == (687.5, 312.5)
    return {"head_basin_centre_m": h[cell(12, 18)], "head_outside_m": h[cell(12, 28)]}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    drop_binary(HERE / "ws")
    finish(ans, t0)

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


# SST08 reference: two pumping wells in a confined aquifer with regional flow between two fixed-head edges
# (west and east), no-flow north and south, steady state.  k = refinement factor (odd), used only by verify.py.
TOL = {"head_between_wells_m": ("abs", 0.03), "head_north_obs_m": ("abs", 0.03)}


def build_run(ws=HERE / "ws", tight=True, k=1, icelltype=0):
    nrow0, ncol0, d0 = 31, 41, 50.0
    nrow, ncol, d = nrow0 * k, ncol0 * k, d0 / k
    sim = make_sim(ws, [(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=20.0, botm=5.0)
    flopy.mf6.ModflowGwfic(gwf, strt=38.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=20.0, icelltype=icelltype)
    xc = (np.arange(ncol) + 0.5) * d
    eps = 1e-6
    chd = [((0, i, j), 40.0) for i in range(nrow) for j in range(ncol) if xc[j] <= d0 / 2 + eps]
    chd += [((0, i, j), 36.0) for i in range(nrow) for j in range(ncol) if xc[j] >= ncol0 * d0 - d0 / 2 - eps]
    if k == 1:
        assert len(chd) == 62
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    def cell(row, col):
        return (0, (row - 1) * k + k // 2, (col - 1) * k + k // 2)

    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(cell(16, 15), -600.0), (cell(16, 27), -900.0)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    run(sim)
    h = gwf.output.head().get_data()
    mg = gwf.modelgrid
    if k == 1:
        cc = lambda r, c: (float(mg.xcellcenters[r - 1, c - 1]), float(mg.ycellcenters[r - 1, c - 1]))
        assert cc(16, 15) == (725.0, 775.0) and cc(16, 27) == (1325.0, 775.0)
        assert cc(16, 21) == (1025.0, 775.0) and cc(6, 21) == (1025.0, 1275.0)
    assert h.min() > 20.0
    return {"head_between_wells_m": h[cell(16, 21)], "head_north_obs_m": h[cell(6, 21)]}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    drop_binary(HERE / "ws")
    finish(ans, t0)

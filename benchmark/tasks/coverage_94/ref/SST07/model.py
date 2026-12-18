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


# SST07 reference: coastal plain, sea (GHB) along the eastern and southern edges, uniform recharge, steady state,
# no density effects.  k = refinement factor used only by verify.py.
TOL = {"head_corner_m": ("abs", 0.04), "head_centre_m": ("abs", 0.04)}


# The request states a starting head of 1 m and an outer and inner head-change closure of 1e-6 m; the reference
# run starts from 1 m and uses the tighter closure of add_ims.  strt and ims (IMS options, e.g. a COMPLEXITY
# preset) are varied only by verify.py.
def build_run(ws=HERE / "ws", tight=True, k=1, icelltype=0, strt=1.0, ims=None, check=True):
    n0, d0 = 60, 25.0
    n, d = n0 * k, d0 / k
    sim = make_sim(ws, [(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight) if ims is None else add_ims(sim, gwf, False, **ims)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=-5.0, botm=-25.0)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0, icelltype=icelltype)
    # sea cells: coarse column 60 (all rows) and coarse row 60 (all columns); 20 m2/d per coarse cell,
    # spread evenly over the k*k sub-cells when refined
    ghb = [((0, i, j), 0.0, 20.0 / k**2) for i in range(n) for j in range(n) if i >= n - k or j >= n - k]
    if k == 1:
        assert len(ghb) == 119
    assert abs(sum(g[2] for g in ghb) - 119 * 20.0) < 1e-6
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=0.0008)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    run(sim)
    h = gwf.output.head().get_data()[0]
    mg = gwf.modelgrid
    if k == 1:
        assert (mg.xcellcenters[0, 0], mg.ycellcenters[0, 0]) == (12.5, 1487.5)
        assert (mg.xcellcenters[29, 29], mg.ycellcenters[29, 29]) == (737.5, 762.5)
    if check:
        assert h.min() > -5.0                               # confined everywhere

    def at(row, col):                                       # mean over the sub-cells of a coarse cell
        return h[(row - 1) * k:row * k, (col - 1) * k:col * k].mean()

    return {"head_corner_m": at(1, 1), "head_centre_m": at(30, 30)}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    drop_binary(HERE / "ws")
    finish(ans, t0)

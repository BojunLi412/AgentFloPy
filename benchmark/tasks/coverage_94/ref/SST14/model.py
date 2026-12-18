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


# SST14 reference: dewatering of a rectangular excavation by drains in an unconfined aquifer with a fixed-head
# perimeter, steady state; the answer is asked in litres per second.  k = refinement factor (odd).
TOL = {"pit_inflow_L_per_s": ("rel", 0.03)}


def build_run(ws=HERE / "ws", tight=True, k=1, icelltype=1, newton=False, strt=18.0, raw=False, ims=None):
    n0, d0 = 30, 20.0
    n, d = n0 * k, d0 / k
    sim = make_sim(ws, [(1.0, 1, 1.0)])
    kw = {"newtonoptions": "NEWTON"} if newton else {}
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, **kw)
    # ims: IMS options (a COMPLEXITY preset, closure values) varied only by verify.py; the request states a
    # starting head and an outer and inner head-change closure of 1e-6 m, the reference uses the tighter add_ims
    add_ims(sim, gwf, tight) if ims is None else add_ims(sim, gwf, False, **ims)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=n, ncol=n, delr=d, delc=d, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(gwf, k=8.0, icelltype=icelltype)
    xc = (np.arange(n) + 0.5) * d
    eps = 1e-6
    edge = (xc <= d0 / 2 + eps) | (xc >= n0 * d0 - d0 / 2 - eps)
    chd = [((0, i, j), 18.0) for i in range(n) for j in range(n) if edge[i] or edge[j]]
    if k == 1:
        assert len(chd) == 116
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    drn = []
    for row in range(14, 18):                # rows 14-17
        for col in range(13, 19):            # columns 13-18
            for a in range(k):
                for b in range(k):
                    drn.append(((0, (row - 1) * k + a, (col - 1) * k + b), 12.0, 20.0 / k**2))
    assert len(drn) == 24 * k * k and abs(len(drn) * d * d - 80.0 * 120.0) < 1e-6
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=drn)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    run(sim)
    q = -gwf.output.budget().get_data(text="DRN")[-1]["q"].sum()          # m3/d
    h = gwf.output.head().get_data()
    assert h.min() > 12.0 and h.max() <= 18.0 + 1e-9
    return {"pit_inflow_L_per_s": q if raw else q * 1000.0 / 86400.0}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    drop_binary(HERE / "ws")
    finish(ans, t0)

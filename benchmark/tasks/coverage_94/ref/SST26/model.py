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


# SST26 reference: travel time of one particle from a field to a river in steady flow driven by recharge
# (groundwater divide in the west, river as fixed head in the east).  GWF and PRT in one simulation; the flow
# stress period is 1 day long, so tracking must continue beyond the end of the simulation (EXTEND_TRACKING).
import pandas as pd

TOL = {"travel_time_d": ("rel", 0.03)}


def build_run(ws=HERE / "ws", tight=True, extend=True, perlen=1.0, k=1):
    nrow0, ncol0, d0 = 4, 50, 20.0
    nrow, ncol, d = nrow0 * k, ncol0 * k, d0 / k
    sim = make_sim(ws, [(perlen, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=22.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0, icelltype=0, save_specific_discharge=True, save_saturation=True)
    xc = (np.arange(ncol) + 0.5) * d
    river = [j for j in range(ncol) if xc[j] >= ncol0 * d0 - d0 / 2 - 1e-6]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, i, j), 20.0) for i in range(nrow) for j in river])
    flopy.mf6.ModflowGwfrcha(gwf, recharge=0.0005)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.25)
    x0, y0, z0 = 290.0, 50.0, 5.0                              # centre of coarse cell (1, 2, 15)
    rel_cell = (0, int((nrow0 * d0 - y0) // d), int(x0 // d))
    if k == 1:
        assert rel_cell == (0, 1, 14)
        assert (gwf.modelgrid.xcellcenters[1, 14], gwf.modelgrid.ycellcenters[1, 14]) == (290.0, 50.0)
    kw = {"extend_tracking": True} if extend else {}
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=1, packagedata=[(0, rel_cell, x0, y0, z0)],
                            perioddata={0: ["FIRST"]}, exit_solve_tolerance=1e-7, **kw)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv")
    ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
    sim.register_solution_package(ems, ["prt"])
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    run(sim)
    trk = pd.read_csv(Path(ws) / "prt.trk.csv")
    last = trk.iloc[-1]
    h = gwf.output.head().get_data()
    assert h.min() >= 20.0 - 1e-9                              # confined (top 10 m)
    return {"travel_time_d": float(last["t"]), "_x_end": float(last["x"]), "_istatus": int(last["istatus"])}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    assert abs(ans.pop("_x_end") - 980.0) < 1e-6 and ans.pop("_istatus") == 5   # stopped on entering the river cell
    drop_binary(HERE / "ws")
    finish(ans, t0)

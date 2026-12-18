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


# SST29 reference: travel time of injected water from a recharge (injection) well to a canal.  Steady flow,
# confined aquifer, canal as fixed head along the eastern edge, other edges no-flow.  GWF + PRT in one simulation;
# the stress period is 10,000 days long so that the particle arrives within the simulation.
# q = well rate (positive = injection).  k = grid refinement factor (odd), used only by verify.py.
import pandas as pd

TOL = {"travel_time_d": ("rel", 0.05)}


def build_run(ws=HERE / "ws", tight=True, k=1, q=500.0, perlen=10000.0, extend=False):
    nrow0, ncol0, d0 = 41, 61, 20.0
    nrow, ncol, d = nrow0 * k, ncol0 * k, d0 / k
    sim = make_sim(ws, [(perlen, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_ims(sim, gwf, tight)
    dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=0.0, botm=-20.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=15.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0, icelltype=0, save_specific_discharge=True, save_saturation=True)
    xc = (np.arange(ncol) + 0.5) * d
    canal = [j for j in range(ncol) if xc[j] >= ncol0 * d0 - d0 / 2 - 1e-6]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, i, j), 15.0) for i in range(nrow) for j in canal])

    def cell(row, col):
        return (0, (row - 1) * k + k // 2, (col - 1) * k + k // 2)

    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(cell(21, 46), q)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.3)
    x0, y0, z0 = 930.0, 410.0, -10.0                           # centre of coarse cell (1, 21, 47)
    mg = gwf.modelgrid
    if k == 1:
        cc = lambda r, c: (float(mg.xcellcenters[r - 1, c - 1]), float(mg.ycellcenters[r - 1, c - 1]))
        assert cc(21, 46) == (910.0, 410.0) and cc(21, 47) == (930.0, 410.0) and cc(21, 61)[0] == 1210.0
    kw = {"extend_tracking": True} if extend else {}
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=1, packagedata=[(0, cell(21, 47), x0, y0, z0)],
                            perioddata={0: ["FIRST"]}, exit_solve_tolerance=1e-7, **kw)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv")
    ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
    sim.register_solution_package(ems, ["prt"])
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    run(sim)
    trk = pd.read_csv(Path(ws) / "prt.trk.csv")
    last = trk.iloc[-1]
    # time at which the particle crosses x = 1200 m, the western face of the canal column (a cell face at every k)
    hit = trk[np.isclose(trk["x"], 1200.0, atol=1e-6)]
    t_face = float(hit["t"].iloc[0]) if len(hit) else float("nan")
    h = gwf.output.head().get_data()
    return {"travel_time_d": float(last["t"]) if k == 1 else t_face, "_t_x1200": t_face, "_x_end": float(last["x"]),
            "_y_end": float(last["y"]), "_istatus": int(last["istatus"]), "_hmin": float(h.min()), "_hmax": float(h.max())}


if __name__ == "__main__":
    t0 = time.time()
    ans = build_run()
    assert abs(ans.pop("_x_end") - 1200.0) < 1e-6 and ans.pop("_istatus") == 5   # stopped on entering the canal cell
    assert abs(ans.pop("_t_x1200") - ans["travel_time_d"]) < 1e-6 and abs(ans.pop("_y_end") - 410.0) < 1e-6
    assert ans.pop("_hmin") > 0.0 and ans.pop("_hmax") < 40.0
    drop_binary(HERE / "ws")
    finish(ans, t0)

"""Minimal evidence for the two MF6 PRT behaviours HRD02 depends on (MF6 6.8.1).

Model: 1 layer, 1 row, 21 columns of 10 ft, confined, uniform flow west to east (CHD 10 ft and 8 ft),
K = 10 ft/d, porosity 0.25.  One drain in column 11 that takes part of the through-flow.
Two particles are released in column 2, one high (z = 9 of 10 ft) and one low (z = 2).

A. Tracking ends with the simulation: with a 10-day steady period and no EXTEND_TRACKING the particles stop
   after 10 days as status 1 (active); with EXTEND_TRACKING they travel on to the outflow boundary.
B. A boundary flow is a distributed sink unless the package carries the auxiliary variable IFLOWFACE:
   default -> the drain cell is a weak sink and both particles pass; STOP_AT_WEAK_SINK -> both stop in the drain
   cell (status 3); IFLOWFACE = -1 on the drain -> the high particle leaves through the top face of the drain cell
   (status 2), the low one passes underneath.
"""
import json
import os
import shutil
import tempfile
from pathlib import Path

import pandas as pd
import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(extend=True, perlen=10.0, iflowface=False, stop_weak=False):
    d = os.environ.get("RD_TMP")
    ws = Path(tempfile.mkdtemp(prefix="ev_", dir=d if d and os.path.isdir(d) else None))
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(perlen, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11, rcloserecord=1e-9)
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=21, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 10.0), ((0, 0, 20), 8.0)])
    if iflowface:
        flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=[((0, 0, 10), 8.9, 40.0, -1.0)], auxiliary=["IFLOWFACE"])
    else:
        flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=[((0, 0, 10), 8.9, 40.0)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, nlay=1, nrow=1, ncol=21, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.25)
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=2, packagedata=[(0, (0, 0, 1), 15.0, 5.0, 9.0), (1, (0, 0, 1), 15.0, 5.0, 2.0)],
                            perioddata={0: ["FIRST"]}, extend_tracking=extend, stop_at_weak_sink=stop_weak,
                            exit_solve_tolerance=1e-7)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv", track_release=True, track_terminate=True,
                           track_timestep=True)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    trk = pd.read_csv(ws / "prt.trk.csv")
    end = trk.sort_values(["irpt", "t"]).groupby("irpt").tail(1)
    cbc = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
    qd = float(cbc.get_data(text="DRN")[0]["q"].sum())
    qx = float(cbc.get_data(text="CHD")[0]["q"][0])
    cbc.close()
    out = {"drain_flow": qd, "inflow_west": qx,
           "particles": [{"name": n, "end_column": int(r.icell), "status": int(r.istatus), "t_end_d": float(r.t),
                          "x_end": float(r.x), "z_end": float(r.z)} for n, r in zip(("high", "low"), end.itertuples())]}
    shutil.rmtree(ws, ignore_errors=True)
    return out


if __name__ == "__main__":
    res = {
        "A_10d_period_no_extend_tracking": run(extend=False),
        "A_10d_period_extend_tracking": run(extend=True),
        "B_default_distributed_sink": run(),
        "B_stop_at_weak_sink": run(stop_weak=True),
        "B_iflowface_top": run(iflowface=True),
    }
    (HERE / "prt_behaviour.json").write_text(json.dumps(res, indent=1))
    for k, v in res.items():
        print(k, v)

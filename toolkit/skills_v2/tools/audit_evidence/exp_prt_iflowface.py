"""Evidence: PRT treats RCH / RIV flow as a distributed in-cell source unless the GWF package has an IFLOWFACE
auxiliary (-1 = top face); a particle released ON the top face (the water table) then has zero vertical velocity
and its path is set by round-off (audit rule prt-iflowface).

Model: 1 row (delc 10 m), 60 x 20 m columns, 4 layers (top 30, bottoms 20 / 10 / 5 / 0 m), layer 1 convertible,
K = 10 m/d, n = 0.3; CHD 25 m in the last column (all layers); steady, extend_tracking, one GWF6-PRT6 simulation.
A well of -3 m3/d in layer 3, x = 710 m, is a stop zone (izone 1, istopzone 1).
  rch:  recharge 5e-4 m/d on every layer-1 cell (5.9 m3/d in all); 29 particles at x = 30 ... 590 m, released at
        the water table (LOCAL_Z 1.0), 1 % of the saturated thickness below it (LOCAL_Z 0.99), and mid-layer (0.5).
  riv:  no recharge; a losing RIV (stage 29.5, rbot 28.5, cond 50 m2/d) in columns 1-14; same particles.
Each with IFLOWFACE = -1 (top face) and without. Reported: particles that end in the well, and the median travel
time (d) of all particles.
  rch_1layer: the same recharge model as ONE layer (top 30, bottom 0, the well in it): with or without IFLOWFACE and
        at any release depth the particles take the same horizontal paths (vx, vy do not depend on z in a cell).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

from _common import DEFAULT_EXE, DEFAULT_WORK, fresh, rnd, run, save

NCOL, DX = 60, 20.0
TOP, BOTM = 30.0, [20.0, 10.0, 5.0, 0.0]
XS = [30.0 + 20.0 * i for i in range(29)]
WELL = (2, 0, 35)


def build(ws, exe, case, iflowface, zloc, nlay=4):
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="MODERATE", outer_dvclose=1e-9,
                               inner_dvclose=1e-10, linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims, ["gwf"])
    botm = BOTM if nlay == 4 else [0.0]
    well = WELL if nlay == 4 else (0, 0, WELL[2])
    dis = dict(nlay=nlay, nrow=1, ncol=NCOL, delr=DX, delc=10.0, top=TOP, botm=botm)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0, 0][:nlay], k=10.0, save_specific_discharge=True,
                            save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=26.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(k, 0, NCOL - 1), 25.0] for k in range(nlay)])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[well, -3.0]])
    aux = dict(auxiliary=["IFLOWFACE"]) if iflowface else {}
    tail = [-1] if iflowface else []
    if case == "rch":
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[[(0, 0, j), 5e-4] + tail for j in range(NCOL - 1)], **aux)
    else:
        flopy.mf6.ModflowGwfriv(gwf, stress_period_data=[[(0, 0, j), 29.5, 50.0, 28.5] + tail for j in range(1, 15)],
                                **aux)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    izone = np.zeros((nlay, 1, NCOL), int)
    izone[well] = 1
    flopy.mf6.ModflowPrtmip(prt, porosity=0.3, izone=izone)
    rpts = [[i, (0, 0, int(x // DX)), x, 5.0, zloc] for i, x in enumerate(XS)]
    flopy.mf6.ModflowPrtprp(prt, pname="prp1", filename="prt.prp", nreleasepts=len(rpts), packagedata=rpts,
                            perioddata={0: ["FIRST"]}, exit_solve_tolerance=1e-5, extend_tracking=True,
                            local_z=True, istopzone=1)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv", track_release=True, track_exit=True,
                           track_terminate=True)
    ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
    sim.register_solution_package(ems, ["prt"])
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    return sim


def ends(ws, nlay=4):
    d = np.genfromtxt(ws / "prt.trk.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    e = d[d["ireason"] == 3]
    k = WELL[0] if nlay == 4 else 0
    well = int((e["icell"] == k * NCOL + WELL[2] + 1).sum())                # icell = node number (1-based)
    tt = e["t"] - e["trelease"]
    return {"n_end": int(len(e)), "n_in_well": well, "median_travel_d": float(np.median(tt))}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=DEFAULT_EXE)
    ap.add_argument("--work", type=Path, default=DEFAULT_WORK)
    a = ap.parse_args(argv)
    res = {}
    for case in ("rch", "riv"):
        for ifl in (True, False):
            for zloc in (1.0, 0.99, 0.5):
                name = f"{case}_{'iflowface' if ifl else 'none'}_z{zloc:g}"
                ws = fresh(a.work / "prt_iflowface" / name)
                run(build(ws, a.exe, case, ifl, zloc))
                res[name] = rnd(ends(ws))
                print(name, res[name])
    for ifl in (True, False):                     # one layer: the release depth cannot change the horizontal path
        for zloc in (1.0, 0.5):
            name = f"rch_1layer_{'iflowface' if ifl else 'none'}_z{zloc:g}"
            ws = fresh(a.work / "prt_iflowface" / name)
            run(build(ws, a.exe, "rch", ifl, zloc, nlay=1))
            res[name] = rnd(ends(ws, nlay=1))
            print(name, res[name])
    save("prt_iflowface", res)
    return res


if __name__ == "__main__":
    main()

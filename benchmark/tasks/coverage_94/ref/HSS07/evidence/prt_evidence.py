"""Minimal evidence models for the MF6 6.8.1 particle-tracking behaviour that HSS07 relies on. Writes prt_evidence.txt.

A. Strip aquifer (1 row, 20 columns of 10 m, 2 confined layers of 5 m, K 10 m/d, porosity 0.25) with recharge
   0.001 m/d and a constant head in the last column of both layers. One particle starts on top of column 3 (x = 25 m).
   Exact solution for uniform recharge on a strip of thickness H: the path line through (x0, top) lies at the height
   z = H x0 / x above the base, and reaches x after t = (n H / R) ln(x / x0).
     A1  RCH with auxiliary IFLOWFACE = -1  -> the particle sinks along the exact path line
     A2  RCH without IFLOWFACE (default)    -> recharge is a source inside the cell, the vertical velocity is zero at
                                               the top face and the particle stays on top of the aquifer for ever
     A3  as A1 but without EXTEND_TRACKING  -> the particle is stopped at the end of the 1-day simulation (status 10)
B. Block (11 x 11 cells of 20 m, 3 confined layers of 5 m, K 10 m/d) with recharge on top and a well that takes equal
   rates from layers 2 and 3 of the centre cell; no other outlet. The layer-2 well cell passes its surplus down to the
   layer-3 well cell, so it is a weak sink.
     B1  default                 -> particles cross the layer-2 well cell and end in the layer-3 well cell (status 5)
     B2  STOP_AT_WEAK_SINK       -> particles end when they enter the first well cell (status 3)
     B3  IZONE + ISTOPZONE       -> the same times as B2 (status 6)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, run_mf6, scratch, clean_binaries, DRAFT  # noqa: E402

HERE = Path(__file__).resolve().parent
LINES = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LINES.append(s)


def flow(ws, nlay, nrow, ncol, d, dz, k, rech, chd, wel, iflowface):
    sim = flopy.mf6.MFSimulation(sim_name="f", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11, rcloserecord=[1e-9, "STRICT"], linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=d, delc=d, top=nlay * dz,
                            botm=[(nlay - 1 - i) * dz for i in range(nlay)])
    flopy.mf6.ModflowGwfic(gwf, strt=nlay * dz + 5.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, save_specific_discharge=True, save_saturation=True)
    cells = [(0, i, j) for i in range(nrow) for j in range(ncol)]
    if iflowface is None:
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[[c, rech] for c in cells])
    else:
        flopy.mf6.ModflowGwfrch(gwf, auxiliary=["IFLOWFACE"], stress_period_data=[[c, rech, float(iflowface)] for c in cells])
    if chd:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    if wel:
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="f.hds", budget_filerecord="f.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    run_mf6(ws)
    return gwf


def track(ws, wsf, nlay, nrow, ncol, d, dz, por, pts, izone=None, **prp):
    sim = flopy.mf6.MFSimulation(sim_name="p", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    prt = flopy.mf6.ModflowPrt(sim, modelname="p")
    flopy.mf6.ModflowPrtdis(prt, nlay=nlay, nrow=nrow, ncol=ncol, delr=d, delc=d, top=nlay * dz,
                            botm=[(nlay - 1 - i) * dz for i in range(nlay)])
    flopy.mf6.ModflowPrtmip(prt, porosity=por, izone=izone if izone is not None else 0)
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, perioddata={0: ["FIRST"]}, **prp)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="p.trk.csv", track_release=True, track_terminate=True)
    flopy.mf6.ModflowPrtfmi(prt, packagedata=[("GWFHEAD", str(wsf / "f.hds")), ("GWFBUDGET", str(wsf / "f.cbc")), ("GWFGRID", str(wsf / "f.dis.grb"))])
    flopy.mf6.ModflowEms(sim)
    sim.write_simulation(silent=True)
    run_mf6(ws)
    df = pd.read_csv(ws / "p.trk.csv")
    return df[df.ireason == 3].set_index("irpt").sort_index()


# ------------------------------------------------------------------ A: strip with recharge
nlay, nrow, ncol, d, dz, k, por, R = 2, 1, 20, 10.0, 5.0, 10.0, 0.25, 0.001
H, x0 = nlay * dz, 25.0
chd = [[(kk, 0, ncol - 1), H + 1.0] for kk in range(nlay)]
pts = [(0, (0, 0, 2), x0, 5.0, H)]
xe = (ncol - 1) * d                                   # the particle ends when it enters the constant-head column
t_exact, z_exact = por * H / R * np.log(xe / x0), H * x0 / xe
say("A. strip with recharge: exact end of the path at x = %.0f m: z = %.3f m above the base, t = %.1f d" % (xe, z_exact, t_exact))
for name, iff, ext in (("A1 IFLOWFACE = -1, EXTEND_TRACKING", -1, True), ("A2 no IFLOWFACE (default), EXTEND_TRACKING", None, True),
                       ("A3 IFLOWFACE = -1, no EXTEND_TRACKING (default)", -1, False)):
    wsf = scratch("HSS07", "ev_A_flow")
    flow(wsf, nlay, nrow, ncol, d, dz, k, R, chd, None, iff)
    e = track(scratch("HSS07", "ev_A_prt"), wsf, nlay, nrow, ncol, d, dz, por, pts, extend_tracking=ext).iloc[0]
    say("   %-48s ends at x = %7.2f m, z = %6.3f m, layer %d, t = %8.1f d, istatus %d" % (name, e.x, e.z, e.ilay, e.t, e.istatus))

# ------------------------------------------------------------------ B: weak sink
nlay, nrow, ncol, d, dz, k, por, R = 3, 11, 11, 20.0, 5.0, 10.0, 0.25, 0.001
qtot = R * nrow * ncol * d * d
wel = [[(1, 5, 5), -qtot / 2], [(2, 5, 5), -qtot / 2]]
wsf = scratch("HSS07", "ev_B_flow")
gwf = flow(wsf, nlay, nrow, ncol, d, dz, k, R, None, wel, -1)
cbc = flopy.utils.CellBudgetFile(str(wsf / "f.cbc"), precision="double")
fja = cbc.get_data(text="FLOW-JA-FACE")[0].ravel()
grb = flopy.mf6.utils.MfGrdFile(str(wsf / "f.dis.grb"))
ia, ja = grb.ia, grb.ja
n2, n3 = 1 * nrow * ncol + 5 * ncol + 5, 2 * nrow * ncol + 5 * ncol + 5
q23 = [fja[i] for i in range(ia[n2] + 1, ia[n2 + 1]) if ja[i] == n3][0]
say("B. well in layers 2 and 3 (%.1f m3/d each): flow from the layer-2 well cell down to the layer-3 well cell = %.2f m3/d" % (qtot / 2, -q23))
pts = [(i, (0, 5, j), j * d + 10.0, 5 * d + 10.0, nlay * dz) for i, j in enumerate((0, 2, 4))]
izone = np.zeros((nlay, nrow, ncol), dtype=int)
izone[1:, 5, 5] = 1
for name, kw in (("B1 default", {}), ("B2 STOP_AT_WEAK_SINK", dict(stop_at_weak_sink=True)), ("B3 IZONE = 1 in the well cells, ISTOPZONE = 1", dict(istopzone=1))):
    e = track(scratch("HSS07", "ev_B_prt"), wsf, nlay, nrow, ncol, d, dz, por, pts, izone=izone, extend_tracking=True, **kw)
    say("   %-46s " % name + "; ".join("t = %7.1f d, layer %d, istatus %d" % (r.t, r.ilay, r.istatus) for r in e.itertuples()))
(HERE / "prt_evidence.txt").write_text("\n".join(LINES) + "\n")
for _n in ("ev_A_flow", "ev_A_prt", "ev_B_flow", "ev_B_prt"):
    clean_binaries(DRAFT / "scratch" / "HSS07" / _n)

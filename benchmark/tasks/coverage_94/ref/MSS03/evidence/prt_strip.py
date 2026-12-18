"""Minimal evidence models for the two PRT traps of MSS03 (MF6 6.8.1).

A strip of 40 columns x 4 layers (25 m x 5 m cells, one row, confined, thickness H = 20 m), no-flow at x = 0, fixed
head in the last column, uniform recharge R = 0.001 m/d, porosity n = 0.25.  One particle is released on the top face
at x0 = 112.5 m.  For a homogeneous strip the exact path is x(t) = x0 exp(R t / (n H)), depth below the top
d = H (1 - x0 / x); it enters the last column (x = 975 m) after (n H / R) ln(975 / 112.5) = 10,797 d at depth 17.7 m.

Cases
  A  recharge with auxiliary IFLOWFACE = -1, EXTEND_TRACKING     -> exact time and depth
  B  recharge without auxiliary, EXTEND_TRACKING                 -> the particle never leaves the top face
  C  recharge with auxiliary named IFACE = 6 (MODPATH habit)     -> ignored, same as B
  D  as A but without EXTEND_TRACKING (one 1-day time step)      -> particle stopped at t = 1 d with status 10
  E  as A / B with a slow top layer (K 0.5 m/d over 10 m/d)      -> the time itself changes when the layers differ
Run:  python prt_strip.py   (writes prt_strip_result.txt)"""
import sys, csv
from pathlib import Path
import numpy as np
import flopy
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, scratch, run_mf6, clean_binaries, DRAFT

NCOL, NLAY, DX, DZ, R, POR, X0 = 40, 4, 25.0, 5.0, 0.001, 0.25, 112.5


def run(aux=None, extend=True, k=(10.0, 10.0, 10.0, 10.0)):
    ws = scratch("MSS03", "evidence")
    sim = flopy.mf6.MFSimulation(sim_name="s", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11, rcloserecord=1e-10, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    dis = dict(nlay=NLAY, nrow=1, ncol=NCOL, delr=DX, delc=1.0, top=20.0, botm=[20.0 - DZ * (i + 1) for i in range(NLAY)])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=25.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=list(k), k33=100.0, save_specific_discharge=True, save_saturation=True)
    if aux:
        flopy.mf6.ModflowGwfrch(gwf, auxiliary=[aux[0]], stress_period_data=[((0, 0, j), R, aux[1]) for j in range(NCOL)])
    else:
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[((0, 0, j), R) for j in range(NCOL)])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((kk, 0, NCOL - 1), 25.0) for kk in range(NLAY)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=POR)
    kw = dict(nreleasepts=1, packagedata=[(0, (0, 0, int(X0 // DX)), X0, 0.5, 1.0)], perioddata={0: ["FIRST"]},
              local_z=True, exit_solve_tolerance=1e-5)
    if extend:
        kw["extend_tracking"] = True
    flopy.mf6.ModflowPrtprp(prt, **kw)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=["prt.trk.csv"], track_release=True, track_terminate=True, track_exit=True)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
    sim.register_solution_package(ems, [prt.name])
    sim.write_simulation(silent=True)
    run_mf6(ws)
    ev = list(csv.DictReader(open(ws / "prt.trk.csv")))
    # time and elevation when the particle crosses x = 975 m (entry of the last column), and the final record
    cross = [e for e in ev if int(e["ireason"]) == 1 and abs(float(e["x"]) - (NCOL - 1) * DX) < 1e-6]
    last = ev[-1]
    return (float(cross[0]["t"]), float(cross[0]["z"])) if cross else (None, None), \
           (float(last["t"]), float(last["x"]), float(last["z"]), int(last["istatus"]))


t_exact = POR * 20.0 / R * np.log(975.0 / X0); z_exact = 20.0 * X0 / 975.0
lines = [__doc__.split("Run:")[0], f"exact: reaches x = 975 m after {t_exact:.1f} d at elevation {z_exact:.3f} m (top = 20 m)", ""]
for name, kw in (("A IFLOWFACE = -1, EXTEND_TRACKING", dict(aux=("IFLOWFACE", -1))),
                 ("B no auxiliary, EXTEND_TRACKING", dict()),
                 ("C auxiliary IFACE = 6, EXTEND_TRACKING", dict(aux=("IFACE", 6))),
                 ("D IFLOWFACE = -1, no EXTEND_TRACKING", dict(aux=("IFLOWFACE", -1), extend=False)),
                 ("E slow top layer, IFLOWFACE = -1", dict(aux=("IFLOWFACE", -1), k=(0.5, 10.0, 10.0, 10.0))),
                 ("E slow top layer, no auxiliary", dict(k=(0.5, 10.0, 10.0, 10.0)))):
    (tc, zc), (tl, xl, zl, st) = run(**kw)
    a = f"crosses x = 975 m at t = {tc:.1f} d, z = {zc:.3f} m" if tc is not None else "never reaches x = 975 m"
    lines.append(f"{name:40s} {a}; last record t = {tl:.1f} d, x = {xl:.1f} m, z = {zl:.3f} m, status {st}")
txt = "\n".join(lines)
Path(__file__).with_name("prt_strip_result.txt").write_text(txt)
print(txt)
clean_binaries(DRAFT / "scratch" / "MSS03" / "evidence")

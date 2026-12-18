"""Minimal evidence model for the mf6_behavior trap of MSS02 (MF6 6.8.1): a rotated conductivity tensor is honoured
only with XT3D.

Vertical section of 30 columns x 20 layers (1 ft cells, one row). K11 = 10, K33 = 0.5 ft/d, tensor rotated in the
x-z plane by ANGLE2 (ANGLE1 = ANGLE3 = 0, which MF6 demands together with ANGLE2). Fixed heads on all four sides
follow the plane h = a x + b z, so the exact solution is that plane and the exact Darcy flux is q = -K grad h with
    Kxx = K11 cos2 + K33 sin2,  Kzz = K11 sin2 + K33 cos2,  Kxz = (K11 - K33) sin cos   (angle = rise of the K11
    axis toward +x).
Result: with XT3D the specific discharge is exact and ANGLE2 > 0 means the K11 axis RISES toward +x (a bed that dips
toward +x needs a negative ANGLE2).  Without XT3D the run ends normally, but the horizontal flux uses K11 unrotated
(or, if K22 is given, a directional 'effective' K = 1 / (n K^-1 n)), the vertical flux uses an effective K, there
are no cross terms, and the result is identical for +20 and -20 degrees.
Run:  python xt3d_rotation_patch.py   (writes xt3d_rotation_patch_result.txt)"""
import sys
from pathlib import Path
import numpy as np
import flopy
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, scratch, run_mf6, clean_binaries, DRAFT

A, B, K11, K33, NLAY, NCOL = 0.01, 0.02, 10.0, 0.5, 20, 30


def run(xt3d, ang2, k22):
    ws = scratch("MSS02", "evidence")
    sim = flopy.mf6.MFSimulation(sim_name="p", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=1e-9, linear_acceleration="BICGSTAB",
                         outer_maximum=100, inner_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="p", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=NLAY, nrow=1, ncol=NCOL, delr=1.0, delc=1.0, top=0.0,
                            botm=[-(k + 1.0) for k in range(NLAY)])
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    kw = dict(icelltype=0, k=K11, k33=K33, angle1=0.0, angle2=ang2, angle3=0.0, save_specific_discharge=True)
    if k22:
        kw["k22"] = K11
    if xt3d:
        kw["xt3doptions"] = [()]
    flopy.mf6.ModflowGwfnpf(gwf, **kw)
    xc = np.arange(NCOL) + 0.5; zc = -(np.arange(NLAY) + 0.5)
    chd = [((k, 0, j), A * xc[j] + B * zc[k]) for k in range(NLAY) for j in range(NCOL)
           if k in (0, NLAY - 1) or j in (0, NCOL - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="p.hds", budget_filerecord="p.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    run_mf6(ws)
    h = flopy.utils.HeadFile(str(ws / "p.hds")).get_data()[:, 0, :]
    sp = flopy.utils.CellBudgetFile(str(ws / "p.cbc")).get_data(text="DATA-SPDIS")[0]
    qx = sp["qx"].reshape(NLAY, NCOL); qz = sp["qz"].reshape(NLAY, NCOL)
    err = np.abs(h - (A * xc[None, :] + B * zc[:, None])).max()
    return err, qx[NLAY // 2, NCOL // 2], qz[NLAY // 2, NCOL // 2]


lines = [__doc__.split("Run:")[0]]
for th in (20.0, -20.0):
    t = np.radians(th)
    kxx = K11 * np.cos(t) ** 2 + K33 * np.sin(t) ** 2; kzz = K11 * np.sin(t) ** 2 + K33 * np.cos(t) ** 2
    kxz = (K11 - K33) * np.sin(t) * np.cos(t)
    lines.append(f"ANGLE2 = {th:+.0f}: exact qx = {-(kxx * A + kxz * B):.5f}, qz = {-(kxz * A + kzz * B):.5f} ft/d "
                 f"(if positive ANGLE2 lifts the K11 axis toward +x)")
    for xt, k22 in ((True, False), (False, False), (False, True)):
        err, qx, qz = run(xt, th, k22)
        lines.append(f"   XT3D {'on ' if xt else 'off'} K22 {'given' if k22 else 'not given'}: qx = {qx:.5f}, qz = {qz:.5f}, "
                     f"max |h - plane| = {err:.1e}")
txt = "\n".join(lines)
Path(__file__).with_name("xt3d_rotation_patch_result.txt").write_text(txt)
print(txt)
clean_binaries(DRAFT / "scratch" / "MSS02" / "evidence")

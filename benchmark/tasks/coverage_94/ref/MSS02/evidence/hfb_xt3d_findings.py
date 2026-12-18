"""Further MF6 6.8.1 behaviour found while building MSS02 (not used as traps of the task; they decided the design).

1. HFB with HYDCHR <= 0 means something else under XT3D.  Standard formulation: HYDCHR = 0 gives a tight barrier and a
   negative value multiplies the conductance by |HYDCHR| (as documented).  With XT3D: HYDCHR = 0 has no effect at all,
   HYDCHR = -1 gives a tight barrier, HYDCHR = -0.1 leaves 90 % of the flow.  Positive values (K / thickness) act the
   same in both.  (Xt3dInterface.f90, xt3d_fhfb: the correction factor is 'term = -condhfb' for condhfb <= 0.)
2. A positive-HYDCHR barrier next to cells with a ROTATED tensor is not accurate under XT3D: the gradient
   reconstruction of XT3D reaches across the barrier.  Shown with the MSS02 section when the pile is driven into the
   dipping unit (contact El. 490, pile toe El. 465, 1 ft cells) against the independent finite-element solution
   (fem_check.py); the error does not go away with refinement.  With the pile wholly inside the unit whose tensor is
   not rotated (the MSS02 design) MF6 and the finite-element solution agree.
Run on a compute node:  sr <this folder> <this folder>/hfb_xt3d_findings.py   (writes hfb_xt3d_findings.txt)"""
import sys
from pathlib import Path
import numpy as np
import flopy
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/MSS02")
import model, fem_check
from common import MF6, scratch, run_mf6, clean_binaries, DRAFT

lines = [__doc__.split("Run on")[0]]


def strip(xt3d, hydchr):
    """30 x 20 cells, isotropic K = 10, head 1 on the left column and 0 on the right, barrier in the middle."""
    ws = scratch("MSS02", "evidence2")
    sim = flopy.mf6.MFSimulation(sim_name="t", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=1e-9, linear_acceleration="BICGSTAB",
                         outer_maximum=100, inner_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="t", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=20, nrow=1, ncol=30, delr=1.0, delc=1.0, top=0.0, botm=[-(k + 1.0) for k in range(20)])
    flopy.mf6.ModflowGwfic(gwf, strt=0.5)
    kw = dict(icelltype=0, k=10.0, k33=10.0)
    if xt3d:
        kw["xt3doptions"] = [()]
    flopy.mf6.ModflowGwfnpf(gwf, **kw)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((k, 0, 0), 1.0) for k in range(20)] + [((k, 0, 29), 0.0) for k in range(20)])
    if hydchr is not None:
        flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=[((k, 0, 14), (k, 0, 15), hydchr) for k in range(20)])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="t.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    run_mf6(ws)
    q = flopy.utils.CellBudgetFile(str(ws / "t.cbc")).get_data(text="CHD")[0]["q"]
    return float(q[q > 0].sum())


lines.append("1. flow through the strip [ft3/d] (no barrier: %.4f)" % strip(False, None))
lines.append(f"   {'HYDCHR':>8} {'standard':>12} {'XT3D':>12}")
for hc in (1e-3, 0.0, -1.0, -0.1):
    lines.append(f"   {hc:8g} {strip(False, hc):12.5f} {strip(True, hc):12.5f}")

lines.append("")
lines.append("2. MSS02 section, 1 ft cells: seepage [gpm/100 ft], head at P1 [ft], uplift [kip/ft]")
K = model.KEYS
for name, pp in (("pile driven into the dipping unit (contact El. 490, toe El. 465)", dict(z_unit=490.0, z_pile_toe=465.0)),
                 ("same, bedding horizontal (no rotation)", dict(z_unit=490.0, z_pile_toe=465.0, dip_deg=0.0)),
                 ("MSS02 design: pile inside the upper unit (contact El. 475, toe El. 480)", {})):
    a = model.solve(dict(params=dict(pp, d=1.0), allow_pile_in_rotated_unit=True), ws=scratch("MSS02", "evidence2"))
    f = fem_check.fem(0.5, p=pp)
    lines.append(f"   {name}")
    lines.append("      MF6 XT3D + HFB : " + "  ".join(f"{a[k]:9.3f}" for k in K) + f"   (head range {a['_head_min']:.1f} to {a['_head_max']:.1f})")
    lines.append("      finite elements: " + "  ".join(f"{f[k]:9.3f}" for k in K))
txt = "\n".join(lines)
Path(__file__).with_name("hfb_xt3d_findings.txt").write_text(txt)
print(txt)
clean_binaries(DRAFT / "scratch" / "MSS02" / "evidence2")

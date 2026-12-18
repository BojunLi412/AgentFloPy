"""Evidence for the mf6_behavior trap of HSS05 (MF6 6.8.1).

A plain SFR reach (only RWID given) is solved with the wide-channel form of Manning's equation: the wetted perimeter
is RWID whatever the depth (gwf-sfr.f90, calc_perimeter_wet: "no depth dependence in original implementation"), so
the hydraulic radius is the depth and the friction of the two walls is ignored.  A rectangular channel that is not
wide therefore gets too small a depth.  The textbook result (R = w d / (w + 2 d)) needs a cross-section table with
vertical walls (4 points: x-fractions 0, 0, 1, 1; heights H, 0, 0, H), for which MF6 adds the wetted wall height
to the perimeter of the bed segment (SfrCrossSectionUtils.f90, get_wetted_perimeters).

Minimal model: one GWF cell (inactive for the stream: bed K = 0), 3 reaches, a fixed inflow.  Units ft and s.
Run:  python sfr_rectangular_reach.py   -> prints and writes sfr_rectangular_reach.txt
"""
import sys
from pathlib import Path
import numpy as np
import flopy
from scipy.optimize import brentq

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, scratch, run_mf6, clean_binaries

W, N, S, Q = 3.0, 0.017, 0.0003, 4.5          # ft, -, -, ft3/s
C = 1.486


def run(xsec: bool) -> float:
    ws = scratch("HSS05", "ev_sfr_x" if xsec else "ev_sfr_plain")
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=str(MF6), verbosity_level=0)
    flopy.mf6.ModflowTdis(sim, time_units="seconds", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="ev")
    flopy.mf6.ModflowGwfdis(gwf, length_units="feet", nlay=1, nrow=1, ncol=3, delr=100.0, delc=100.0, top=0.0, botm=-10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=-1.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), -1.0)])
    pk = [(r, (0, 0, r), 100.0, W, S, 5.0 - r * 100 * S, 0.5, 0.0, N, (1 if r in (0, 2) else 2), 1.0, 0) for r in range(3)]
    cn = [(0, -1), (1, 0, -2), (2, 1)]
    flopy.mf6.ModflowGwfsfr(gwf, length_conversion=3.28081, time_conversion=1.0, nreaches=3, packagedata=pk,
                            connectiondata=cn, perioddata={0: [(0, "inflow", Q)]},
                            crosssections=[(r, "x.txt") for r in range(3)] if xsec else None,
                            observations={"sfr.csv": [("d", "depth", (1,))]})
    if xsec:
        flopy.mf6.ModflowUtlsfrtab(gwf, nrow=4, ncol=3, filename="x.txt",
                                   table=[(0.0, 5.0, 1.0), (0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (1.0, 5.0, 1.0)])
    flopy.mf6.ModflowGwfoc(gwf)
    sim.write_simulation(silent=True)
    run_mf6(ws)
    d = float(np.genfromtxt(ws / "sfr.csv", delimiter=",", names=True)["D"])
    clean_binaries(ws)
    return d


d_wide = (Q * N / (C * W * S ** 0.5)) ** 0.6
d_full = brentq(lambda d: C / N * W * d * (W * d / (W + 2 * d)) ** (2 / 3) * S ** 0.5 - Q, 0.01, 10)
d_plain, d_tab = run(False), run(True)
txt = (f"rectangular channel {W} ft wide, n = {N}, slope {S}, Q = {Q} ft3/s (LENGTH_CONVERSION 3.28081, seconds)\n"
       f"hand, wide channel (R = d)             : depth {d_wide:.4f} ft\n"
       f"hand, with wall friction (R = wd/(w+2d)): depth {d_full:.4f} ft\n"
       f"MF6 plain reach (RWID only)            : depth {d_plain:.4f} ft\n"
       f"MF6 4-point table with vertical walls  : depth {d_tab:.4f} ft\n"
       f"-> the plain reach reproduces the wide-channel depth ({d_plain - d_wide:+.4f} ft) and is "
       f"{d_full - d_plain:.3f} ft ({(d_full - d_plain) / d_full:.0%}) too shallow; the table reproduces the "
       f"textbook depth ({d_tab - d_full:+.4f} ft).\n")
print(txt)
Path(__file__).with_suffix(".txt").write_text(txt)

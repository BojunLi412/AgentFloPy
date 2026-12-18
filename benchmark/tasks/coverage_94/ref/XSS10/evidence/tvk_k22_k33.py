"""Evidence for the two TVK mf6_behavior traps of XSS10 (MF6 6.8.1, gwf-tvk.f90: tvk_apply_row_changes,
tvk_validate_change).

(1) A TVK entry for K changes K11 only.  If the NPF package defines K22 (or K33), also as a ratio with K22OVERK /
    K33OVERK (ratios are turned into absolute values when NPF is read), those arrays keep their old absolute values:
    a cell 'grouted' with a K entry alone conducts in the y (and z) direction exactly as before.
(2) With K22OVERK (K33OVERK) in NPF, a TVK entry for K22 (K33) is read as a RATIO and multiplied by the cell's
    current K11.  An absolute value entered there gives K22 = value * K11 (here 1e-7 * 1e-7 = 1e-14 m/s).

Minimal model: 1 layer, 5 rows, 1 column of 10 m cubes; heads 10 m and 0 m fixed in rows 1 and 5, so the flow runs
in the y direction (K22) through the middle cell, which TVK changes in stress period 2.  K = 1e-5 m/s, K22 = 0.3 K.
A second model (5 layers, one column of cells) does the same for K33 = 0.5 K.
Run:  python tvk_k22_k33.py   -> prints and writes tvk_k22_k33.txt
"""
import sys
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, scratch, run_mf6, clean_binaries

K, R22, R33, KG = 1.0e-5, 0.3, 0.5, 1.0e-7


def run(name, vertical, overk, tvk):
    ws = scratch("XSS10", "ev_" + name)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=str(MF6), verbosity_level=0)
    flopy.mf6.ModflowTdis(sim, time_units="seconds", nper=2, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="ev")
    if vertical:
        flopy.mf6.ModflowGwfdis(gwf, nlay=5, nrow=1, ncol=1, delr=10.0, delc=10.0, top=50.0, botm=[40, 30, 20, 10, 0])
        ends, mid = [(0, 0, 0), (4, 0, 0)], (2, 0, 0)
    else:
        flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=5, ncol=1, delr=10.0, delc=10.0, top=10.0, botm=0.0)
        ends, mid = [(0, 0, 0), (0, 4, 0)], (0, 2, 0)
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    kw = dict(icelltype=0, k=K)
    if overk is None:
        pass                                   # K22 / K33 not given at all
    elif overk:
        kw.update(k22overk=True, k33overk=True, k22=R22, k33=R33)
    else:
        kw.update(k22=R22 * K, k33=R33 * K)
    flopy.mf6.ModflowGwfnpf(gwf, **kw)
    if tvk:
        flopy.mf6.ModflowUtltvk(gwf.npf, perioddata={1: [(mid, name_, val) for name_, val in tvk]})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[(ends[0], 10.0), (ends[1], 0.0)],
                            observations={"q.csv": [("q", "chd", ends[0])]})
    flopy.mf6.ModflowGwfoc(gwf)
    sim.write_simulation(silent=True)
    run_mf6(ws)
    q = np.genfromtxt(ws / "q.csv", delimiter=",", names=True)["Q"]
    clean_binaries(ws)
    return float(q[1])                          # stress period 2


def hand(kmid, kout):
    # between the two fixed-head cell centres: 30 m of unchanged material and the 10 m of the changed cell in series,
    # cross-section 100 m2, head difference 10 m
    return 100.0 * 10.0 / (30.0 / kout + 10.0 / kmid)


lines = []
for vert, tag, ratio, var in ((False, "y direction (K22)", R22, "K22"), (True, "z direction (K33)", R33, "K33")):
    kd = ratio * K
    lines.append(f"--- flow in the {tag}; hand values: unchanged {hand(kd, kd):.4e}, isotropic grout "
                 f"{hand(KG, kd):.4e} m3/s")
    cases = [("no TVK", False, None),
             ("abs arrays, TVK K only", False, [("K", KG)]),
             (f"abs arrays, TVK K and {var} = 1e-7", False, [("K", KG), (var, KG)]),
             ("OVERK ratios, TVK K only", True, [("K", KG)]),
             (f"OVERK ratios, TVK K and {var} = 1.0", True, [("K", KG), (var, 1.0)]),
             (f"OVERK ratios, TVK K and {var} = 1e-7", True, [("K", KG), (var, KG)]),
             (f"{var} not in NPF, TVK K only", None, [("K", KG)])]
    for i, (nm, ok, tv) in enumerate(cases):
        q = run(f"tvk_{var}_{i}", vert, ok, tv)
        lines.append(f"{nm:38s}: Q = {q:.4e} m3/s")
txt = "\n".join(lines) + ("\n-> 'TVK K only' leaves the flow across the cell unchanged whenever NPF holds K22 / K33 (absolute or as "
                           "ratio);\n   with K22OVERK / K33OVERK the TVK value is a ratio (1.0 = isotropic), an absolute "
                           "value makes the cell practically impervious;\n   when NPF has no K22 at all a K entry "
                           "does change the y direction; when NPF has no K33 the vertical conductance still stays as\n"
                           "   it was (K33 was copied from K when NPF was read).\n")
print(txt)
Path(__file__).with_suffix(".txt").write_text(txt)

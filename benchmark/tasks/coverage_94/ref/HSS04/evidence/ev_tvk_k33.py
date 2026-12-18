"""Evidence model for the TVK trap of HSS04 (MF6 6.8.1): what a TVK change of K does to the vertical conductance.

A vertical column of 3 cells (1 x 1 m in plan, each 10 m thick), fixed head 30 m in the top cell and 0 m in the
bottom cell, steady flow, 3 stress periods. Before the change K = 1 m/d and Kv = 0.1 m/d everywhere. In period 2 the
middle cell is "caved": the intent is K = 10 m/d in all directions. Period 3 lists a change for another cell only
(the top cell), to show that the change of period 2 stays.

Vertical flow (m3/d) = 30 / sum of the resistances (see `hand()`).
Run:  python ev_tvk_k33.py     -> writes ev_tvk_k33.txt
"""
import sys
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, scratch, run_mf6, clean_binaries

HERE = Path(__file__).resolve().parent


def hand(kv):
    """Flow through the column for vertical conductivities kv (top, middle, bottom): the two fixed heads sit in the
    centres of the top and bottom cells, so the path is half a cell + a whole cell + half a cell."""
    r = 5.0 / kv[0] + 10.0 / kv[1] + 5.0 / kv[2]
    return 30.0 / r


def run(name, npf_kw, tvk_p2, tvk_p3=None):
    ws = scratch("HSS04", "ev_tvk_" + name)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=3, perioddata=[(1.0, 1, 1.0)] * 3)
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-12, rcloserecord=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="ev", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=1, ncol=1, delr=1.0, delc=1.0, top=30.0, botm=[20.0, 10.0, 0.0])
    flopy.mf6.ModflowGwfic(gwf, strt=30.0)
    npf = flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, **npf_kw)
    per = {1: tvk_p2}
    if tvk_p3:
        per[2] = tvk_p3
    flopy.mf6.ModflowUtltvk(npf, print_input=True, perioddata=per)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 30.0], [(2, 0, 0), 0.0]])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="ev.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    run_mf6(ws)
    cbc = flopy.utils.CellBudgetFile(ws / "ev.cbc", precision="double")
    q = []
    for kper in range(3):
        chd = cbc.get_data(text="CHD", kstpkper=(0, kper))[0]
        q.append(float(chd["q"][0]))          # inflow at the top fixed head = flow down the column
    clean_binaries(ws)
    return q


mid = (1, 0, 0)
cases = [
    ("a_no_k33_in_npf__tvk_K", dict(k=1.0), [[mid, "K", 10.0]],
     "NPF has K only (K33 defaults to K = 1). TVK changes K of the middle cell to 10."),
    ("b_k33_absolute__tvk_K", dict(k=1.0, k33=0.1), [[mid, "K", 10.0]],
     "NPF has K = 1 and K33 = 0.1 (absolute). TVK changes K of the middle cell to 10; K33 is not listed."),
    ("c_k33overk__tvk_K", dict(k=1.0, k33=0.1, k33overk=True), [[mid, "K", 10.0]],
     "NPF has K = 1 and K33OVERK with ratio 0.1. TVK changes K of the middle cell to 10; K33 is not listed."),
    ("d_k33_absolute__tvk_K_and_K33", dict(k=1.0, k33=0.1), [[mid, "K", 10.0], [mid, "K33", 10.0]],
     "NPF has K = 1 and K33 = 0.1 (absolute). TVK sets K = 10 and K33 = 10 in the middle cell (the intent)."),
    ("e_k33overk__tvk_K_and_K33_absolute", dict(k=1.0, k33=0.1, k33overk=True), [[mid, "K", 10.0], [mid, "K33", 10.0]],
     "NPF has K33OVERK (ratio 0.1). TVK sets K = 10 and K33 = 10, meant as an absolute value."),
    ("f_k33overk__tvk_K_and_K33_ratio1", dict(k=1.0, k33=0.1, k33overk=True), [[mid, "K", 10.0], [mid, "K33", 1.0]],
     "NPF has K33OVERK (ratio 0.1). TVK sets K = 10 and K33 = 1 (a ratio)."),
]
out = ["TVK evidence, MF6 6.8.1. Column of 3 cells, 30 m head drop between the centres of the top and bottom cell.",
       "Flow down the column (m3/d) in period 1 (before), period 2 (middle cell changed) and period 3 (a further",
       "change in the top cell only: its K -> 2, K33 not listed; the middle cell is not listed again).",
       "",
       f"hand values: before {hand([0.1, 0.1, 0.1]):.6f};  middle Kv stays 0.1 -> {hand([0.1, 0.1, 0.1]):.6f};  "
       f"middle Kv = 10 -> {hand([0.1, 10, 0.1]):.6f};  middle Kv = 100 -> {hand([0.1, 100, 0.1]):.6f};  "
       f"middle Kv = 1 (K33 = K, case a period 1) -> {hand([1, 1, 1]):.6f}; middle 10 of 1 -> {hand([1, 10, 1]):.6f}",
       ""]
res = {}
for name, kw, p2, desc in cases:
    p3 = [[(0, 0, 0), "K", 2.0]]
    q = run(name, kw, p2, p3)
    res[name] = q
    out.append(f"{name}\n    {desc}\n    flow: before {q[0]:.6f}   after the change {q[1]:.6f}   period 3 {q[2]:.6f}")
out += ["",
        "Reading:",
        " a: with NO K33 in NPF (listing: 'K33 not provided. Setting K33 = K.') a TVK change of K still leaves the",
        "    vertical flow exactly unchanged: K33 is a copy of K made when NPF is read and does not follow K.",
        " b, c: the same with K33 in NPF, absolute or as a ratio (under K33OVERK the ratio is not re-applied).",
        "    So a TVK change of K alone never changes the vertical conductance in MF6 6.8.1.",
        " d: K and K33 both listed gives the intended flow (hand value for Kv 0.1, 10, 0.1).",
        " e: under K33OVERK a K33 entry of TVK is read as a ratio and multiplied by the new K (10 x 10 = 100).",
        " f: under K33OVERK the ratio 1 gives the intent.",
        " period 3: the middle cell is not listed again and keeps its changed values; a TVK change stays until it is",
        "    changed again (a later PERIOD block does not undo it, unlike the list of a stress package).",
        " (Horizontal flow: with no K22 in NPF a TVK change of K acts in both horizontal directions; with K22 in NPF",
        "  the y direction keeps the old K22. Checked separately on a row of 3 cells: 150 -> 272.73 and 150 -> 150.)",
        ]
assert abs(res["a_no_k33_in_npf__tvk_K"][1] - res["a_no_k33_in_npf__tvk_K"][0]) < 1e-9
assert abs(res["a_no_k33_in_npf__tvk_K"][0] - hand([1, 1, 1])) < 1e-6
assert abs(res["b_k33_absolute__tvk_K"][1] - res["b_k33_absolute__tvk_K"][0]) < 1e-9
assert abs(res["c_k33overk__tvk_K"][1] - res["c_k33overk__tvk_K"][0]) < 1e-9
assert abs(res["d_k33_absolute__tvk_K_and_K33"][1] - hand([0.1, 10, 0.1])) < 1e-6
assert abs(res["e_k33overk__tvk_K_and_K33_absolute"][1] - hand([0.1, 100, 0.1])) < 1e-6
assert abs(res["f_k33overk__tvk_K_and_K33_ratio1"][1] - hand([0.1, 10, 0.1])) < 1e-6
(HERE / "ev_tvk_k33.txt").write_text("\n".join(out) + "\n")
print("\n".join(out))

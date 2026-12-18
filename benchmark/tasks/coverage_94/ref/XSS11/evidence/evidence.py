"""XSS11 - minimal evidence models for the two mf6_behavior traps (MF6 6.8.1).

E1  TVK with the NPF option K33OVERK: a TVK change of K alone leaves K33 at its old absolute value; a K33 entry in
    TVK is read as the ratio K33/K.
E2  LAK computes the lake-to-cell conductance once at the start: a TVK change of K33 in the connected cell changes
    the cell-to-cell conductance below the cell centre but not the lake connection above it.

    python evidence.py      -> evidence.txt (numbers of MF6 next to the hand calculation)
"""
import sys
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, scratch, run_mf6, clean_binaries  # noqa: E402

OUT = []


def say(s=""):
    print(s); OUT.append(s)


def base(ws, nper, nlay, top, botm, k, ratio=None):
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, 1, 1.0)] * nper)
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11, rcloserecord=[1e-10, "strict"], linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="ev")
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=1, delr=10.0, delc=10.0, top=top, botm=botm)
    if ratio is None:                       # K33 not given at all
        npf = flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k)
    else:
        npf = flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33overk=True, k33=ratio)
    flopy.mf6.ModflowGwfic(gwf, strt=top)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="ev.cbc", head_filerecord="ev.hds", saverecord=[("BUDGET", "ALL"), ("HEAD", "ALL")])
    return sim, gwf, npf


def e1():
    say("E1  TVK and K33OVERK (column of 3 cells, 10 ft thick, area 100 ft2, K = 1 ft/d, K33/K = 0.1; heads 10 and 0 ft")
    say("    fixed in the top and bottom cell). Vertical flow = 10 ft * 100 ft2 / (5/K33_1 + 10/K33_2 + 5/K33_3).")
    ws = scratch("XSS11", "evidence/e1")
    sim, gwf, npf = base(ws, 4, 3, 30.0, [20.0, 10.0, 0.0], 1.0, 0.1)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [((0, 0, 0), 10.0), ((2, 0, 0), 0.0)]}, save_flows=True)
    c = (1, 0, 0)
    npf.tvk.initialize(filename="ev.tvk", perioddata={1: [(c, "K", 0.01)],                 # period 2: K only
                                                      2: [(c, "K33", 1.0)],               # period 3: K33 = 1.0
                                                      3: [(c, "K33", 0.01)]})             # period 4: K33 = 0.01
    sim.write_simulation(silent=True); run_mf6(ws)
    cb = flopy.utils.CellBudgetFile(str(ws / "ev.cbc"))
    q = [float(r["q"][r["q"] > 0].sum()) for r in cb.get_data(text="CHD")]
    hand = lambda k33: 10.0 * 100.0 / (5 / 0.1 + 10 / k33 + 5 / 0.1)
    rows = [("1 as built (K33_2 = 0.1)", q[0], hand(0.1)),
            ("2 TVK: K = 0.01 only", q[1], hand(0.1)),
            ("3 TVK: K33 = 1.0 (a ratio: K33_2 = 0.01)", q[2], hand(0.01)),
            ("4 TVK: K33 = 0.01 (read as ratio: K33_2 = 1e-4)", q[3], hand(1e-4))]
    for name, mf, h in rows:
        say(f"    period {name:48s} MF6 {mf:12.6f} ft3/d   hand {h:12.6f}")
        assert abs(mf - h) < 1e-6 * max(h, 1e-3)
    say("    -> the K change of period 2 does not touch the vertical flow (K33 keeps the absolute value 0.1 that the")
    say("       ratio gave when NPF was read; had K33 followed K, the flow would be %.6f)." % hand(0.001))
    say("    -> a K33 entry in TVK is a ratio when NPF uses K33OVERK (periods 3 and 4).")
    say()
    clean_binaries(ws)


def e2():
    say("E2  LAK conductance and TVK (lake held at stage 105 ft above one column: cell 1 = 2 ft thick, K33 = 0.5 ft/d;")
    say("    cell 2 = 10 ft thick, K33 = 5 ft/d, head fixed at 99 ft; area 100 ft2; no lakebed (bedleak = DNODATA)).")
    say("    Seepage = 6 ft * 100 ft2 / (R_lake-to-cell + R_cell-1-lower-half + 5 ft/5 ft/d).")
    res = {}
    for tag, tvk, k1 in (("tvk", True, 1.0), ("from_start", False, 0.01)):
        ws = scratch("XSS11", f"evidence/e2_{tag}")
        sim, gwf, npf = base(ws, 2, 2, 100.0, [98.0, 88.0], [k1, 10.0], [1.0 if not tvk else 0.5, 0.5])
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [((1, 0, 0), 99.0)]})
        flopy.mf6.ModflowGwflak(gwf, nlakes=1, packagedata=[(0, 105.0, 1)], print_input=True,
                                connectiondata=[(0, 0, (0, 0, 0), "VERTICAL", 3.0e30, 0.0, 0.0, 0.0, 0.0)],
                                perioddata={0: [(0, "STATUS", "CONSTANT"), (0, "STAGE", 105.0)]},
                                budget_filerecord="ev.lak.cbc", pname="lak")
        if tvk:
            npf.tvk.initialize(filename="ev.tvk", perioddata={1: [((0, 0, 0), "K", 0.01), ((0, 0, 0), "K33", 1.0)]})
        sim.write_simulation(silent=True); run_mf6(ws)
        lb = flopy.utils.CellBudgetFile(str(ws / "ev.lak.cbc"))
        res[tag] = [-float(r["q"].sum()) for r in lb.get_data(text="GWF")]
        clean_binaries(ws)
    r = lambda up, low: 6.0 * 100.0 / (1.0 / up + 1.0 / low + 5.0 / 5.0)
    say(f"    period 1, silt as built (K33 = 0.5)           MF6 {res['tvk'][0]:10.5f} ft3/d   hand 600/(2+2+1) = {r(0.5, 0.5):10.5f}")
    say(f"    period 2, TVK K = 0.01, K33 = 1.0 (ratio)     MF6 {res['tvk'][1]:10.5f} ft3/d   hand with the full 2 ft at 0.01: "
        f"600/(100+100+1) = {r(0.01, 0.01):.5f};  with the upper half still at 0.5: 600/(2+100+1) = {r(0.5, 0.01):.5f}")
    say(f"    same cell with K = K33 = 0.01 in NPF from the start: MF6 {res['from_start'][0]:10.5f} ft3/d")
    assert abs(res["tvk"][0] - r(0.5, 0.5)) < 1e-4 and abs(res["tvk"][1] - r(0.5, 0.01)) < 1e-4
    assert abs(res["from_start"][0] - r(0.01, 0.01)) < 1e-4
    say("    -> after the TVK change the lake still uses the conductance A*K33/(thickness/2) of the old K33; only the")
    say("       lower half of the cell (cell-to-cell conductance) carries the new value: %.1f %% too much seepage here." %
        (100 * (r(0.5, 0.01) / r(0.01, 0.01) - 1)))
    say("       (gwf-lak.f90, lak_read_initial_attr: SATCOND is computed once and the pointers to NPF K are dropped.)")
    say()


def e3():
    say("E3  (side check of a lead, not used by the task) the column of E1 with K = 1 ft/d and no K33 in the NPF file;")
    say("    TVK sets K = 0.01 in the middle cell in period 2.")
    ws = scratch("XSS11", "evidence/e3")
    sim, gwf, npf = base(ws, 2, 3, 30.0, [20.0, 10.0, 0.0], 1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [((0, 0, 0), 10.0), ((2, 0, 0), 0.0)]}, save_flows=True)
    npf.tvk.initialize(filename="ev.tvk", perioddata={1: [((1, 0, 0), "K", 0.01)]})
    sim.write_simulation(silent=True); run_mf6(ws)
    cb = flopy.utils.CellBudgetFile(str(ws / "ev.cbc"))
    q = [float(r["q"][r["q"] > 0].sum()) for r in cb.get_data(text="CHD")]
    say(f"    period 1 MF6 {q[0]:.6f} ft3/d (hand 1000/20 = 50);  period 2 MF6 {q[1]:.6f} ft3/d "
        f"(K33 following K would give {1000 / (5 + 1000 + 5):.6f}, K33 unchanged gives 50)")
    say("    -> %s" % ("also without K33 in the NPF file a TVK change of K alone leaves the vertical conductance unchanged."
                       if abs(q[1] - 50.0) < 1e-6 else "without K33 in the NPF file the vertical conductance follows a TVK change of K."))
    say()
    clean_binaries(ws)


if __name__ == "__main__":
    e1(); e2(); e3()
    (Path(__file__).parent / "evidence.txt").write_text("\n".join(OUT) + "\n")

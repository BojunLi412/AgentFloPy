"""Evidence models for the three TVK / TVS traps of XSS09 (MF6 6.8.1), on a small DISU grid.

A column of 3 cells (10 x 10 m in plan, each 10 m thick, DISU nodes 1-3 from the top).
  A  TVK: K of the middle cell 1 -> 100 m/d at the start of period 2, with and without a K33 entry; fixed heads in
     the top and bottom cell; the flow down the column shows whether the vertical conductance changed.
  B  TVS: closed column (no boundary), SY of the middle cell 0.05 -> 1.0 at the start of period 2;
       B1  the STO file has a PERIOD block for period 1 only, or one for every period;
       B2  default (storage change integration) against DISABLE_STORAGE_CHANGE_INTEGRATION.
Run:  python ev_tvk_tvs_disu.py     -> writes ev_tvk_tvs_disu.txt
"""
import sys
from pathlib import Path
import numpy as np
import flopy
from flopy.utils.gridutil import get_disu_kwargs

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, scratch, run_mf6, clean_binaries

HERE = Path(__file__).resolve().parent


def base(name, nper, newton):
    ws = scratch("XSS09", "ev_" + name)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, 1, 1.0)] * nper)
    flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB", outer_dvclose=1e-8, inner_dvclose=1e-10,
                         rcloserecord=1e-10, outer_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="ev", save_flows=True,
                               newtonoptions="NEWTON UNDER_RELAXATION" if newton else None)
    kw = get_disu_kwargs(3, 1, 1, np.array([10.0]), np.array([10.0]), 30.0, np.array([20.0, 10.0, 0.0]))
    flopy.mf6.ModflowGwfdisu(gwf, **kw)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="ev.hds", budget_filerecord="ev.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    return ws, sim, gwf


def case_tvk(name, with_k33):
    ws, sim, gwf = base(name, 2, False)
    flopy.mf6.ModflowGwfic(gwf, strt=30.0)
    npf = flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0, k33=0.1)
    rows = [((1,), "K", 100.0)] + ([((1,), "K33", 100.0)] if with_k33 else [])
    flopy.mf6.ModflowUtltvk(npf, perioddata={1: rows})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0,), 30.0], [(2,), 0.0]])
    sim.write_simulation(silent=True)
    run_mf6(ws)
    cb = flopy.utils.CellBudgetFile(ws / "ev.cbc", precision="double")
    q = [float(cb.get_data(text="CHD", kstpkper=(0, k))[0]["q"][0]) for k in range(2)]
    clean_binaries(ws)
    return q


def case_tvs(name, sto_blocks, disable, h0):
    ws, sim, gwf = base(name, 3, True)
    flopy.mf6.ModflowGwfic(gwf, strt=h0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=1.0, k33=1.0)
    sto = flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=0.05, transient={k: True for k in sto_blocks})
    flopy.mf6.ModflowUtltvs(sto, print_input=True, disable_storage_change_integration=disable,
                            perioddata={1: [((1,), "SY", 1.0)]})
    sim.write_simulation(silent=True)
    run_mf6(ws)
    h = flopy.utils.HeadFile(ws / "ev.hds").get_alldata().reshape(3, 3)       # (time, node)
    n = (ws / "ev.lst").read_text().count("TVS package: Setting")
    clean_binaries(ws)
    return h, n


out = ["TVK / TVS evidence on a DISU column of 3 cells (MF6 6.8.1).", ""]
qa, qb = case_tvk("tvk_k_only", False), case_tvk("tvk_k_and_k33", True)
hand = lambda kv: 30.0 * 100.0 / (5.0 / 0.1 + 10.0 / kv + 5.0 / 0.1)
out += ["A. TVK, middle cell K 1 -> 100 m/d (K33 of all cells 0.1 m/d in NPF); flow down the column, m3/d:",
        f"   K only        : before {qa[0]:.4f}   after {qa[1]:.4f}      (hand value with the old K33: {hand(0.1):.4f})",
        f"   K and K33     : before {qb[0]:.4f}   after {qb[1]:.4f}      (hand value with K33 = 100: {hand(100.0):.4f})",
        "   A TVK change of K does not change the vertical conductance; K33 has to be listed.", ""]
assert abs(qa[1] - qa[0]) < 1e-9 and abs(qb[1] - hand(100.0)) < 1e-4

h1, n1 = case_tvs("tvs_sto_p1", (0,), False, 14.0)
h2, n2 = case_tvs("tvs_sto_all", (0, 1, 2), False, 14.0)
out += ["B1. TVS, closed column, water level 14 m (middle cell, 10-20 m, holds 4 m of water at SY 0.05);",
        "    SY of the middle cell 0.05 -> 1.0 at the start of period 2. Head of the middle cell after periods 1, 2, 3:",
        f"   STO PERIOD block for period 1 only : {h1[0, 1]:.4f}  {h1[1, 1]:.4f}  {h1[2, 1]:.4f}   'TVS package: Setting' lines: {n1}",
        f"   STO PERIOD block in every period   : {h2[0, 1]:.4f}  {h2[1, 1]:.4f}  {h2[2, 1]:.4f}   'TVS package: Setting' lines: {n2}",
        "   Without a PERIOD block of its own in the STO file for that period the TVS change is skipped silently",
        "   (gwf-sto.f90, sto_rp: 'if (this%iper /= kper) return' stands before 'call this%tvs%rp()').", ""]
assert n1 == 0 and abs(h1[1, 1] - 14.0) < 1e-6 and n2 >= 1 and h2[1, 1] < 10.5

h3, n3 = case_tvs("tvs_disabled", (0, 1, 2), True, 14.0)
out += ["B2. The same change with storage change integration (default) and without:",
        f"   default  : head of the middle cell {h2[0, 1]:.4f} -> {h2[1, 1]:.4f}  (0.05 x 4 m of water = 0.2 m in a void of SY 1: level 10.2 m;",
        "              the water is kept, the new pore space is empty)",
        f"   disabled : head of the middle cell {h3[0, 1]:.4f} -> {h3[1, 1]:.4f}  (the level is kept: the cell now holds 4 m of water, 3.8 m of it new)",
        ]
assert abs(h2[1, 1] - 10.2) < 0.02 and abs(h3[1, 1] - 14.0) < 1e-6
(HERE / "ev_tvk_tvs_disu.txt").write_text("\n".join(out) + "\n")
print("\n".join(out))

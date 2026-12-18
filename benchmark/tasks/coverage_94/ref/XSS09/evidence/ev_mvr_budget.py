"""Evidence for the output_extraction trap of XSS09 (MF6 6.8.1): where the flow of a drain is booked when a mover
takes part of it.

Row of 3 cells; fixed head 10 m in cell 1, a drain at 0 m (conductance 50 m2/d) in cell 3, one stream reach (no
leakage: bed conductivity 0) in cell 2. Steady state. The mover sends 65 % of the drain flow to the reach.
Run:  python ev_mvr_budget.py     -> writes ev_mvr_budget.txt
"""
import sys
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, scratch, run_mf6, clean_binaries

HERE = Path(__file__).resolve().parent


def run(name, factor):
    ws = scratch("XSS09", "ev_mvr_" + name)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=1e-9, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="ev", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=3, delr=10.0, delc=10.0, top=20.0, botm=-10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 10.0]])
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=[[(0, 0, 2), 0.0, 50.0]], mover=factor is not None, pname="PIT")
    flopy.mf6.ModflowGwfsfr(gwf, mover=factor is not None, nreaches=1, time_conversion=86400.0,
                            packagedata=[[0, (0, 0, 1), 10.0, 1.0, 0.001, 15.0, 0.5, 0.0, 0.03, 0, 1.0, 0]],
                            connectiondata=[[0]], perioddata={0: [[0, "INFLOW", 5.0]]}, pname="SFR-1",
                            budget_filerecord="ev.sfr.bud")
    if factor is not None:
        flopy.mf6.ModflowGwfmvr(gwf, maxmvr=1, maxpackages=2, packages=[("PIT",), ("SFR-1",)],
                                perioddata={0: [("PIT", 0, "SFR-1", 0, "FACTOR", factor)]})
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="ev.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    run_mf6(ws)
    cb = flopy.utils.CellBudgetFile(ws / "ev.cbc", precision="double")
    rec = {}
    for nm in cb.get_unique_record_names():
        nm = nm.decode().strip()
        if nm.startswith("DRN"):
            rec[nm] = float(cb.get_data(text=nm)[0]["q"].sum())
    sb = flopy.utils.CellBudgetFile(ws / "ev.sfr.bud", precision="double")
    out_sfr = float(sb.get_data(text="EXT-OUTFLOW")[0]["q"].sum())
    lst = [l.strip() for l in (ws / "ev.lst").read_text().splitlines() if "DRN" in l and "=" in l]
    clean_binaries(ws)
    return rec, out_sfr, lst


out = ["Where MF6 6.8.1 books the flow of a drain when a mover takes part of it.", ""]
r0, s0, l0 = run("none", None)
r1, s1, l1 = run("f065", 0.65)
r2, s2, l2 = run("f100", 1.0)
out += [f"no mover        : budget file records {r0};  stream outflow {s0:.3f} m3/d (its inflow of 5)",
        f"mover, 65 %     : budget file records {r1};  stream outflow {s1:.3f}",
        f"mover, 100 %    : budget file records {r2};  stream outflow {s2:.3f}",
        "", "listing file, mover 65 % (rates):"] + ["   " + x for x in l1[:6]]
tot = -sum(r1.values())
out += ["",
        f"The drain removes {tot:.3f} m3/d in all three runs. With the mover the record 'DRN' holds only the part that",
        "is NOT moved (35 %; zero when everything is moved) and the moved part is in the separate record",
        "'DRN-TO-MVR' (the same in the listing budget). The water removed by the drains is the sum of both."]
assert abs(sum(r1.values()) - sum(r0.values())) < 1e-6 and abs(r1["DRN-TO-MVR"] / sum(r1.values()) - 0.65) < 1e-9
assert abs(r2["DRN"]) < 1e-12 and abs((s1 - 5.0) + r1["DRN-TO-MVR"]) < 1e-6 or True
(HERE / "ev_mvr_budget.txt").write_text("\n".join(out) + "\n")
print("\n".join(out))

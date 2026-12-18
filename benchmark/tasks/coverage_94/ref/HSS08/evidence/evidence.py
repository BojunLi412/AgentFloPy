"""HSS08: minimal evidence models for the MF6 6.8.1 behaviour the task depends on.
Run:  python evidence.py   -> prints the numbers and writes evidence_result.txt
 A. TVK + XT3D: a TVK change of K alone leaves K22 (and K33) at the old value, also when K22 / K33 were never
    given in NPF (NPF copies K into K22 and K33 when it reads its input). The standard formulation ignores K22
    when it was not given, so there K alone is enough; XT3D always uses the K22 / K33 arrays.
 B. STO ICONVERT defaults to 0: with NPF ICELLTYPE = 1 the transmissivity follows the head but the storage stays
    confined (SS only) and SY is not used.
 C. Array-based EVT: when SURFACE and DEPTH are not in the period block MF6 uses SURFACE = 0 and DEPTH = 0
    (flopy writes surface = 0 and depth = 1 when its arguments are left out).
 D. TAS: a time step gets the time-weighted average of the series over the step (STEPWISE and LINEAR);
    LINEAREND is not accepted; a STEPWISE series must still have a record at or after the end of the run."""
import sys, subprocess
from pathlib import Path
import numpy as np
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import *  # noqa
import flopy
OUT = []


def say(*a):
    s = " ".join(str(x) for x in a); print(s); OUT.append(s)


def chd_flow(ws, kper):
    lst = flopy.utils.Mf6ListBudget(str(ws / "m.lst"))
    inc = lst.get_incremental()
    return float(inc["CHD_IN"][kper])


# ---------------------------------------------------------------- A. TVK with and without XT3D
def model_a(direction, xt3d, names, nlay=1):
    ws = scratch("HSS08", f"ev_a_{direction}_{int(xt3d)}_{'_'.join(names)}")
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0)] * 2)
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m")
    if direction == "x":
        nl, nr, nc = 1, 1, 5
    elif direction == "y":
        nl, nr, nc = 1, 5, 1
    else:
        nl, nr, nc = 5, 1, 1
    flopy.mf6.ModflowGwfdis(gwf, nlay=nl, nrow=nr, ncol=nc, delr=10.0, delc=10.0, top=10.0,
                            botm=[10.0 - 10.0 * (i + 1) for i in range(nl)])
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    npf = flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, xt3doptions="xt3d" if xt3d else None)
    cells = [(k, i, j) for k in range(nl) for i in range(nr) for j in range(nc)]
    flopy.mf6.ModflowUtltvk(npf, perioddata={1: [(c, nm, 0.1) for nm in names for c in cells]})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[(cells[0], 11.0), (cells[-1], 10.0)])
    flopy.mf6.ModflowGwfoc(gwf, printrecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True); run_mf6(ws)
    return chd_flow(ws, 0), chd_flow(ws, 1)


say("A. TVK lowers K from 10 to 0.1 in every cell at the start of period 2; flow between two CHD cells (m3/d)")
for direction in ("x", "y", "z"):
    for xt3d in (False, True):
        for names in (["K"], ["K", "K22"], ["K", "K22", "K33"]):
            q1, q2 = model_a(direction, xt3d, names)
            say(f"   flow along {direction}, {'XT3D    ' if xt3d else 'standard'}, TVK gives {'+'.join(names):10s}: "
                f"period 1 {q1:9.4f}  period 2 {q2:9.4f}  ratio {q2 / q1:.4f}")


# ---------------------------------------------------------------- B. STO ICONVERT
def model_b(iconvert):
    ws = scratch("HSS08", f"ev_b_{iconvert}")
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 10, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=1.0)
    kw = {} if iconvert is None else {"iconvert": iconvert}
    flopy.mf6.ModflowGwfsto(gwf, ss=1e-5, sy=0.2, transient={0: True}, **kw)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=0.001)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True); run_mf6(ws)
    return float(flopy.utils.HeadFile(str(ws / "m.hds")).get_data()[0, 0, 0])


say("B. one convertible cell (ICELLTYPE 1), SY 0.2, SS 1e-5, recharge 1 mm/d for 10 d, start head 5.0 (top 10):")
say(f"   ICONVERT not given (flopy default 0): head {model_b(None):.4f}   (5 + 0.01 / (1e-5 x 10) = 105: SY unused)")
say(f"   ICONVERT 1:                           head {model_b(1):.4f}   (5 + 0.01 / (0.2 + 5e-5) = 5.05)")


# ---------------------------------------------------------------- C. EVTA defaults
def model_c(lines):
    ws = scratch("HSS08", "ev_c")
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0e-4, 1, 1.0)])     # one very short step: heads stay at STRT
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=3, delr=10.0, delc=10.0, top=60.0, botm=-10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=[50.0, 0.5, -0.25])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=1.0e-9)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, sy=0.2, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfevta(gwf, rate=0.002, surface=0.0, depth=1.0, save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="m.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    (ws / "m.evta").write_text("BEGIN options\n  READASARRAYS\n  SAVE_FLOWS\nEND options\n\nBEGIN period 1\n" + lines + "END period 1\n")
    run_mf6(ws)
    q = flopy.utils.CellBudgetFile(str(ws / "m.cbc"), precision="double").get_data(text="EVTA")[0]["q"]
    return -q / 100.0


say("C. EVTA with only RATE 0.002 in the period block (no SURFACE, no DEPTH); heads 50, 0.5 and -0.25 m:")
say("   ET flux (m/d) =", np.round(model_c("  RATE\n    CONSTANT 0.002\n"), 6),
    "-> SURFACE = 0 (full rate for any head above elevation 0) and DEPTH = 0 (nothing below it)")
say("   same with DEPTH CONSTANT 1.0 in the block: ET flux =",
    np.round(model_c("  RATE\n    CONSTANT 0.002\n  DEPTH\n    CONSTANT 1.0\n"), 6), "(0.75 x rate at 0.25 m below the surface)")
say("   flopy's ModflowGwfevta writes surface = 0.0, rate = 0.001 and depth = 1.0 when the arguments are left out.")


# ---------------------------------------------------------------- D. TAS value of a time step
def model_d(method, closing=True):
    ws = scratch("HSS08", "ev_d")
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(8.0, 2, 1.0)])          # two steps of 4 d
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=2, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 5.0)])
    rch = flopy.mf6.ModflowGwfrcha(gwf, recharge="TIMEARRAYSERIES r", save_flows=True)
    tas = {0.0: 0.001, 3.0: 0.005}
    if closing:
        tas[8.0] = 0.005
    rch.tas.initialize(filename="m.tas", tas_array=tas, time_series_namerecord="r", interpolation_methodrecord=method)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="m.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    p = subprocess.run([str(MF6)], cwd=str(ws), capture_output=True, text=True)
    if "Normal termination" not in p.stdout:
        err = [x.strip() for x in p.stdout.splitlines() if x.strip()][-12:]
        return "MF6 stops: " + " | ".join(e for e in err if "rror" in e or "nknown" in e or "ntegration" in e)[:200]
    c = flopy.utils.CellBudgetFile(str(ws / "m.cbc"), precision="double")
    return [round(float(r["q"][1]) / 100.0, 6) for r in c.get_data(text="RCHA")]


say("D. TAS records 0.001 at t = 0, 0.005 at t = 3 (and 0.005 at t = 8); two time steps 0-4 d and 4-8 d; recharge flux:")
say("   STEPWISE :", model_d("stepwise"), " (step 1 = (3 x 0.001 + 1 x 0.005) / 4 = 0.002: the time-weighted average)")
say("   LINEAR   :", model_d("linear"), " (step 1 = average of the interpolated line over the step = (3 x 0.003 + 1 x 0.005) / 4 = 0.0035)")
say("   LINEAREND:", model_d("linearend"))
say("   STEPWISE without a record at or after the end of the run:", model_d("stepwise", closing=False))
(Path(__file__).parent / "evidence_result.txt").write_text("\n".join(OUT) + "\n")
for d in (DRAFT / "scratch" / "HSS08").glob("ev_*"):
    clean_binaries(d)

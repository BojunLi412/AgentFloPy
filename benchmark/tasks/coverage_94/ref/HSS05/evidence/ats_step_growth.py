"""Evidence for the second mf6_behavior trap of HSS05 (MF6 6.8.1): adaptive time stepping is not accuracy controlled.

ats.f90 / NumericalSolution.f90 (sln_dt): after every step the solution proposes the next step length from the
number of outer iterations only - fewer than OUTER_MAXIMUM/3: step * DTADJ; more than 2/3: step / DTADJ - limited by
DTMAX; a step is cut (DTFAILADJ) only when it fails to converge.  Nothing looks at how fast heads or boundary
values change.  NSTP and TSMULT of TDIS are ignored in an ATS period.

Minimal model: a confined strip (1 x 200 cells of 10 ft, T = 1000 ft2/h, S = 2e-3), a prescribed head at the left
end that rises 20 ft between hour 10 and hour 12 and falls back by hour 16 (time series), 48 h.  ATS with
DT0 = 0.05 h, DTADJ = 2 and (a) DTMAX = 0.1 h, (b) DTMAX = 48 h.
Run:  python ats_step_growth.py   -> prints and writes ats_step_growth.txt
"""
import sys
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, scratch, run_mf6, clean_binaries


def run(dtmax, name):
    ws = scratch("HSS05", name)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=str(MF6), verbosity_level=0)
    tdis = flopy.mf6.ModflowTdis(sim, time_units="hours", nper=1, perioddata=[(48.0, 480, 1.0)])   # NSTP = 480 is ignored
    flopy.mf6.ModflowUtlats(tdis, maxats=1, perioddata=[(0, 0.05, 1e-5, dtmax, 2.0, 5.0)])
    flopy.mf6.ModflowIms(sim, outer_maximum=100, outer_dvclose=1e-8, inner_dvclose=1e-9)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="ev")
    flopy.mf6.ModflowGwfdis(gwf, length_units="feet", nlay=1, nrow=1, ncol=200, delr=10.0, delc=10.0, top=0.0, botm=-100.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=2e-5, transient={0: True})
    ts = {"filename": "b.ts", "time_series_namerecord": "h", "interpolation_methodrecord": "linearend",
          "timeseries": [(0.0, 10.0), (10.0, 10.0), (12.0, 30.0), (16.0, 10.0), (48.0, 10.0)]}
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), "h")], timeseries=ts)
    flopy.mf6.ModflowUtlobs(gwf, continuous={"h.csv": [("h30", "head", (0, 0, 30))]}, digits=10)
    flopy.mf6.ModflowGwfoc(gwf)
    sim.write_simulation(silent=True)
    run_mf6(ws)
    d = np.genfromtxt(ws / "h.csv", delimiter=",", names=True)
    clean_binaries(ws)
    return d["time"], d["H30"]


ta, ha = run(0.1, "ev_ats_a")
tb, hb = run(48.0, "ev_ats_b")
dtb = np.diff(np.concatenate([[0.0], tb]))
txt = ("ATS, DT0 = 0.05 h, DTADJ = 2; the boundary head rises 20 ft between hour 10 and 12 and is back by hour 16\n"
       f"(a) DTMAX = 0.1 h : {len(ta)} steps, peak head 300 ft from the boundary {ha.max():.3f} ft at hour {ta[np.argmax(ha)]:.2f}\n"
       f"(b) DTMAX = 48 h  : {len(tb)} steps (NSTP = 480 in TDIS is ignored), step lengths (h): "
       + ", ".join(f"{x:.2f}" for x in dtb) + "\n"
       f"    end times of the steps (h): " + ", ".join(f"{x:.2f}" for x in tb) + "\n"
       f"    peak head {hb.max():.3f} ft at hour {tb[np.argmax(hb)]:.2f}\n"
       "-> in (b) the step keeps doubling right through the flood wave (no step is shortened because the boundary\n"
       "   changes); the run ends with 'Normal termination' and the peak is "
       f"{ha.max() - hb.max():.2f} ft too low.\n")
print(txt)
Path(__file__).with_suffix(".txt").write_text(txt)

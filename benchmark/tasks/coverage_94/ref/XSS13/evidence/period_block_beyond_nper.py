"""Minimal evidence for mf6_behavior trap 2 of XSS13 (MF6 6.8.1): a stress-period block beyond NPER.

A 1 x 1 x 10 strip with fixed heads at both ends and a well of -50 in the middle whose data are in 'BEGIN period 2'
of the WEL file.
  case A  TDIS with 2 periods: the well pumps in period 2.
  case B  TDIS rewritten with 1 period, WEL file unchanged: normal termination, no error and no warning; the WEL term
          of the budget is 0."""
import sys
from pathlib import Path
import flopy
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
import common as C

OUT = [__doc__, ""]
for tag, nper in (("A", 2), ("B", 1)):
    ws = C.scratch("XSS13", "ev_per" + tag)
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=str(C.MF6))
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="m")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=10, delr=100.0, delc=100.0, top=50.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=40.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 40.0], [(0, 0, 9), 40.0]])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={1: [[(0, 0, 4), -50.0]]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="m.hds", saverecord=[("HEAD", "ALL")], printrecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    if nper == 1:   # what a hand edit of the TDIS file does: one period, everything else untouched
        (ws / "ev.tdis").write_text("BEGIN options\nEND options\nBEGIN dimensions\n  NPER 1\nEND dimensions\nBEGIN perioddata\n  1000000.0 1 1.0\nEND perioddata\n")
    C.run_mf6(ws)
    lst = (ws / "m.lst").read_text()
    wel = [l.split("=")[-1].split()[0] for l in lst[lst.rfind("OUT:"):].splitlines() if l.strip().startswith("WEL =")][0]
    msgs = [l.strip() for f in ("mfsim.lst", "m.lst") for l in (ws / f).read_text().splitlines() if ("WARNING" in l.upper() or "ERROR" in l.upper()) and "MAXIMUM NUMBER OF ERRORS" not in l]
    h = flopy.utils.HeadFile(str(ws / "m.hds")).get_data()[0, 0, 4]
    OUT.append(f"case {tag}: NPER = {nper}; normal termination; WEL out in the last budget = {wel}; head at the well cell = {h:.3f}; warnings or errors in the listing files: {msgs}")
    C.clean_binaries(ws)
txt = "\n".join(OUT)
print(txt)
(Path(__file__).resolve().parent / "period_block_beyond_nper.txt").write_text(txt + "\n")

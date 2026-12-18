"""Evidence for the second mf6_behavior trap of XSC08 (MF6 6.8.1): the period settings of UZF (as of the other
advanced packages) persist per cell. A cell that a later PERIOD block does not list keeps its previous infiltration
rate - the opposite of list-based packages such as WEL, where a new block replaces the whole list.

Two UZF cells of 100 m2, both with 0.1 m/d in period 1. Period 2 is meant to move all water to cell 1 (0.3 m/d) and to
switch cell 2 off. Prints the applied infiltration of both cells in both periods for the two ways of writing period 2."""
import shutil, tempfile
from pathlib import Path
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(block2):
    ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=2, perioddata=[(100.0, 10, 1.0), (100.0, 10, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-7, inner_dvclose=1e-8, outer_maximum=300)
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="NEWTON", save_flows=True)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=1, ncol=6, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=20.0)
    flopy.mf6.ModflowGwfic(g, strt=2.0)
    flopy.mf6.ModflowGwfsto(g, iconvert=1, sy=0.2, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 2.0], [(0, 0, 5), 2.0]])
    pk = [[0, (0, 0, 2), 1, -1, 0.5, 1.0, 0.05, 0.30, 0.10, 3.5], [1, (0, 0, 3), 1, -1, 0.5, 1.0, 0.05, 0.30, 0.10, 3.5]]
    pd = {0: [[0, 0.1, 0, 0, 0, 0, 0, 0], [1, 0.1, 0, 0, 0, 0, 0, 0]], 1: block2}
    flopy.mf6.ModflowGwfuzf(g, nuzfcells=2, ntrailwaves=15, nwavesets=100, packagedata=pk, perioddata=pd, budget_filerecord="u.bud")
    flopy.mf6.ModflowGwfoc(g, budget_filerecord="g.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, buf[-5:]
    b = flopy.utils.CellBudgetFile(ws / "u.bud", precision="double")
    q = [b.get_data(text="INFILTRATION", kstpkper=(9, k))[0]["q"].tolist() for k in (0, 1)]
    b.close()
    shutil.rmtree(ws, ignore_errors=True)
    return q


print("period 2 lists cell 1 (0.3 m/d) and cell 2 (0.0): m3/d in period 1 and 2:", run([[0, 0.3, 0, 0, 0, 0, 0, 0], [1, 0.0, 0, 0, 0, 0, 0, 0]]))
print("period 2 lists only cell 1 (0.3 m/d)            : m3/d in period 1 and 2:", run([[0, 0.3, 0, 0, 0, 0, 0, 0]]))

"""Evidence for the mf6_behavior trap of MSC01: a PERIOD block of a list-based stress package (WEL) replaces the
whole list. A well that is not repeated in the new block stops pumping. Minimal model: 1 layer, 2 wells, 2 periods;
period 2 lists only well B. Prints the WEL budget of each period."""
import shutil, tempfile
from pathlib import Path
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1, 1, 1), (1, 1, 1)])
flopy.mf6.ModflowIms(sim)
g = flopy.mf6.ModflowGwf(sim, modelname="m", save_flows=True)
flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=1, ncol=5, delr=100, delc=100, top=10, botm=0)
flopy.mf6.ModflowGwfnpf(g, k=10)
flopy.mf6.ModflowGwfic(g, strt=10)
flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 10.0]])
flopy.mf6.ModflowGwfwel(g, stress_period_data={0: [[(0, 0, 2), -5.0], [(0, 0, 4), -7.0]], 1: [[(0, 0, 4), -9.0]]})
flopy.mf6.ModflowGwfoc(g, budget_filerecord="m.cbc", saverecord=[("BUDGET", "ALL")])
sim.write_simulation(silent=True)
sim.run_simulation(silent=True)
cbc = flopy.utils.CellBudgetFile(ws / "m.cbc")
for kper in (0, 1):
    q = cbc.get_data(text="WEL", kstpkper=(0, kper))[0]
    print(f"period {kper + 1}: WEL entries {len(q)}, total {q['q'].sum():.1f}  (period 1 lists wells A -5 and B -7; period 2 lists only B -9)")
cbc.close()
shutil.rmtree(ws, ignore_errors=True)

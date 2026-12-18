"""Evidence for the mover behaviour used in XSC05 (MF6 6.8.1): water that the mover (MVR) takes from the last reach of
a stream does not appear in the SFR budget term EXT-OUTFLOW of that reach. EXT-OUTFLOW is zero and the water is in
the term TO-MVR; the receiving reach shows it as FROM-MVR.

Two separate one-reach streams in a 1 x 3 strip (bed conductivity 0, so no leakage): reach 1 gets 1000 m3/d of inflow
and the mover hands all of it to reach 2. Prints the SFR budget terms of both reaches."""
import shutil, tempfile
from pathlib import Path
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
flopy.mf6.ModflowIms(sim)
g = flopy.mf6.ModflowGwf(sim, modelname="m", save_flows=True)
flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=1, ncol=3, delr=100.0, delc=100.0, top=10.0, botm=0.0)
flopy.mf6.ModflowGwfnpf(g, k=10.0)
flopy.mf6.ModflowGwfic(g, strt=5.0)
flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 1), 5.0]])
pk = [[0, (0, 0, 0), 100.0, 5.0, 0.001, 9.0, 1.0, 0.0, 0.035, 0, 1.0, 0], [1, (0, 0, 2), 100.0, 5.0, 0.001, 8.0, 1.0, 0.0, 0.035, 0, 1.0, 0]]
flopy.mf6.ModflowGwfsfr(g, mover=True, time_conversion=86400.0, nreaches=2, packagedata=pk, connectiondata=[[0], [1]],
                        perioddata={0: [[0, "inflow", 1000.0]]}, budget_filerecord="m.sfr.bud", pname="sfr")
flopy.mf6.ModflowGwfmvr(g, maxmvr=1, maxpackages=1, packages=[["sfr"]], perioddata={0: [["sfr", 0, "sfr", 1, "FACTOR", 1.0]]})
flopy.mf6.ModflowGwfoc(g, budget_filerecord="m.cbc", saverecord=[("BUDGET", "ALL")])
sim.write_simulation(silent=True)
ok, buf = sim.run_simulation(silent=True, report=True)
assert ok, buf[-6:]
b = flopy.utils.CellBudgetFile(ws / "m.sfr.bud", precision="double")
for n in b.get_unique_record_names():
    q = b.get_data(text=n.decode().strip())[-1]["q"]
    if len(q) == 2:
        print("%-14s reach 1: %9.1f   reach 2: %9.1f  m3/d" % (n.decode().strip(), q[0], q[1]))
b.close()
shutil.rmtree(ws, ignore_errors=True)

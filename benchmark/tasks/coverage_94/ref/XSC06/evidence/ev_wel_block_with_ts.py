"""Evidence for the second mf6_behavior trap of XSC06 (MF6 6.8.1): a PERIOD block of the WEL package replaces the whole
list, also when a well takes its rate from a time series. The town well is entered in period 1 with the series name
town_q; a block for period 3 that lists only new wells removes the town well from period 3 on.

1 layer, CHD on one side, town well (series town_q = -100 m3/d) from period 1, a new well (-50 m3/d) from period 3.
Prints the total WEL flow of every period for a period-3 block with and without the town well."""
import shutil, tempfile
from pathlib import Path
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(repeat):
    ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=4, perioddata=[(10.0, 1, 1.0)] * 4)
    flopy.mf6.ModflowIms(sim)
    g = flopy.mf6.ModflowGwf(sim, modelname="m", save_flows=True)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=1, ncol=5, delr=100.0, delc=100.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(g, k=10.0)
    flopy.mf6.ModflowGwfic(g, strt=10.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 10.0]])
    spd = {0: [[(0, 0, 2), "town_q"]], 2: ([[(0, 0, 2), "town_q"]] if repeat else []) + [[(0, 0, 4), -50.0]]}
    flopy.mf6.ModflowGwfwel(g, maxbound=2, stress_period_data=spd,
                            timeseries={"filename": "m.wel.ts", "timeseries": [(0.0, -100.0), (40.0, -100.0)],
                                        "time_series_namerecord": "town_q", "interpolation_methodrecord": "stepwise"})
    flopy.mf6.ModflowGwfoc(g, budget_filerecord="m.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, buf[-6:]
    cb = flopy.utils.CellBudgetFile(ws / "m.cbc")
    q = [float(cb.get_data(text="WEL", kstpkper=(0, kper))[0]["q"].sum()) for kper in range(4)]
    cb.close()
    shutil.rmtree(ws, ignore_errors=True)
    return q


print("period-3 block repeats the town well:", run(True), "m3/d in periods 1-4")
print("period-3 block lists only the new well:", run(False), "m3/d in periods 1-4")

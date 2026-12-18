"""Evidence for the time-series behaviour used in XSC07 (MF6 6.8.1): a time series belongs to the package whose input
file names the TS6 file. Two packages may each have a series with the same name; they are independent. Changing the
series plant_q of one package (here: package "outfall") does not change what the other package ("intake") pumps.

Two WEL packages in one model, each with its own time-series file holding a series called plant_q:
intake.ts: -100 m3/d,  outfall.ts: +250 m3/d. Prints the rate of each package."""
import shutil, tempfile
from pathlib import Path
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 1, 1.0)])
flopy.mf6.ModflowIms(sim)
g = flopy.mf6.ModflowGwf(sim, modelname="m", save_flows=True)
flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=1, ncol=5, delr=10.0, delc=10.0, top=10.0, botm=0.0)
flopy.mf6.ModflowGwfnpf(g, k=10.0)
flopy.mf6.ModflowGwfic(g, strt=10.0)
flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 10.0]])
for name, cell, val in (("intake", (0, 0, 2), -100.0), ("outfall", (0, 0, 4), 250.0)):
    flopy.mf6.ModflowGwfwel(g, stress_period_data=[[cell, "plant_q"]], pname=name, filename=f"m.{name}.wel",
                            timeseries={"filename": f"{name}.ts", "timeseries": [(0.0, val), (10.0, val)],
                                        "time_series_namerecord": "plant_q", "interpolation_methodrecord": "stepwise"})
flopy.mf6.ModflowGwfoc(g, budget_filerecord="m.cbc", saverecord=[("BUDGET", "ALL")])
sim.write_simulation(silent=True)
ok, buf = sim.run_simulation(silent=True, report=True)
assert ok, buf[-6:]
cb = flopy.utils.CellBudgetFile(ws / "m.cbc")
for rec in cb.get_data(text="WEL", full3D=False):
    pass
for i, rec in enumerate(cb.get_data(text="WEL")):
    print("WEL package", ("intake", "outfall")[i], "uses its own series plant_q:", float(rec["q"][0]), "m3/d")
cb.close()
shutil.rmtree(ws, ignore_errors=True)

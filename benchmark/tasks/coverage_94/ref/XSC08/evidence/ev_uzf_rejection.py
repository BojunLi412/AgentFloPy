"""Evidence for the UZF behaviour used in XSC08 (MF6 6.8.1): infiltration applied to a UZF cell above its vertical
saturated conductivity VKS is rejected without any message (budget term REJ-INF) and leaves the model unless a mover
takes it. The UZF budget term INFILTRATION is the applied rate, not the accepted one; the same holds for the energy
terms of UZE.

Strip of 5 cells (100 m2 each), UZF in the middle cell, VKS 0.12 m/d, applied rate 0.20 m/d (20 m3/d) at 25 C.
Prints the UZF and UZE budget terms of the last time step: 12 m3/d reach the water table, 8 m3/d are rejected."""
import shutil, tempfile
from pathlib import Path
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(730.0, 73, 1.0)])
g = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="NEWTON", save_flows=True)
e = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
i1 = flopy.mf6.ModflowIms(sim, filename="f.ims", complexity="moderate", outer_dvclose=1e-7, inner_dvclose=1e-8, outer_maximum=300)
i2 = flopy.mf6.ModflowIms(sim, filename="e.ims", linear_acceleration="bicgstab", rcloserecord=[1.0, "strict"])
sim.register_ims_package(i1, ["gwf"]); sim.register_ims_package(i2, ["gwe"])
dis = dict(nlay=1, nrow=1, ncol=5, delr=10.0, delc=10.0, top=10.0, botm=0.0)
flopy.mf6.ModflowGwfdis(g, **dis)
flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=20.0, save_specific_discharge=True)
flopy.mf6.ModflowGwfic(g, strt=2.0)
flopy.mf6.ModflowGwfsto(g, iconvert=1, sy=0.2, ss=1e-5, transient={0: True})
flopy.mf6.ModflowGwfchd(g, auxiliary=["TEMPERATURE"], stress_period_data=[[(0, 0, 0), 2.0, 11.0], [(0, 0, 4), 2.0, 11.0]], pname="chd")
flopy.mf6.ModflowGwfuzf(g, nuzfcells=1, ntrailwaves=15, nwavesets=100, packagedata=[[0, (0, 0, 2), 1, -1, 0.5, 0.12, 0.05, 0.30, 0.10, 3.5]],
                        perioddata={0: [[0, 0.20, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]]}, budget_filerecord="gwf.uzf.bud", pname="uzf")
flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc", saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
flopy.mf6.ModflowGwedis(e, **dis)
flopy.mf6.ModflowGweic(e, strt=11.0)
flopy.mf6.ModflowGweadv(e)
flopy.mf6.ModflowGwecnd(e, ktw=0.58 * 86400, kts=2.5 * 86400)
flopy.mf6.ModflowGweest(e, porosity=0.30, heat_capacity_solid=840.0, density_solid=2650.0)
flopy.mf6.ModflowGwessm(e, sources=[("chd", "AUX", "TEMPERATURE")])
flopy.mf6.ModflowGweuze(e, flow_package_name="uzf", packagedata=[[0, 11.0]], uzeperioddata={0: [[0, "infiltration", 25.0]]},
                        budget_filerecord="gwe.uze.bud", pname="uze")
flopy.mf6.ModflowGweoc(e, temperature_filerecord="gwe.ucn", budget_filerecord="gwe.cbc", saverecord=[("TEMPERATURE", "LAST"), ("BUDGET", "LAST")])
flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
sim.write_simulation(silent=True)
ok, buf = sim.run_simulation(silent=True, report=True)
assert ok, buf[-6:]
for f, unit in (("gwf.uzf.bud", "m3/d"), ("gwe.uze.bud", "J/d")):
    b = flopy.utils.CellBudgetFile(ws / f, precision="double")
    print(f, {n.decode().strip(): float(f"{b.get_data(text=n.decode().strip())[-1]['q'].sum():.6g}") for n in b.get_unique_record_names()}, unit)
    b.close()
print("accepted energy by hand: 12 m3/d x 4.184e6 J/m3/K x 25 C = %.4g J/d" % (12 * 4.184e6 * 25))
shutil.rmtree(ws, ignore_errors=True)

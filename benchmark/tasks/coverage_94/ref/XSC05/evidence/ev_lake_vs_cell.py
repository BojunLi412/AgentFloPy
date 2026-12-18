"""Evidence for the second mf6_behavior trap of XSC05 (MF6 6.8.1): a LAK lake that sits on top of the grid (vertical
connections) is not a cell of the model. Its stage is written only to the LAK stage file (or LAK observations) and its
concentration only to the LKT concentration file (or LKT observations). The head file and the GWT concentration file
hold the values of the aquifer cell under the lake, which differ from the lake values by the head loss across the lake
bed and by whatever water the aquifer holds.

One lake on one cell (bed leakance 0.01 1/d), lake inflow 20,000 ft3/d with 200 mg/L, lake start 500 mg/L, aquifer
start 2000 mg/L; the lake loses water to the aquifer, which drains to a fixed head. Prints the four numbers after 2 years."""
import shutil, tempfile
from pathlib import Path
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(730.0, 24, 1.0)])
g = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="NEWTON")
t = flopy.mf6.ModflowGwt(sim, modelname="gwt")
i1 = flopy.mf6.ModflowIms(sim, filename="f.ims", complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9, outer_maximum=200)
i2 = flopy.mf6.ModflowIms(sim, filename="t.ims", linear_acceleration="bicgstab")
sim.register_ims_package(i1, ["gwf"]); sim.register_ims_package(i2, ["gwt"])
dis = dict(nlay=1, nrow=1, ncol=5, delr=500.0, delc=500.0, top=90.0, botm=0.0)
flopy.mf6.ModflowGwfdis(g, length_units="feet", **dis)
flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=10.0)
flopy.mf6.ModflowGwfic(g, strt=85.0)
flopy.mf6.ModflowGwfsto(g, iconvert=1, sy=0.1, ss=1e-6, transient={0: True})
flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 80.0], [(0, 0, 4), 80.0]])
flopy.mf6.ModflowGwflak(g, nlakes=1, packagedata=[[0, 95.0, 1]], connectiondata=[[0, 0, (0, 0, 2), "VERTICAL", 0.01, 0.0, 0.0, 0.0, 0.0]],
                        perioddata={0: [[0, "inflow", 20000.0]]}, stage_filerecord="gwf.lak.stg", pname="lak")
flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
flopy.mf6.ModflowGwtdis(t, length_units="feet", **dis)
flopy.mf6.ModflowGwtic(t, strt=2000.0)
flopy.mf6.ModflowGwtadv(t)
flopy.mf6.ModflowGwtmst(t, porosity=0.25)
flopy.mf6.ModflowGwtssm(t)
flopy.mf6.ModflowGwtlkt(t, flow_package_name="lak", packagedata=[[0, 500.0]], lakeperioddata={0: [[0, "ext-inflow", 200.0]]},
                        concentration_filerecord="gwt.lkt.ucn", pname="lkt")
flopy.mf6.ModflowGwtoc(t, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
sim.write_simulation(silent=True)
ok, buf = sim.run_simulation(silent=True, report=True)
assert ok, buf[-6:]
rd = lambda f, txt: float(flopy.utils.HeadFile(ws / f, text=txt).get_data().ravel()[i])
i = 0
stage, clake = rd("gwf.lak.stg", "STAGE"), rd("gwt.lkt.ucn", "CONCENTRATION")
i = 2
head, ccell = rd("gwf.hds", "HEAD"), rd("gwt.ucn", "CONCENTRATION")
print("lake stage (LAK stage file)            %.3f ft    head of the cell under the lake (head file)      %.3f ft" % (stage, head))
print("lake concentration (LKT file)          %.1f mg/L  concentration of the cell under the lake (GWT)   %.1f mg/L" % (clake, ccell))
shutil.rmtree(ws, ignore_errors=True)

"""Evidence for the heat-storage behaviour used in XSC08 (MF6 6.8.1): the EST package stores heat in the solids of the
whole cell volume, whatever the saturation, and in the water of the saturated part only
(gwe-est.f90: vsolid = vcell * (1 - porosity); vwat = vcell * saturation * porosity).

One closed water-table cell, 10 m x 10 m x 10 m, head 4 m above the bottom (40 % saturated), no flow. An energy source
(ESL) adds 1.0e9 J/d for 10 days. Temperature rise expected
 - whole-cell solids + water of the saturated part: 1e10 / (0.7 x 2650 x 840 x 1000 + 0.3 x 1000 x 4184 x 400) = 4.850 K
 - bulk heat capacity x saturated volume:           1e10 / ((0.7 x 2650 x 840 + 0.3 x 1000 x 4184) x 400)     = 8.883 K"""
import shutil, tempfile
from pathlib import Path
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(10.0, 10, 1.0)])
g = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
e = flopy.mf6.ModflowGwe(sim, modelname="gwe")
i1 = flopy.mf6.ModflowIms(sim, filename="f.ims")
i2 = flopy.mf6.ModflowIms(sim, filename="e.ims", linear_acceleration="bicgstab", inner_dvclose=1e-10, outer_dvclose=1e-9, rcloserecord=[1e-3, "strict"])
sim.register_ims_package(i1, ["gwf"]); sim.register_ims_package(i2, ["gwe"])
dis = dict(nlay=1, nrow=1, ncol=1, delr=10.0, delc=10.0, top=10.0, botm=0.0)
flopy.mf6.ModflowGwfdis(g, **dis)
flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=10.0)
flopy.mf6.ModflowGwfic(g, strt=4.0)
flopy.mf6.ModflowGwfsto(g, iconvert=1, sy=0.2, ss=1e-5, transient={0: True})
flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
flopy.mf6.ModflowGwedis(e, **dis)
flopy.mf6.ModflowGweic(e, strt=11.0)
flopy.mf6.ModflowGweadv(e)
flopy.mf6.ModflowGwecnd(e, ktw=0.58 * 86400, kts=2.5 * 86400)
flopy.mf6.ModflowGweest(e, porosity=0.30, heat_capacity_solid=840.0, density_solid=2650.0)
flopy.mf6.ModflowGweesl(e, stress_period_data=[[(0, 0, 0), 1.0e9]])
flopy.mf6.ModflowGweoc(e, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
sim.write_simulation(silent=True)
ok, buf = sim.run_simulation(silent=True, report=True)
assert ok, buf[-6:]
u = flopy.utils.HeadFile(ws / "gwe.ucn", text="TEMPERATURE"); t = float(u.get_data()[0, 0, 0]); u.close()
print("temperature rise in MF6 after 1e10 J: %.3f K" % (t - 11.0))
shutil.rmtree(ws, ignore_errors=True)

"""Evidence for the BUY behaviour used in XSC06 (MF6 6.8.1): the head that MF6 computes and saves in a variable-density
model is the head of the local water (pressure head measured with the density of the water in the cell, plus
elevation), not the equivalent freshwater head that SEAWAT saves.

Static column of 4 cells (5 m thick, cell centres at -2.5 ... -17.5 m), no flow, the top cell held at a head of 0 m
with fresh water, the two lower cells hold seawater (35 kg/m3, 1025 kg/m3). Hydrostatic pressure by hand at the centre
of the bottom cell: 1000 g x 10 m of fresh water + 1025 g x 7.5 m of seawater -> pressure head in fresh water
17.6875 m, so the equivalent freshwater head is -17.5 + 17.6875 = +0.1875 m and the head of a seawater-filled
piezometer is -17.5 + 17.6875 / 1.025 = -0.2439 m. Prints what MF6 saves."""
import shutil, tempfile
from pathlib import Path
import numpy as np
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
g = flopy.mf6.ModflowGwf(sim, modelname="gwf")
t = flopy.mf6.ModflowGwt(sim, modelname="gwt")
i1 = flopy.mf6.ModflowIms(sim, filename="f.ims", outer_dvclose=1e-10, inner_dvclose=1e-11, linear_acceleration="bicgstab")
i2 = flopy.mf6.ModflowIms(sim, filename="t.ims", linear_acceleration="bicgstab")
sim.register_ims_package(i1, ["gwf"]); sim.register_ims_package(i2, ["gwt"])
dis = dict(nlay=4, nrow=1, ncol=1, delr=1.0, delc=1.0, top=0.0, botm=[-5.0, -10.0, -15.0, -20.0])
flopy.mf6.ModflowGwfdis(g, **dis)
flopy.mf6.ModflowGwfnpf(g, k=10.0)
flopy.mf6.ModflowGwfic(g, strt=0.0)
flopy.mf6.ModflowGwfbuy(g, denseref=1000.0, packagedata=[(0, 25.0 / 35.0, 0.0, "gwt", "CONCENTRATION")])
flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 0.0]])
flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
flopy.mf6.ModflowGwtdis(t, **dis)
conc = [0.0, 0.0, 35.0, 35.0]
flopy.mf6.ModflowGwtic(t, strt=np.array(conc).reshape(4, 1, 1))
flopy.mf6.ModflowGwtmst(t, porosity=0.3)
flopy.mf6.ModflowGwtadv(t)
flopy.mf6.ModflowGwtcnc(t, stress_period_data=[[(k, 0, 0), conc[k]] for k in range(4)])
flopy.mf6.ModflowGwtssm(t)
flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
sim.write_simulation(silent=True)
ok, buf = sim.run_simulation(silent=True, report=True)
assert ok, buf[-6:]
hf = flopy.utils.HeadFile(ws / "gwf.hds"); h = hf.get_data()[:, 0, 0]; hf.close()
z = np.array([-2.5, -7.5, -12.5, -17.5])
rho = 1000.0 + 25.0 / 35.0 * np.array(conc)
print("cell centre (m)                     ", z)
print("head saved by MF6 (m)               ", np.round(h, 4))
print("equivalent freshwater head from it  ", np.round(z + rho / 1000.0 * (h - z), 4), " = z + rho/1000 (h - z)")
shutil.rmtree(ws, ignore_errors=True)

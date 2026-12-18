"""Evidence for the BUY behaviour used in HSC03 (MF6 6.8.1).

MF6 BUY works with the hydraulic head of the local water (pressure head measured with the density of that water plus
elevation), not with SEAWAT's equivalent freshwater head. For a GHB the boundary head BHEAD is taken as the head of the
boundary water, and BUY knows the density of that water only if the GHB has an auxiliary concentration column whose
name is the AUXSPECIESNAME of the BUY package data. Without that link the boundary water is given the reference
(fresh) density, whatever concentration SSM assigns to the inflow.

Test: one cell, 10 m below sea level (cell centre at -10 m), full of fresh water (GWT concentration fixed at 0 by a
constant-concentration cell), GHB with BHEAD = 0 m (sea level) and conductance 1 m2/d, and a second GHB that holds the
cell head near 0 m (fresh water, large conductance). Seawater of 1025 kg/m3 standing to 0 m exerts a pressure at -10 m
that is 0.025 x 10 m = 0.25 m of fresh-water head higher than a fresh column, so about
C x [0.025 x (h_avg - z_avg)] = 1 x 0.025 x 10 = 0.25 m3/d of seawater must enter. Prints the GHB flow for the sea
boundary with and without the BUY link."""
import shutil, tempfile
from pathlib import Path
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(link):
    ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    i1 = flopy.mf6.ModflowIms(sim, filename="f.ims", outer_dvclose=1e-10, inner_dvclose=1e-11)
    i2 = flopy.mf6.ModflowIms(sim, filename="t.ims", linear_acceleration="bicgstab")
    sim.register_ims_package(i1, ["gwf"]); sim.register_ims_package(i2, ["gwt"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=1.0, delc=1.0, top=-9.5, botm=-10.5)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfbuy(gwf, denseref=1000.0, packagedata=[(0, 25.0 / 35.0, 0.0, "gwt", "CONCENTRATION")])
    aux = ["CONCENTRATION", "CSSM"]
    flopy.mf6.ModflowGwfghb(gwf, auxiliary=aux, stress_period_data=[[(0, 0, 0), 0.0, 1.0, 35.0 if link else 0.0, 35.0]], pname="sea")
    flopy.mf6.ModflowGwfghb(gwf, auxiliary=aux, stress_period_data=[[(0, 0, 0), 0.0, 1.0e6, 0.0, 0.0]], pname="fresh")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", head_filerecord="gwf.hds", saverecord=[("BUDGET", "ALL"), ("HEAD", "ALL")])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=1, delr=1.0, delc=1.0, top=-9.5, botm=-10.5)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[[(0, 0, 0), 0.0]])
    flopy.mf6.ModflowGwtssm(gwt, sources=[("sea", "AUX", "CSSM"), ("fresh", "AUX", "CSSM")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    cb = flopy.utils.CellBudgetFile(ws / "gwf.cbc")
    recs = cb.get_data(text="GHB")
    q = [float(r["q"][0]) for r in recs]
    hf = flopy.utils.HeadFile(ws / "gwf.hds"); h = float(hf.get_data()[0, 0, 0]); hf.close(); cb.close()
    shutil.rmtree(ws, ignore_errors=True)
    return q[0], h


for link in (True, False):
    q, h = run(link)
    print(("GHB aux column named as BUY AUXSPECIESNAME, 35 g/L" if link else "no BUY link (SSM still gives the inflow 35 g/L)  "),
          "-> flow from the sea GHB into the fresh cell: %.4f m3/d, cell head %.6f m" % (q, h))

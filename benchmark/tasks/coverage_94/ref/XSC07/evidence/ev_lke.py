"""Evidence for three behaviours of the lake energy package LKE used in XSC07 (MF6 6.8.1).

One lake on one cell that leaks to the aquifer; lake inflow 500 m3/d. Aquifer and lake start at 10 C.
 (a) The lake inflow is entered in LAK (INFLOW); its temperature is a separate LKE setting (EXT-INFLOW). If it is not
     given, the water enters at 0 C - no message.
 (b) The heat that passes from the lake into the aquifer has two entries in the LKE budget: GWF (carried by the
     seepage water, counted from 0 C) and LAKEBED-COND (conduction through the lake bed).
 (c) The lake temperature is only in the LKE temperature file; the GWE temperature file holds the cell under the lake.
"""
import shutil, tempfile
from pathlib import Path
import numpy as np
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(ext_temp):
    ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(365.0, 12, 1.0)])
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="NEWTON", save_flows=True)
    e = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    i1 = flopy.mf6.ModflowIms(sim, filename="f.ims", complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9, outer_maximum=200)
    i2 = flopy.mf6.ModflowIms(sim, filename="e.ims", linear_acceleration="bicgstab", rcloserecord=[1.0, "strict"])
    sim.register_ims_package(i1, ["gwf"]); sim.register_ims_package(i2, ["gwe"])
    dis = dict(nlay=1, nrow=1, ncol=5, delr=50.0, delc=50.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(g, **dis)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=20.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(g, strt=8.0)
    flopy.mf6.ModflowGwfsto(g, iconvert=1, sy=0.2, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfchd(g, auxiliary=["TEMPERATURE"], stress_period_data=[[(0, 0, 0), 8.0, 10.0], [(0, 0, 4), 8.0, 10.0]], pname="chd")
    flopy.mf6.ModflowGwflak(g, nlakes=1, packagedata=[[0, 12.0, 1]], connectiondata=[[0, 0, (0, 0, 2), "VERTICAL", 0.05, 0.0, 0.0, 0.0, 0.0]],
                            perioddata={0: [[0, "inflow", 500.0]]}, stage_filerecord="gwf.lak.stg", pname="lak")
    flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    flopy.mf6.ModflowGwedis(e, **dis)
    flopy.mf6.ModflowGweic(e, strt=10.0)
    flopy.mf6.ModflowGweadv(e)
    flopy.mf6.ModflowGwecnd(e, ktw=0.58 * 86400, kts=2.5 * 86400)
    flopy.mf6.ModflowGweest(e, porosity=0.25, heat_capacity_solid=840.0, density_solid=2650.0)
    flopy.mf6.ModflowGwessm(e, sources=[("chd", "AUX", "TEMPERATURE")])
    lpd = {0: [[0, "ext-inflow", ext_temp]]} if ext_temp is not None else None
    flopy.mf6.ModflowGwelke(e, flow_package_name="lak", packagedata=[[0, 10.0, 1.5 * 86400, 0.5]], lakeperioddata=lpd,
                            temperature_filerecord="gwe.lke.ucn", budget_filerecord="gwe.lke.bud", pname="lke")
    flopy.mf6.ModflowGweoc(e, temperature_filerecord="gwe.ucn", budget_filerecord="gwe.cbc", saverecord=[("TEMPERATURE", "LAST"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, buf[-6:]
    tl = float(flopy.utils.HeadFile(ws / "gwe.lke.ucn", text="TEMPERATURE").get_data().ravel()[0])
    tc = float(flopy.utils.HeadFile(ws / "gwe.ucn", text="TEMPERATURE").get_data()[0, 0, 2])
    b = flopy.utils.CellBudgetFile(ws / "gwe.lke.bud", precision="double")
    terms = {n.decode().strip(): float(b.get_data(text=n.decode().strip())[-1]["q"].sum()) for n in b.get_unique_record_names()}
    b.close()
    shutil.rmtree(ws, ignore_errors=True)
    return tl, tc, terms


for label, t in (("EXT-INFLOW temperature 30 C given", 30.0), ("EXT-INFLOW temperature not given  ", None)):
    tl, tc, terms = run(t)
    print(label, "| lake temperature after 1 year (LKE file): %.2f C | cell under the lake (GWE file): %.2f C" % (tl, tc))
    print("    LKE budget, last time step (J/d):", {k: round(v, 0) for k, v in terms.items() if abs(v) > 0})

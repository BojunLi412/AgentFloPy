"""Evidence for the mf6_behavior trap of HSC04 (MF6 6.8.1): two flow models joined by a GWF-GWF exchange, each with
its own heat model, but no GWE-GWE exchange. MF6 gives no error or warning. The water that crosses the exchange leaves
the upstream heat model without taking its energy along and enters the downstream heat model with zero energy (0 C).

Two 1-D models of 10 cells each (10 m cells), flow west to east, everything at 11 C, inflow 20 C at the west end.
Prints the temperatures after 20 years with and without the GWE-GWE exchange."""
import shutil, tempfile
from pathlib import Path
import numpy as np
import flopy
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(gwegwe):
    ws = Path(tempfile.mkdtemp(prefix="ev_", dir=str(Path(__file__).resolve().parent)))
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(7300.0, 200, 1.0)])
    for tag, x0 in (("a", 0.0), ("b", 100.0)):
        gwf = flopy.mf6.ModflowGwf(sim, modelname=f"gwf_{tag}", save_flows=True)
        flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=10, delr=10.0, delc=10.0, top=10.0, botm=0.0, xorigin=x0)
        flopy.mf6.ModflowGwfnpf(gwf, k=20.0, save_specific_discharge=True)
        flopy.mf6.ModflowGwfic(gwf, strt=10.0)
        cell, head, temp = ((0, 0, 0), 11.0, 20.0) if tag == "a" else ((0, 0, 9), 10.0, 11.0)
        flopy.mf6.ModflowGwfchd(gwf, auxiliary=["TEMPERATURE"], stress_period_data=[[cell, head, temp]], pname="chd")
        gwe = flopy.mf6.ModflowGwe(sim, modelname=f"gwe_{tag}")
        flopy.mf6.ModflowGwedis(gwe, nlay=1, nrow=1, ncol=10, delr=10.0, delc=10.0, top=10.0, botm=0.0, xorigin=x0)
        flopy.mf6.ModflowGweic(gwe, strt=11.0)
        flopy.mf6.ModflowGweadv(gwe)
        flopy.mf6.ModflowGwecnd(gwe, alh=1.0, ath1=0.1, ktw=0.58 * 86400, kts=2.6 * 86400)
        flopy.mf6.ModflowGweest(gwe, porosity=0.25, heat_capacity_solid=800.0, density_solid=2650.0)
        flopy.mf6.ModflowGwessm(gwe, sources=[("chd", "AUX", "TEMPERATURE")])
        flopy.mf6.ModflowGweoc(gwe, temperature_filerecord=f"gwe_{tag}.ucn", saverecord=[("TEMPERATURE", "LAST")])
        flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea=f"gwf_{tag}", exgmnameb=f"gwe_{tag}", filename=f"{tag}.gwfgwe")
    i1 = flopy.mf6.ModflowIms(sim, filename="f.ims", outer_dvclose=1e-9, inner_dvclose=1e-10)
    i2 = flopy.mf6.ModflowIms(sim, filename="e.ims", linear_acceleration="bicgstab", outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=[1.0, "strict"])
    sim.register_ims_package(i1, ["gwf_a", "gwf_b"]); sim.register_ims_package(i2, ["gwe_a", "gwe_b"])
    exd = [[(0, 0, 9), (0, 0, 0), 1, 5.0, 5.0, 10.0, 0.0, 10.0]]
    flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="gwf_a", exgmnameb="gwf_b", nexg=1, auxiliary=["ANGLDEGX", "CDIST"], exchangedata=exd, filename="ab.gwfgwf")
    if gwegwe:
        flopy.mf6.ModflowGwegwe(sim, exgtype="GWE6-GWE6", exgmnamea="gwe_a", exgmnameb="gwe_b", gwfmodelname1="gwf_a", gwfmodelname2="gwf_b",
                                nexg=1, auxiliary=["ANGLDEGX", "CDIST"], exchangedata=exd, filename="ab.gwegwe")
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    T = []
    for tag in ("a", "b"):
        u = flopy.utils.HeadFile(ws / f"gwe_{tag}.ucn", text="TEMPERATURE"); T.append(u.get_data()[0, 0]); u.close()
    shutil.rmtree(ws, ignore_errors=True)
    return ok, np.concatenate(T)


for g in (True, False):
    ok, T = run(g)
    print(("with GWE-GWE   " if g else "without GWE-GWE"), "| normal termination:", ok, "| T model a:", np.round(T[:10:3], 2), "| T model b:", np.round(T[10::3], 2))

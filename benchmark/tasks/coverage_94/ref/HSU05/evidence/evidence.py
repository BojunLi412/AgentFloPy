"""Minimal evidence for the mf6_behavior trap of HSU05: EST and CND take solid-phase values; the bulk values are
n*water + (1-n)*solid. 1-D column with steady flow and a step change of the inflow temperature: the thermal front moves at
q*rho_w*c_w / C_bulk. Position of the 50 % point after 300 days for bulk values converted to solid values, and for bulk
values typed in directly."""
import json
import shutil
import tempfile
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent
N, CB, RW, CW, RS = 0.28, 2.7e6, 1000.0, 4180.0, 2650.0
Q = 0.2      # m/d


def run(cps):
    ws = tempfile.mkdtemp(prefix="ev_")
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(300.0, 300, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f")
    i1 = flopy.mf6.ModflowIms(sim, filename="f.ims"); sim.register_ims_package(i1, ["f"])
    kw = dict(nlay=1, nrow=1, ncol=200, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **kw)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["TEMPERATURE"], pname="CHD",
                            stress_period_data=[((0, 0, 0), 5.0 + Q / 10.0 * 199.0, 1.0), ((0, 0, 199), 5.0, 0.0)])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="e")
    i2 = flopy.mf6.ModflowIms(sim, linear_acceleration="BICGSTAB", filename="e.ims"); sim.register_ims_package(i2, ["e"])
    flopy.mf6.ModflowGwedis(gwe, **kw)
    flopy.mf6.ModflowGweic(gwe, strt=0.0)
    flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
    flopy.mf6.ModflowGwecnd(gwe, alh=0.2, ath1=0.02, ktw=0.0, kts=0.0)
    flopy.mf6.ModflowGweest(gwe, porosity=N, heat_capacity_water=CW, density_water=RW, heat_capacity_solid=cps, density_solid=RS)
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD", "AUX", "TEMPERATURE")])
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="e.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="f", exgmnameb="e")
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    t = flopy.utils.HeadFile(ws + "/e.ucn", text="TEMPERATURE").get_data()[0, 0]
    x50 = float(np.interp(0.5, t[::-1], (np.arange(200) + 0.5)[::-1]))
    shutil.rmtree(ws, ignore_errors=True)
    return x50


if __name__ == "__main__":
    cps_right = (CB - N * RW * CW) / ((1 - N) * RS)
    cps_naive = CB / RS
    out = {"front_position_m_solid_values_from_bulk": run(cps_right), "front_position_m_bulk_typed_as_solid": run(cps_naive),
           "theory_m_C_bulk_2.7e6": Q * RW * CW / CB * 300.0,
           "theory_m_C_bulk_3.114e6": Q * RW * CW / (N * RW * CW + (1 - N) * CB) * 300.0}
    (HERE / "evidence.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))

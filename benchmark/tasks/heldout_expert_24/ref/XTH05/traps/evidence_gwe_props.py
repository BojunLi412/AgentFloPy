"""Minimal MF6 evidence for the GWE EST/CND semantics used by XTH04 traps T1 and T2 (and XTH05 T6).

A. Conduction: a 1-row, 21-cell bar (1 m cells, no flow), CTP 20 C at cell 1 and 10 C at cell 21, run to steady
   state. The CTP energy flux gives the effective bulk conductivity k = Q*L/(A*dT).
     KTW=0.6, KTS=2.6 W/m/K, porosity 0.35  ->  k = 0.35*0.6 + 0.65*2.6 = 1.90 W/m/K   (KTS is the SOLID value)
B. Heat capacity: one isolated cell (1 m3, no flow), ESL of 1 kW for 1 day.  Temperature rise
     dT = E / (theta*rho_w*c_w + (1-theta)*DENSITY_SOLID*c_s)
   with DENSITY_SOLID = 1720 (a dry bulk density) MF6 uses (1-0.35)*1720 = 1118 kg/m3 of solids per m3 of aquifer,
   i.e. DENSITY_SOLID must be the grain density (1720/0.65 = 2646).
Source: src/Model/GroundWaterEnergy/gwe-cnd.f90 (calcdispellipse: ktbulk), gwe-est.f90 (est_fc_sto: vsolid).
"""
import os
import sys

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
SPD = 86400.0


def bar(ws, ktw, kts, por):
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(3650.0, 50, 1.2)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    dis = dict(nlay=1, nrow=1, ncol=21, delr=1., delc=1., top=1., botm=0.)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", outer_dvclose=1e-10,
                               inner_dvclose=1e-12)
    sim.register_ims_package(ims, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweest(gwe, porosity=por, heat_capacity_solid=840.0, density_solid=2650.0)
    flopy.mf6.ModflowGwecnd(gwe, ktw=ktw * SPD, kts=kts * SPD)
    flopy.mf6.ModflowGweadv(gwe)
    flopy.mf6.ModflowGweic(gwe, strt=15.0)
    flopy.mf6.ModflowGwectp(gwe, stress_period_data=[((0, 0, 0), 20.0), ((0, 0, 20), 10.0)], save_flows=True)
    flopy.mf6.ModflowGweoc(gwe, budget_filerecord="gwe.cbc", saverecord=[("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    q = gwe.output.budget().get_data(text="CTP")[-1]
    qin = float(q["q"][q["q"] > 0].sum())                  # J/d entering at the hot end
    return qin / SPD * 20.0 / (1.0 * 10.0)                  # W/m/K  (L = 20 m between CTP cell centres)


def block(ws, rho_s, por=0.35):
    sim = flopy.mf6.MFSimulation(sim_name="b", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    dis = dict(nlay=1, nrow=1, ncol=1, delr=1., delc=1., top=1., botm=0.)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweest(gwe, porosity=por, heat_capacity_solid=840.0, density_solid=rho_s)
    flopy.mf6.ModflowGwecnd(gwe, ktw=0.6 * SPD, kts=2.6 * SPD)
    flopy.mf6.ModflowGweadv(gwe)
    flopy.mf6.ModflowGweic(gwe, strt=10.0)
    flopy.mf6.ModflowGweesl(gwe, stress_period_data=[((0, 0, 0), 1000.0 * SPD)])
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="b.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    dT = float(gwe.output.temperature().get_data()[0, 0, 0]) - 10.0
    return 1000.0 * SPD / dT                                 # J/m3/K actually used by MF6


if __name__ == "__main__":
    base = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "ws_evidence_gwe")
    k = bar(os.path.join(base, "bar"), 0.6, 2.6, 0.35)
    print(f"A. KTW=0.6, KTS=2.6, n=0.35: effective conductivity from CTP flux = {k:.4f} W/m/K "
          f"(0.35*0.6+0.65*2.6 = {0.35 * 0.6 + 0.65 * 2.6:.4f}; 2.6 if KTS were bulk)")
    for rho in (1720.0, 1720.0 / 0.65):
        c = block(os.path.join(base, f"blk{int(rho)}"), rho)
        print(f"B. DENSITY_SOLID={rho:7.1f}: volumetric heat capacity used = {c / 1e6:.4f} MJ/m3/K; "
              f"0.35*4.184 + 0.65*rho*0.84e-3 = {(0.35 * 1000 * 4184 + 0.65 * rho * 840) / 1e6:.4f}")

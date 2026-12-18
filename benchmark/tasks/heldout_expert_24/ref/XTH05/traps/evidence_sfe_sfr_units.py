"""Minimal MF6 evidence for XTH05 traps T1-T3 (feet/day model).

A. SFE evaporation: 20-reach stream on an inactive-exchange aquifer (no streambed leakage), inflow 10 cfs at 15 C,
   evaporation 0.01 ft/d.  Outflow temperature for
     A1 LATENT_HEAT_VAPORIZATION default (2,453,500 J/kg)          -> cooled
     A2 same, plus SFE EVAPORATION temperature = 30 C               -> identical to A1 (the value is not used)
     A3 LATENT_HEAT_VAPORIZATION 0                                  -> 15 C (water leaves without energy)
B. EST DENSITY_WATER default in a feet model: single 1 ft3 cell heated by ESL 1 kW for 1 d.
     B1 DENSITY_WATER default (1000, i.e. 'kg per ft3' in this model)  vs  B2 DENSITY_WATER 28.3168 kg/ft3
C. SFR Manning conversion: same stream, stage at reach 10 with
     C1 LENGTH_CONVERSION 3.28081 + TIME_CONVERSION 86400 (correct for ft/d)  vs  C2 neither (MF6 assumes m and s)
Sources: gwe-sfe.f90 sfe_evap_term (q * rho_w * latent heat), dfn gwe-sfe 'EVAPORATION ... not currently used';
gwe-est.f90 defaults; gwf-sfr.f90 sfr_check_conversion (unitconv = 1 unless LENGTH/TIME_CONVERSION given).
"""
import os
import sys

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
FT3 = 0.3048 ** 3


def stream(ws, latent=None, evap_temp=None, conv=True):
    nr = 20
    sim = flopy.mf6.MFSimulation(sim_name="s", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 10, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-6, inner_dvclose=1e-8)
    dis = dict(nlay=1, nrow=1, ncol=nr, delr=200., delc=200., top=100., botm=0., length_units="feet")
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=1e-6)
    flopy.mf6.ModflowGwfic(gwf, strt=90.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, j), 90.0) for j in range(nr)])
    pdata, conn = [], []
    for r in range(nr):
        pdata.append((r, (0, 0, r), 200.0, 30.0, 0.001, 95.0 - 0.2 * r, 1.0, 1e-9, 0.035, (r > 0) + (r < nr - 1), 1.0, 0))
        c = [r] + ([r - 1] if r > 0 else []) + ([-(r + 1)] if r < nr - 1 else [])
        conn.append(c)
    kw = dict(length_conversion=3.28081, time_conversion=86400.0) if conv else {}
    flopy.mf6.ModflowGwfsfr(gwf, pname="SFR-1", nreaches=nr, packagedata=pdata, connectiondata=conn,
                            perioddata=[(0, "INFLOW", 10.0 * 86400.0)] + [(r, "EVAPORATION", 0.01) for r in range(nr)],
                            observations={"sfr.csv": [("stage10", "STAGE", 10)]}, **kw)
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", outer_dvclose=1e-8,
                               inner_dvclose=1e-10)
    sim.register_ims_package(ims, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    est = dict(porosity=0.3, heat_capacity_solid=840.0, density_solid=2650.0 * FT3, density_water=1000.0 * FT3)
    if latent is not None:
        est["latent_heat_vaporization"] = latent
    flopy.mf6.ModflowGweest(gwe, **est)
    flopy.mf6.ModflowGwecnd(gwe, ktw=0.6 * 86400 * 0.3048, kts=2.5 * 86400 * 0.3048)
    flopy.mf6.ModflowGweadv(gwe)
    flopy.mf6.ModflowGweic(gwe, strt=15.0)
    flopy.mf6.ModflowGwessm(gwe)
    rp = [(0, "INFLOW", 15.0)] + ([(r, "EVAPORATION", evap_temp) for r in range(nr)] if evap_temp is not None else [])
    flopy.mf6.ModflowGwesfe(gwe, flow_package_name="SFR-1", packagedata=[(r, 15.0, 0.0, 1.0) for r in range(nr)],
                            reachperioddata=rp, observations={"sfe.csv": [("tout", "TEMPERATURE", nr)]})
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    t = np.genfromtxt(os.path.join(ws, "sfe.csv"), delimiter=",", names=True)["TOUT"][-1]
    s = np.genfromtxt(os.path.join(ws, "sfr.csv"), delimiter=",", names=True)["STAGE10"][-1]
    return float(t), float(s)


def cell(ws, rho_w=None):
    sim = flopy.mf6.MFSimulation(sim_name="b", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    dis = dict(nlay=1, nrow=1, ncol=1, delr=1., delc=1., top=1., botm=0., length_units="feet")
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    est = dict(porosity=0.3, heat_capacity_solid=840.0, density_solid=2650.0 * FT3)
    if rho_w is not None:
        est["density_water"] = rho_w
    flopy.mf6.ModflowGweest(gwe, **est)
    flopy.mf6.ModflowGwecnd(gwe, ktw=1.0, kts=1.0)
    flopy.mf6.ModflowGweadv(gwe)
    flopy.mf6.ModflowGweic(gwe, strt=10.0)
    flopy.mf6.ModflowGweesl(gwe, stress_period_data=[((0, 0, 0), 1000.0 * 86400.0)])
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="b.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    return float(gwe.output.temperature().get_data()[0, 0, 0]) - 10.0


if __name__ == "__main__":
    base = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "ws_evidence_sfe")
    a1, s1 = stream(os.path.join(base, "A1"))
    a2, _ = stream(os.path.join(base, "A2"), evap_temp=30.0)
    a3, _ = stream(os.path.join(base, "A3"), latent=0.0)
    print(f"A1 default latent heat           : outflow T = {a1:.4f} C")
    print(f"A2 default latent + EVAP temp 30 C: outflow T = {a2:.4f} C (evaporation temperature ignored)")
    print(f"A3 latent heat 0                  : outflow T = {a3:.4f} C")
    b1 = cell(os.path.join(base, "B1"))
    b2 = cell(os.path.join(base, "B2"), 1000.0 * FT3)
    print(f"B1 DENSITY_WATER default (feet model): dT = {b1:.4f} C;  B2 DENSITY_WATER 28.3168 kg/ft3: dT = {b2:.4f} C")
    _, c1 = stream(os.path.join(base, "C1"), latent=0.0, conv=True)
    _, c2 = stream(os.path.join(base, "C2"), latent=0.0, conv=False)
    print(f"C1 SFR with LENGTH/TIME_CONVERSION: stage reach 10 = {c1:.3f} ft (bed top 93.0 ft);  "
          f"C2 without: stage = {c2:.3f} ft")

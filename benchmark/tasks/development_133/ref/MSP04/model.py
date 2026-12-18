"""MSP04 reference: warm-water injection (ATES charging) with temperature-dependent viscosity (GWF + GWE + VSC)."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
T0, T_INJ = 12.0, 70.0
K12 = 18.0                     # m/d, from a pumping test with native 12 C water
BTH, TOP = 25.0, -40.0
SS = 1.0e-5
POR = 0.25
Q = 45.0 * 24.0                # 45 m3/h -> m3/d
DAYS = 90.0
H_STATIC = 5.0
RHOW, CW = 1000.0, 4184.0
C_BULK = 2.6e6                 # J/m3/K, saturated aquifer
RHOS = 2650.0
CS = (C_BULK - POR * RHOW * CW) / ((1 - POR) * RHOS)    # J/kg/K of the solids
KTW, KTS = 0.58 * 86400.0, 2.8 * 86400.0                # W/m/K -> J/d/m/K
AL, AT = 1.0, 0.1
OBS_X = 40.0


def axis(dx0=2.0, half_uniform=60.0, grow=1.2, dmax=100.0, half_len=3000.0):
    n = int(round(half_uniform / dx0))
    d = [dx0] * n
    x = n * dx0 + dx0 / 2
    while x < half_len:
        dd = min(d[-1] * grow, dmax)
        d.append(dd)
        x += dd
    return np.array(d[::-1] + [dx0] + d)


def run(ws, dx0=2.0, dt=1.0, tref=T0, ssm_well=True, cs=CS, half_uniform=60.0):
    delr = axis(dx0, half_uniform)
    n = len(delr)
    ic = n // 2
    xc = np.cumsum(delr) - delr / 2 - (np.cumsum(delr) - delr / 2)[ic]
    io = int(np.argmin(np.abs(xc - OBS_X)))
    assert abs(xc[io] - OBS_X) < 1e-6
    sim = flopy.mf6.MFSimulation(sim_name="msp04", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(DAYS, int(round(DAYS / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-8,
                                linear_acceleration="bicgstab", filename="gwf.ims")
    sim.register_ims_package(imsf, ["gwf"])
    dis = dict(nlay=1, nrow=n, ncol=n, delr=delr, delc=delr, top=TOP, botm=TOP - BTH)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=K12, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_STATIC)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=SS, transient=True)
    chd = [[(0, i, j), H_STATIC, T0] for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="chd")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, ic, ic), Q, T_INJ]], auxiliary=["TEMPERATURE"], pname="inj")
    flopy.mf6.ModflowGwfvsc(gwf, viscref=1.2305e-3, temperature_species_name="TEMPERATURE",
                            thermal_formulation="nonlinear", thermal_a2=10.0, thermal_a3=248.37, thermal_a4=133.15,
                            packagedata=[(0, 0.0, tref, "gwe", "TEMPERATURE")])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    imse = flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-8,
                                linear_acceleration="bicgstab", filename="gwe.ims")
    sim.register_ims_package(imse, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme="tvd")
    flopy.mf6.ModflowGwecnd(gwe, alh=AL, ath1=AT, ktw=KTW, kts=KTS)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=cs, density_solid=RHOS,
                            heat_capacity_water=CW, density_water=RHOW)
    src = [("chd", "AUX", "TEMPERATURE")]
    if ssm_well:
        src.append(("inj", "AUX", "TEMPERATURE"))
    flopy.mf6.ModflowGwessm(gwe, sources=src)
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    h = gwf.output.head().get_data()[0]
    t = flopy.utils.HeadFile(os.path.join(ws, "gwe.ucn"), text="TEMPERATURE").get_data()[0]
    return {"head_rise_obs_m": float(h[ic, io] - H_STATIC), "temperature_obs_C": float(t[ic, io]),
            "_head_rise_well_cell": float(h[ic, ic] - H_STATIC), "_ncell": n * n}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    print(ans)
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=1)

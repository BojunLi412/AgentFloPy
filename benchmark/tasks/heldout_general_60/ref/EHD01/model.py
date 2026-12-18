"""EHD01 reference: 1-D transient conduction below a hot-water storage pit (GWF no-flow + GWE).

Units: m, days, J, degC.  Writes answer.json next to this script.
"""
import json
import os
import sys

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
# model workspaces go outside the (quota-limited) project tree
import tempfile
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "EHD01")

# ---- stated parameters -------------------------------------------------------
POR = 0.35
KTS_WMK = 2.9          # solid grains, W/m/K
KTW_WMK = 0.60         # water, W/m/K
RHOS = 2650.0          # grain density kg/m3
CPS = 800.0            # 0.80 kJ/kg/K -> J/kg/K
RHOW = 1000.0
CPW = 4184.0
T0 = 12.0
TS = 45.0
TEND = 90.0            # days
ZOBS = (1.0, 2.5)      # m below pit floor


def build_layers(dz_fine=0.025, z_fine=6.0, dz_coarse=0.25, z_bot=30.0, dz_top=0.002):
    dz = [dz_top]
    dz += [dz_fine] * int(round(z_fine / dz_fine))
    dz += [dz_coarse] * int(round((z_bot - z_fine) / dz_coarse))
    dz = np.array(dz)
    # depth of the CTP cell centre is taken as the boundary (depth ~0.001 m)
    top = 0.0
    botm = top - np.cumsum(dz)
    zc = -(np.concatenate([[top], botm[:-1]]) + botm) / 2.0  # depth of centres (positive down)
    return dz, top, botm, zc


def run(ws, dz_fine=0.025, dt=0.25, kunit=86400.0, cps=CPS, tend=TEND, zobs=ZOBS, quiet=True):
    """kunit: multiplier applied to W/m/K values (86400 converts to J/d/m/K)."""
    os.makedirs(ws, exist_ok=True)
    dz, top, botm, zc = build_layers(dz_fine=dz_fine)
    nlay = len(dz)
    sim = flopy.mf6.MFSimulation(sim_name="ehd01", sim_ws=ws, exe_name=MF6)
    nstp = int(round(tend / dt))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(tend, nstp, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_f = flopy.mf6.ModflowIms(sim, print_option="SUMMARY", complexity="SIMPLE", filename="gwf.ims")
    sim.register_ims_package(ims_f, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=1, ncol=1, delr=1.0, delc=1.0, top=top, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0, icelltype=0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=top)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])

    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    ims_e = flopy.mf6.ModflowIms(sim, print_option="SUMMARY", complexity="SIMPLE", linear_acceleration="BICGSTAB", filename="gwe.ims")
    sim.register_ims_package(ims_e, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, nlay=nlay, nrow=1, ncol=1, delr=1.0, delc=1.0, top=top, botm=botm)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
    flopy.mf6.ModflowGwecnd(gwe, ktw=KTW_WMK * kunit, kts=KTS_WMK * kunit)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=cps, density_solid=RHOS,
                            heat_capacity_water=CPW, density_water=RHOW)
    flopy.mf6.ModflowGwectp(gwe, stress_period_data=[[(0, 0, 0), TS]])
    # no SSM: GWF has no boundary flows
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "ALL")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, out = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    T = gwe.output.temperature().get_data(totim=tend)[:, 0, 0]
    zb = zc - zc[0]  # depth below boundary point (CTP cell centre)
    res = {}
    for z in zobs:
        res[z] = float(np.interp(z, zb, T))
    return res


def analytic(z, t, kunit=86400.0, cps=CPS):
    from scipy.special import erfc
    kb = (POR * KTW_WMK + (1 - POR) * KTS_WMK) * kunit
    cb = POR * RHOW * CPW + (1 - POR) * RHOS * cps
    kap = kb / cb
    return T0 + (TS - T0) * erfc(z / (2.0 * np.sqrt(kap * t)))


if __name__ == "__main__":
    r = run(os.path.join(WSROOT, "ws"))
    ans = {"temp_1m_90d_C": round(r[1.0], 3), "temp_2p5m_90d_C": round(r[2.5], 3)}
    with open(os.path.join(HERE, "answer.json"), "w") as f:
        json.dump(ans, f, indent=2)
    print(ans)
    print("analytic", analytic(1.0, TEND), analytic(2.5, TEND))

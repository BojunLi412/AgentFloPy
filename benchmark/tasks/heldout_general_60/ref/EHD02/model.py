"""EHD02 reference: 1-D advective-conductive heat transport (warm-water injection front), GWF + GWE.

Units: m, days, J, degC.  Inflow is a flux (third-type) inlet: injection well in the first cell
with SSM temperature 30 degC; outlet is a constant head.  Writes answer.json.
"""
import json
import os

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
# model workspaces go outside the (quota-limited) project tree
import tempfile
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "EHD02")

POR = 0.36
RHOB = 1700.0           # dry bulk density kg/m3 (stated as 1.70 g/cm3)
RHOS = RHOB / (1 - POR)  # grain density used by EST
CPS = 840.0
KTS = 3.0 * 86400.0     # W/m/K -> J/d/m/K
KTW = 0.6 * 86400.0
RHOW, CPW = 1000.0, 4184.0
ALPHA = 0.5
Q = 0.5                 # Darcy flux m/d
T0, TIN = 10.0, 30.0
L = 150.0
XOBS = 50.0
TOBS = (65.0, 80.0)


def run(ws, dx=0.1, dt=0.1, rhos=RHOS, scheme="TVD", tin=TIN, quiet=True):
    os.makedirs(ws, exist_ok=True)
    ncol = int(round(L / dx))
    tend = max(TOBS)
    sim = flopy.mf6.MFSimulation(sim_name="ehd02", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(tend, int(round(tend / dt)), 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=50.0, icelltype=0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, 0, 0), Q * 1.0, tin]], auxiliary=["TEMPERATURE"], pname="WEL")
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, ncol - 1), 10.0, T0]], auxiliary=["TEMPERATURE"], pname="CHD")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", head_filerecord="gwf.hds",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    imse = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", linear_acceleration="BICGSTAB", filename="gwe.ims")
    sim.register_ims_package(imse, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, nlay=1, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    flopy.mf6.ModflowGwecnd(gwe, alh=ALPHA, ath1=ALPHA / 10, ktw=KTW, kts=KTS)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=CPS, density_solid=rhos,
                            heat_capacity_water=CPW, density_water=RHOW)
    flopy.mf6.ModflowGwessm(gwe, sources=[["WEL", "AUX", "TEMPERATURE"], ["CHD", "AUX", "TEMPERATURE"]])
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "ALL")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    xc = (np.arange(ncol) + 0.5) * dx
    tobj = gwe.output.temperature()
    res = {}
    times = np.array(tobj.get_times())
    for t in TOBS:
        T = tobj.get_data(totim=times[np.argmin(abs(times - t))])[0, 0, :]
        res[t] = float(np.interp(XOBS, xc, T))
    return res


def analytic(x, t, rhos=RHOS, inlet="flux"):
    from scipy.special import erfc
    cb = POR * RHOW * CPW + (1 - POR) * rhos * CPS
    kb = POR * KTW + (1 - POR) * KTS
    v = RHOW * CPW * Q / cb
    D = (kb + ALPHA * RHOW * CPW * Q) / cb
    a = (x - v * t) / (2 * np.sqrt(D * t))
    b = (x + v * t) / (2 * np.sqrt(D * t))
    if inlet == "dirichlet":
        f = 0.5 * (erfc(a) + np.exp(v * x / D) * erfc(b))
    else:  # third-type (flux) inlet, van Genuchten & Alves (1982)
        from scipy.special import erfcx
        f = (0.5 * erfc(a) + np.sqrt(v * v * t / (np.pi * D)) * np.exp(-a * a)
             - 0.5 * (1 + v * x / D + v * v * t / D) * np.exp(v * x / D - b * b) * erfcx(b))
    return T0 + (TIN - T0) * f


if __name__ == "__main__":
    r = run(os.path.join(WSROOT, "ws"))
    ans = {"temp_x50m_65d_C": round(r[65.0], 3), "temp_x50m_80d_C": round(r[80.0], 3)}
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    print(ans)
    print("analytic flux inlet", [float(analytic(XOBS, t)) for t in TOBS])
    print("analytic dirichlet", [float(analytic(XOBS, t, inlet="dirichlet")) for t in TOBS])

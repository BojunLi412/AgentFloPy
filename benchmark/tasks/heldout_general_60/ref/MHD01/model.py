"""MHD01 reference: low-enthalpy geothermal doublet (GWF + GWE + VSC), 20 years.

Units: m, days, J, degC.  Single 40-m aquifer layer between 60-m clay caprock and 60-m clay base
(conduction only).  Production well P extracts 50 L/s; injection well I re-injects the same rate at
25 degC.  K values are referenced to the native 60 degC water; viscosity follows Voss (1984).
Writes answer.json.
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
WSROOT = os.path.join(os.environ.get("HD_WSROOT", os.path.join(tempfile.gettempdir(), "hd_runs")), "MHD01")

YR = 365.25
Q = 50.0e-3 * 86400.0           # 4320 m3/d
TNAT, TINJ = 60.0, 25.0
XP, XI, YW = 1610.0, 2410.0, 1510.0
XOBS = 2510.0                   # observation point 100 m east of I
LX, LY = 4000.0, 3000.0
INNER_X, INNER_Y = (1200.0, 2800.0), (1100.0, 1900.0)
WSEC = 86400.0
# thermal properties (stated)
AQ = dict(por=0.22, rhos=2650.0, cps=800.0, lam=2.6)
CL = dict(por=0.40, rhos=2700.0, cps=900.0, lam=1.5)
KTW = 0.6
H0 = 100.0
CONF_DZ = [2.0, 4.0, 8.0, 16.0, 30.0]   # from the aquifer outward (sum 60 m)


def voss(t):
    return 2.394e-5 * 10 ** (248.37 / (t + 133.15))


def axis(lo, hi, inner, d, dmax=200.0, f=1.2):
    """cell widths: uniform d inside [inner], geometric growth (factor f, capped dmax) to the edges."""
    n_in = int(round((inner[1] - inner[0]) / d))
    mid = [d] * n_in

    def grow(length):
        w, out, s = d, [], 0.0
        while s < length - 1e-9:
            w = min(w * f, dmax)
            if s + w > length:
                w = length - s
            out.append(w)
            s += w
        # merge a tiny last cell
        if len(out) > 1 and out[-1] < 0.5 * out[-2]:
            out[-2] += out[-1]
            out.pop()
        return out

    left = grow(inner[0] - lo)[::-1]
    right = grow(hi - inner[1])
    return np.array(left + mid + right)


def run(ws, d=20.0, nstp_per_yr=12, years=20.0, inj_ssm=True, tref=TNAT, kts_from_bulk=True,
        use_vsc=True, quiet=True):
    os.makedirs(ws, exist_ok=True)
    delr = axis(0.0, LX, INNER_X, d)
    delc = axis(0.0, LY, INNER_Y, d)[::-1]   # row 0 at the north (y = LY)
    xc = np.cumsum(delr) - delr / 2
    yc = LY - (np.cumsum(delc) - delc / 2)
    ncol, nrow = len(delr), len(delc)
    # layers: caprock (5, thick->thin), aquifer (1), base (5, thin->thick)
    dz = CONF_DZ[::-1] + [40.0] + CONF_DZ
    nlay = len(dz)
    top = 0.0
    botm = top - np.cumsum(dz)
    iaq = len(CONF_DZ)

    def cell(x, y):
        return int(np.argmin(abs(yc - y))), int(np.argmin(abs(xc - x)))

    rp, cp = cell(XP, YW)
    ri, ci = cell(XI, YW)
    ro, co = cell(XOBS, YW)
    assert abs(xc[cp] - XP) < 1e-6 and abs(yc[rp] - YW) < 1e-6 and abs(xc[ci] - XI) < 1e-6 and abs(xc[co] - XOBS) < 1e-6

    # hydraulic conductivity of the aquifer (zones assigned by cell centre)
    X, Y = np.meshgrid(xc, yc)
    kaq = np.full((nrow, ncol), 6.0)
    kaq[np.abs((Y - 1500.0) - 0.35 * (X - 2000.0)) < 100.0] = 18.0
    kaq[(X - 2000.0) ** 2 + (Y - 1800.0) ** 2 < 250.0 ** 2] = 1.5
    k = np.full((nlay, nrow, ncol), 1.0e-5)
    k[iaq] = kaq
    k33 = k.copy()

    def lay(arr_aq, arr_cl):
        a = np.full((nlay, nrow, ncol), arr_cl, dtype=float)
        a[iaq] = arr_aq
        return a

    por = lay(AQ["por"], CL["por"])
    rhos = lay(AQ["rhos"], CL["rhos"])
    cps = lay(AQ["cps"], CL["cps"])
    if kts_from_bulk:
        kts_aq = (AQ["lam"] - AQ["por"] * KTW) / (1 - AQ["por"])
        kts_cl = (CL["lam"] - CL["por"] * KTW) / (1 - CL["por"])
    else:
        kts_aq, kts_cl = AQ["lam"], CL["lam"]
    kts = lay(kts_aq * WSEC, kts_cl * WSEC)

    sim = flopy.mf6.MFSimulation(sim_name="mhd01", sim_ws=ws, exe_name=MF6)
    nstp = int(round(years * nstp_per_yr))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(years * YR, nstp, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-5, inner_dvclose=1e-7,
                               linear_acceleration="BICGSTAB", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=top, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, k=k, k33=k33, icelltype=0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1.0e-6, transient={0: True})
    wel = [[(iaq, rp, cp), -Q, TNAT], [(iaq, ri, ci), Q, TINJ]]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, auxiliary=["TEMPERATURE"], pname="WEL")
    chd = []
    for r in range(nrow):
        for c in range(ncol):
            if r in (0, nrow - 1) or c in (0, ncol - 1):
                chd.append([(iaq, r, c), H0, TNAT])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="CHD")
    if use_vsc:
        flopy.mf6.ModflowGwfvsc(gwf, viscref=voss(tref), temperature_species_name="TEMPERATURE",
                                thermal_formulation="NONLINEAR", thermal_a2=10.0, thermal_a3=248.37,
                                thermal_a4=133.15, nviscspecies=1,
                                packagedata=[(0, 0.0, tref, "gwe", "TEMPERATURE")])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gobs = flopy.mf6.ModflowUtlobs(gwf, continuous={"gwf_obs.csv": [("hobs", "HEAD", (iaq, ro, co)),
                                                                    ("hinj", "HEAD", (iaq, ri, ci)),
                                                                    ("hprod", "HEAD", (iaq, rp, cp))]})

    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    imse = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-4, inner_dvclose=1e-6,
                                linear_acceleration="BICGSTAB", filename="gwe.ims")
    sim.register_ims_package(imse, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=top, botm=botm)
    flopy.mf6.ModflowGweic(gwe, strt=TNAT)
    flopy.mf6.ModflowGweadv(gwe, scheme="TVD")
    flopy.mf6.ModflowGwecnd(gwe, alh=5.0, ath1=0.5, ath2=0.5, ktw=KTW * WSEC, kts=kts)
    flopy.mf6.ModflowGweest(gwe, porosity=por, heat_capacity_solid=cps, density_solid=rhos,
                            heat_capacity_water=4184.0, density_water=1000.0)
    src = [["CHD", "AUX", "TEMPERATURE"]]
    if inj_ssm:
        src.append(["WEL", "AUX", "TEMPERATURE"])
    flopy.mf6.ModflowGwessm(gwe, sources=src)
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    eobs = flopy.mf6.ModflowUtlobs(gwe, continuous={"gwe_obs.csv": [("tprod", "TEMPERATURE", (iaq, rp, cp)),
                                                                    ("tobs", "TEMPERATURE", (iaq, ro, co))]})
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=quiet)
    if not ok:
        raise RuntimeError("mf6 failed")
    h = np.genfromtxt(os.path.join(ws, "gwf_obs.csv"), delimiter=",", names=True)
    t = np.genfromtxt(os.path.join(ws, "gwe_obs.csv"), delimiter=",", names=True)
    res = {"production_temp_20yr_C": float(t["TPROD"][-1]),
           "head_rise_obs_20yr_m": float(h["HOBS"][-1] - H0),
           "tprod_series": [float(v) for v in t["TPROD"][nstp_per_yr - 1::nstp_per_yr]],
           "hinj_minus_h0": float(h["HINJ"][-1] - H0), "hprod_minus_h0": float(h["HPROD"][-1] - H0),
           "nrow": nrow, "ncol": ncol}
    return res


if __name__ == "__main__":
    ws = os.path.join(WSROOT, "ws")
    r = run(ws)
    ans = {"production_temp_20yr_C": round(r["production_temp_20yr_C"], 3),
           "head_rise_obs_20yr_m": round(r["head_rise_obs_20yr_m"], 4)}
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=2)
    json.dump(r, open(os.path.join(HERE, "run_details.json"), "w"), indent=2)
    print(ans)
    print(r)

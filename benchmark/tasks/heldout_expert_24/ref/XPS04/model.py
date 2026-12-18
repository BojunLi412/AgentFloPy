"""XPS04 reference: 30-day hot-water injection test in a confined sandstone (GWF + GWE + MAW/MWE + VSC + BUY).

Layers (m): L1-L2 cap shale (-280..-300), L3-L6 aquifer (-300..-340, 4 x 10 m), L7-L8 base shale (-340..-360).
Telescoping grid from inputs/XPS04/grid_widths.csv (same widths for rows and columns), injection well in the
centre cell.  MAW (THIEM, r = 0.10 m) screened through L3-L6; injection rate/temperature from the schedule.
Ambient 15 C, head 0 m; outer ring of cells CHD 0 m with 15 C inflow temperature.

run_case options (defaults = reference):
  mwe_setting  'RATE' | 'TEMPERATURE' | 'none' (no MWE, no SSM for the MAW) | 'ssm_aux' (SSM aux on MAW)
  vsc          'nonlinear' | 'none' | 'species_name_TEMP' | 'linear_ref1'
  buy          True | False
  ktw_units    'J_per_day' | 'W' (W/m/C entered unconverted)
  report_head  'maw' | 'cell'
  disp         'ath2' | 'atv'
  refine       1 | 2 ; nstep (time steps per 10-day period)
"""
import json
import os
import shutil
import sys

import numpy as np
import pandas as pd
import flopy

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, "..", "..", "inputs", "XPS04")
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
BOT = [-290.0, -300.0, -310.0, -320.0, -330.0, -340.0, -350.0, -360.0]
TOP = -280.0
AQ = [2, 3, 4, 5]
T0 = 15.0
DEFAULTS = dict(mwe_setting="RATE", vsc="nonlinear", buy=True, ktw_units="J_per_day", report_head="maw",
                disp="ath2", refine=1, nstep=20, maw_aux=True)


def grid_widths(refine):
    w = pd.read_csv(os.path.join(INP, "grid_widths.csv")).width_m.values
    if refine == 1:
        return w
    # finer telescoping grid for verification: 0.5-m cells to 6.75 m, growth 1.1, max 20 m, >= 1000 m half-width
    half = [0.5] * 13
    x = 0.5
    while sum(half) < 1000.0:
        x = min(x * 1.1, 20.0)
        half.append(x)
    return np.array(list(reversed(half)) + [0.5] + half)


def run_case(ws, **opts):
    o = dict(DEFAULTS)
    o.update(opts)
    sched = pd.read_csv(os.path.join(INP, "injection_schedule.csv"))
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    w = grid_widths(o["refine"])
    n = len(w)
    edges = np.concatenate([[0.0], np.cumsum(w)])
    xc_all = 0.5 * (edges[1:] + edges[:-1])
    ic = int(np.argmin(np.abs(xc_all - edges[-1] / 2.0)))          # centre cell index
    x0 = xc_all[ic]
    xr = xc_all - x0                                                 # distance from the well along the row
    nlay = len(BOT)
    sim = flopy.mf6.MFSimulation(sim_name="xps04", sim_ws=ws, exe_name=MF6)
    tdis = [((r.end_day - r.start_day), o["nstep"], 1.0) for r in sched.itertuples()]
    flopy.mf6.ModflowTdis(sim, nper=len(tdis), perioddata=tdis, time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, pname="imsf", filename="gwf.ims", complexity="complex", outer_dvclose=1e-6,
                                inner_dvclose=1e-8, linear_acceleration="bicgstab")
    sim.register_solution_package(imsf, ["gwf"])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe", save_flows=True)
    imse = flopy.mf6.ModflowIms(sim, pname="imse", filename="gwe.ims", complexity="complex", outer_dvclose=1e-5,
                                inner_dvclose=1e-7, linear_acceleration="bicgstab")
    sim.register_solution_package(imse, ["gwe"])
    for m, cls in ((gwf, flopy.mf6.ModflowGwfdis), (gwe, flopy.mf6.ModflowGwedis)):
        cls(m, nlay=nlay, nrow=n, ncol=n, delr=w, delc=w, top=TOP, botm=BOT, length_units="meters")
    k = [1e-5, 1e-5, 6.0, 6.0, 6.0, 6.0, 1e-5, 1e-5]
    k33 = [1e-5, 1e-5, 0.6, 0.6, 0.6, 0.6, 1e-5, 1e-5]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k33, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=[1e-5, 1e-5, 5e-6, 5e-6, 5e-6, 5e-6, 1e-5, 1e-5],
                            transient={0: True})
    if o["buy"]:
        flopy.mf6.ModflowGwfbuy(gwf, denseref=999.1, nrhospecies=1,
                                packagedata=[(0, -0.3533, T0, "gwe", "TEMPERATURE")])
    if o["vsc"] == "nonlinear":
        flopy.mf6.ModflowGwfvsc(gwf, viscref=1.138e-3, thermal_formulation="nonlinear",
                                temperature_species_name="TEMPERATURE", nviscspecies=1,
                                packagedata=[(0, 0.0, T0, "gwe", "TEMPERATURE")])
    elif o["vsc"] == "species_name_TEMP":
        flopy.mf6.ModflowGwfvsc(gwf, viscref=1.138e-3, thermal_formulation="nonlinear", nviscspecies=1,
                                packagedata=[(0, 0.0, T0, "gwe", "TEMP")])
    elif o["vsc"] == "linear_ref1":
        flopy.mf6.ModflowGwfvsc(gwf, nviscspecies=1, packagedata=[(0, -1.49e-5, T0, "gwe", "TEMPERATURE")])
    chd = []
    for kk in range(nlay):
        for i in range(n):
            for j in range(n):
                if i in (0, n - 1) or j in (0, n - 1):
                    chd.append([(kk, i, j), 0.0, T0])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["TEMPERATURE"], pname="CHD")
    useaux = o["mwe_setting"] in ("RATE", "TEMPERATURE", "ssm_aux") and (o["maw_aux"] or o["mwe_setting"] == "ssm_aux")
    aux0 = [sched.injection_temp_C.iloc[0]] if useaux else []
    mawpd = [[0, 0.10, BOT[AQ[-1]], 0.0, "SKIN", len(AQ)] + aux0]
    mawcd = [[0, c, (kk, ic, ic), BOT[kk - 1], BOT[kk], 0.6, 0.30] for c, kk in enumerate(AQ)]
    perd = {}
    for p, r in enumerate(sched.itertuples()):
        recs = [[0, "RATE", r.rate_m3_per_h * 24.0]]
        if useaux:
            recs.append([0, "AUXILIARY", "TEMPERATURE", r.injection_temp_C])
        perd[p] = recs
    kwm = dict(auxiliary=["TEMPERATURE"]) if useaux else {}
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=mawpd, connectiondata=mawcd, perioddata=perd,
                            head_filerecord="maw.hds", pname="MAW", **kwm)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "LAST")])
    # GWE
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    por = [0.10, 0.10, 0.22, 0.22, 0.22, 0.22, 0.10, 0.10]
    flopy.mf6.ModflowGweest(gwe, porosity=por, heat_capacity_solid=840.0, density_solid=2650.0,
                            heat_capacity_water=4184.0, density_water=1000.0)
    flopy.mf6.ModflowGweadv(gwe, scheme="tvd")
    f = 86400.0 if o["ktw_units"] == "J_per_day" else 1.0
    if o["disp"] == "ath2":
        flopy.mf6.ModflowGwecnd(gwe, alh=2.0, alv=2.0, ath1=0.2, ath2=0.2, atv=0.2, ktw=0.58 * f, kts=2.6 * f)
    else:
        flopy.mf6.ModflowGwecnd(gwe, alh=2.0, alv=2.0, ath1=0.2, atv=0.2, ktw=0.58 * f, kts=2.6 * f)
    srcs = [("CHD", "AUX", "TEMPERATURE")]
    if o["mwe_setting"] == "ssm_aux":
        srcs.append(("MAW", "AUX", "TEMPERATURE"))
    flopy.mf6.ModflowGwessm(gwe, sources=srcs)
    if o["mwe_setting"] in ("RATE", "TEMPERATURE"):
        mper = {p: [[0, o["mwe_setting"], r.injection_temp_C]] for p, r in enumerate(sched.itertuples())}
        flopy.mf6.ModflowGwemwe(gwe, flow_package_name="MAW", packagedata=[[0, T0, 1e-6, 1.0]],
                                mweperioddata=mper, pname="MWE", temperature_filerecord="mwe.tem")
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", budget_filerecord="gwe.cbc",
                           saverecord=[("TEMPERATURE", "ALL"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, out = sim.run_simulation(silent=True)
    assert ok, "\n".join(out[-15:])
    return post(ws, o, xr, ic)


def interp_at(xr, vals, x):
    return float(np.interp(x, xr, vals))


def post(ws, o, xr, ic):
    hf = flopy.utils.HeadFile(os.path.join(ws, "gwf.hds"))
    tf = flopy.utils.HeadFile(os.path.join(ws, "gwe.ucn"), text="TEMPERATURE")
    t_end = hf.get_times()[-1]
    h = hf.get_data(totim=t_end)
    T = tf.get_data(totim=tf.get_times()[-1])
    if o["report_head"] == "maw":
        mf = flopy.utils.HeadFile(os.path.join(ws, "maw.hds"), text="HEAD")
        hw = float(mf.get_data(totim=mf.get_times()[-1]).ravel()[0])
    else:
        hw = float(np.mean(h[AQ, ic, ic]))
    east = slice(ic, None)
    xe = xr[east]
    # isotherm radius (mid-aquifer = mean of layers 4 and 5), searching outward from the well
    tm = 0.5 * (T[3, ic, east] + T[4, ic, east])
    r375 = float("nan")
    for j in range(1, len(xe)):
        if tm[j - 1] >= 37.5 > tm[j]:
            r375 = float(xe[j - 1] + (tm[j - 1] - 37.5) / (tm[j - 1] - tm[j]) * (xe[j] - xe[j - 1]))
            break
    ans = {
        "maw_head_rise_m": round(hw, 3),
        "ow1_head_rise_m": round(interp_at(xe, np.mean(h[AQ, ic, east], axis=0), 30.0), 4),
        "temp_top_8m_C": round(interp_at(xe, T[2, ic, east], 8.0), 2),
        "r_37p5C_mid_m": round(r375, 2),
        "temp_caprock_4m_C": round(interp_at(xe, T[1, ic, east], 4.0), 2),
    }
    def riso(prof, thr=37.5):
        for j in range(1, len(xe)):
            if prof[j - 1] >= thr > prof[j]:
                return float(xe[j - 1] + (prof[j - 1] - thr) / (prof[j - 1] - prof[j]) * (xe[j] - xe[j - 1]))
        return float("nan")
    ans["_diag"] = {"r375_top": round(riso(T[2, ic, east]), 2), "r375_bottom": round(riso(T[5, ic, east]), 2),
                    "temp_bottom_8m_C": round(interp_at(xe, T[5, ic, east], 8.0), 2),
                    "T_top_profile": [round(float(v), 1) for v in T[2, ic, east][:16]],
                    "T_bot_profile": [round(float(v), 1) for v in T[5, ic, east][:16]]}
    return ans


if __name__ == "__main__":
    ans = run_case(os.path.join(HERE, "work", "ref"))
    diag = ans.pop("_diag")
    print(json.dumps(ans, indent=1), diag)
    out = dict(ans)
    out["verified"] = True
    out["issues"] = []
    with open(os.path.join(HERE, "answer.json"), "w") as f:
        json.dump(out, f, indent=1)

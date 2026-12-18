"""HPK04 reference: legacy mecoprop plume (linear sorption, dissolved-phase decay) discharging to a creek (SFR+SFT).

Time 0 = 1 Jan 1975. Lagoon leaks 1975-1995. Answer at 1 Jan 2030 (t = 55 yr) plus peak gauge conc 1975-2100.
trap variants:
  'grain_density'   : bulk_density set to the grain density 2.65 g/cm3 instead of (1-n)*2.65
  'decay_sorbed'    : decay applied to the sorbed phase too (decay_sorbed = decay)
  'lagoon_no_ssm'   : lagoon leachate recharge not listed in SSM
  'no_time_conv'    : SFR TIME_CONVERSION not set
"""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
FT = 0.3048
YR = 365.25


def run(ws, trap=None, refine=1, dt_yr=0.25, t_end_yr=125.0, scheme="TVD"):
    os.makedirs(ws, exist_ok=True)
    d = 25.0 / refine
    Lx, Ly = 1500.0, 1000.0
    ncol, nrow = int(Lx / d), int(Ly / d)
    top, bot = 108.0, 78.0
    xc = (np.arange(ncol) + 0.5) * d
    yc = Ly - (np.arange(nrow) + 0.5) * d
    X, Y = np.meshgrid(xc, yc)
    k = np.full((nrow, ncol), 45.0 * FT)          # 45 ft/d
    k[(X > 500) & (X < 1100) & (Y < 300)] = 8.0 * FT   # silty lens 8 ft/d
    n = 0.32
    rho_s = 2650.0  # kg/m3
    rho_b = 2650.0 if trap == "grain_density" else (1 - n) * rho_s
    kd = 0.35e-3   # 0.35 L/kg -> m3/kg
    lam = np.log(2) / (10.0 * YR)
    rch = 0.250 / YR
    lag = 0.60 / YR
    c_lag = 3000.0  # ug/L
    lag_mask = (X > 700) & (X < 850) & (Y > 400) & (Y < 550)
    # stream: column with x in 1400-1425 (one reach per row, north -> south)
    jst = int(1400.0 / d)
    jst_cols = list(range(jst, int(1425.0 / d)))
    nre_per = 1
    # time
    per = [(20 * YR, int(round(20 / dt_yr)), 1.0), (35 * YR, int(round(35 / dt_yr)), 1.0),
           ((t_end_yr - 55) * YR, int(round((t_end_yr - 55) / dt_yr)), 1.0)]
    sim = flopy.mf6.MFSimulation(sim_name="hpk04", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=3, perioddata=per)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8,
                                outer_maximum=500, filename="gwf.ims", pname="imsf")
    sim.register_ims_package(imsf, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=bot)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k)
    flopy.mf6.ModflowGwfic(gwf, strt=102.0)
    flopy.mf6.ModflowGwfsto(gwf, steady_state={0: True, 1: True, 2: True})
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[((0, i, j), rch) for i in range(nrow) for j in range(ncol)],
                            pname="rch")
    lagc = [(0, i, j) for i in range(nrow) for j in range(ncol) if lag_mask[i, j]]
    flopy.mf6.ModflowGwfrch(gwf, auxiliary=["CONCENTRATION"],
                            stress_period_data={0: [(c, lag, c_lag) for c in lagc], 1: [], 2: []},
                            pname="lagoon", filename="gwf.lagoon.rch")
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONCENTRATION"],
                            stress_period_data=[((0, i, 0), 104.5, 0.0) for i in range(nrow)], pname="chd")
    # SFR
    nreach = nrow
    rlen = d
    slope = 0.002
    rtp = 101.0 - slope * (np.arange(nreach) + 0.5) * rlen
    pd, cd = [], []
    for r in range(nreach):
        ncon = 1 if r in (0, nreach - 1) else 2
        pd.append((r, (0, r, jst), rlen, 6.0, slope, rtp[r], 0.3, 0.5, 0.04, ncon, 1.0, 0))
        c = [r]
        if r > 0:
            c.append(r - 1)
        if r < nreach - 1:
            c.append(-(r + 1))
        cd.append(c)
    kw = {} if trap == "no_time_conv" else {"time_conversion": 86400.0}
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=nreach, packagedata=pd, connectiondata=cd,
                            perioddata={0: [(0, "INFLOW", 0.04 * 86400.0)]},
                            stage_filerecord="gwf.sfr.stg", budget_filerecord="gwf.sfr.cbc", pname="sfr", **kw)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "ALL")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, complexity="moderate", linear_acceleration="BICGSTAB",
                                outer_dvclose=1e-6, inner_dvclose=1e-8, filename="gwt.ims", pname="imst")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=bot)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=n, sorption="linear", bulk_density=rho_b, distcoef=kd,
                            first_order_decay=True, decay=lam,
                            decay_sorbed=lam if trap == "decay_sorbed" else 0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=25.0, ath1=2.5)
    src = [("chd", "AUX", "CONCENTRATION")]
    if trap != "lagoon_no_ssm":
        src.append(("lagoon", "AUX", "CONCENTRATION"))
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    flopy.mf6.ModflowGwtsft(gwt, flow_package_name="sfr", packagedata=[(r, 0.0) for r in range(nreach)],
                            reachperioddata={0: [(0, "INFLOW", 0.0)]},
                            concentration_filerecord="gwt.sft.ucn", budget_filerecord="gwt.sft.cbc", pname="sft")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok or "Normal termination" not in open(os.path.join(ws, "mfsim.lst")).read():
        raise RuntimeError(f"MF6 failed in {ws}")
    cf = flopy.utils.HeadFile(os.path.join(ws, "gwt.sft.ucn"), text="CONCENTRATION")
    times = np.array(cf.get_times()) / YR
    call = np.asarray(cf.get_alldata()).reshape(len(times), -1)[:, nreach - 1]
    i55 = int(np.argmin(np.abs(times - 55.0)))
    sb = flopy.utils.CellBudgetFile(os.path.join(ws, "gwt.sft.cbc"))
    gwfm = sb.get_data(text="GWF")
    stimes = np.array(sb.get_times())
    rate = np.array([float(g["q"].sum()) for g in gwfm])  # mg/d (ug/L * m3/d), net aquifer -> creek
    dts = np.diff(np.concatenate([[0.0], stimes]))
    m = stimes <= 55.0 * YR + 1e-6
    cum = float((rate[m] * dts[m]).sum()) / 1e6  # kg
    ip = int(np.argmax(call))
    return {"cum_mass_to_creek_1975_2030_kg": cum,
            "peak_conc_gauge_ug_per_L": float(call[ip]),
            "_peak_year": 1975.0 + float(times[ip]),
            "_conc_2030": float(call[i55]),
            "_total_mass_to_creek_kg": float((rate * dts).sum()) / 1e6}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    res = run(os.path.join(here, "run"))
    print(res)
    json.dump({k: round(v, 4) for k, v in res.items() if not k.startswith("_")},
              open(os.path.join(here, "answer.json"), "w"), indent=1)

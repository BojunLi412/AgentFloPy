"""MPK06 reference: SFR + SFT nitrate in a gaining valley stream (GWF-GWT, steady flow, long transient transport).

trap variants:
  'sft_inflow_conc0' : SFT INFLOW concentrations not set (default 0 for upstream inflow and WWTP effluent)
  'rch_no_ssm'       : recharge nitrate not passed to SSM (recharge enters aquifer clean)
  'no_time_conv'     : SFR TIME_CONVERSION left at default (Manning in seconds) in a day-based model
"""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
MGD = 3785.411784  # m3/d per million US gallons per day


def run(ws, trap=None, refine=1, nyears=80.0, dt_years=0.25):
    os.makedirs(ws, exist_ok=True)
    L, W = 3000.0, 1500.0
    d = 50.0 / refine
    ncol, nrow = int(L / d), int(W / d)
    top, bot = 106.0, 76.0
    # heterogeneous K: 30 m/d west of x=1800 m, 70 m/d east; 12 m/d clayey zone north of y=1100 m
    xc = (np.arange(ncol) + 0.5) * d
    yc = W - (np.arange(nrow) + 0.5) * d
    X, Y = np.meshgrid(xc, yc)
    k = np.where(X < 1800.0, 30.0, 70.0)
    k = np.where(Y > 1100.0, 12.0, k)
    rch = 0.400 / 365.25  # 400 mm/yr
    # stream along y = 700 m
    irow = int(700.0 / d)  # row index whose centre is near y=700 (from top: y=W-(i+.5)d)
    irow = int(np.argmin(np.abs(yc - 725.0)))
    sinu = 1.1
    nreach = ncol
    rlen = d * sinu
    slope = 0.0012
    rwid, rbth, rhk, man = 12.0, 0.5, 0.3, 0.035
    rtp0 = 100.0
    s_along = (np.arange(nreach) + 0.5) * rlen
    rtp = rtp0 - slope * s_along

    nper = 1
    perlen = nyears * 365.25
    nstp = int(round(nyears / dt_years))
    sim = flopy.mf6.MFSimulation(sim_name="mpk06", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=nper, perioddata=[(perlen, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims_f = flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8, outer_maximum=500,
                                 filename="gwf.ims", pname="ims_gwf")
    sim.register_ims_package(ims_f, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=bot)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=99.0)
    flopy.mf6.ModflowGwfsto(gwf, steady_state={0: True}, transient={})
    # recharge with nitrate concentration aux
    rch_c = 14.0
    rch_spd = [((0, i, j), rch, rch_c) for i in range(nrow) for j in range(ncol)]
    flopy.mf6.ModflowGwfrch(gwf, auxiliary=["CONCENTRATION"], stress_period_data=rch_spd, pname="rch")
    # upgradient (west) and downgradient (east) heads, with inflow concentration aux
    chd = []
    for i in range(nrow):
        chd.append(((0, i, 0), 102.5, 4.0))
        chd.append(((0, i, ncol - 1), 96.2, 0.0))
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONCENTRATION"], stress_period_data=chd, pname="chd")
    pd = []
    cd = []
    for r in range(nreach):
        ncon = 1 if r in (0, nreach - 1) else 2
        pd.append((r, (0, irow, r), rlen, rwid, slope, rtp[r], rbth, rhk, man, ncon, 1.0, 0))
        c = [r]
        if r > 0:
            c.append(r - 1)
        if r < nreach - 1:
            c.append(-(r + 1))
        cd.append(c)
    q_up = 0.12 * 86400.0
    q_eff = 1.2 * MGD
    r_eff = int(round(1050.0 / rlen - 0.5)) if refine == 1 else None
    # effluent outfall at channel distance ~1050-1100 m from the upstream model edge -> reach containing s=1075 m
    r_eff = int(np.argmin(np.abs(s_along - 1072.5)))
    spd = [(0, "INFLOW", q_up), (r_eff, "INFLOW", q_eff)]
    kw = {} if trap == "no_time_conv" else {"time_conversion": 86400.0}
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=nreach, packagedata=pd, connectiondata=cd, perioddata={0: spd},
                            stage_filerecord="gwf.sfr.stg", budget_filerecord="gwf.sfr.cbc",
                            save_flows=True, pname="sfr", **kw)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims_t = flopy.mf6.ModflowIms(sim, complexity="moderate", linear_acceleration="BICGSTAB",
                                 outer_dvclose=1e-7, inner_dvclose=1e-9, filename="gwt.ims", pname="ims_gwt")
    sim.register_ims_package(ims_t, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=bot)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    lam = np.log(2.0) / (8.0 * 365.25)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.28, first_order_decay=True, decay=lam)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=20.0, ath1=2.0, diffc=0.0)
    srcs = [("chd", "AUX", "CONCENTRATION")]
    if trap != "rch_no_ssm":
        srcs.append(("rch", "AUX", "CONCENTRATION"))
    flopy.mf6.ModflowGwtssm(gwt, sources=srcs)
    sft_spd = [] if trap == "sft_inflow_conc0" else [(0, "INFLOW", 1.2), (r_eff, "INFLOW", 22.0)]
    flopy.mf6.ModflowGwtsft(gwt, flow_package_name="sfr", packagedata=[(r, 0.0) for r in range(nreach)],
                            reachperioddata={0: sft_spd} if sft_spd else None,
                            concentration_filerecord="gwt.sft.ucn", budget_filerecord="gwt.sft.cbc",
                            save_flows=True, pname="sft")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    lst = open(os.path.join(ws, "mfsim.lst")).read()
    if not ok or "Normal termination" not in lst:
        raise RuntimeError(f"MF6 failed in {ws}")
    cf = flopy.utils.HeadFile(os.path.join(ws, "gwt.sft.ucn"), text="CONCENTRATION")
    c_all = cf.get_alldata()[:, 0, 0, :] if cf.get_alldata().ndim == 4 else cf.get_alldata()
    c_all = np.asarray(cf.get_alldata()).reshape(len(cf.get_times()), -1)
    c_gauge = float(c_all[-1, nreach - 1])
    c_prev = float(c_all[-21, nreach - 1])  # 5 yr earlier, steadiness check
    bf = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.sfr.cbc"))
    ext = bf.get_data(text="EXT-OUTFLOW")[-1]
    qout = -float(ext["q"][ext["node"] == nreach].sum())  # m3/d leaving last reach
    gw = bf.get_data(text="GWF")[-1]
    stg = flopy.utils.HeadFile(os.path.join(ws, "gwf.sfr.stg"), text="STAGE").get_data().ravel()
    load = qout * c_gauge / 1000.0  # g/m3 * m3/d -> kg/d
    return {"nitrate_gauge_mg_per_L": c_gauge, "nitrate_load_gauge_kg_per_d": load,
            "_qout_m3s": qout / 86400.0, "_c_5yr_earlier": c_prev, "_net_gw_to_stream_m3s": -float(gw["q"].sum()) / 86400.0,
            "_depth_gauge_m": float(stg[-1] - rtp[-1])}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    res = run(os.path.join(here, "run"))
    print(res)
    ans = {k: round(v, 4) for k, v in res.items() if not k.startswith("_")}
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)

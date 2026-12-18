"""MRT01 reference: chloride reaching a riverside supply well from several inflows
(regional inflow, induced river infiltration, landfill leachate, areal recharge), heterogeneous K.
Units: m, d, mg/L (= g/m3)."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "MRT01")
YR = 365.25
P = dict(nrow=60, ncol=100, dx=20.0, top=20.0, bot=5.0, k_bg=40.0, k_ch=120.0, h_west=38.0,
         riv_stage=30.0, riv_bot=28.0, riv_cond=1500.0, rch_mmyr=180.0, rch_conc=3.0,
         lf_mmyr=400.0, lf_conc=1500.0, q_well=6000.0, well=(29, 84), por=0.28, al=15.0, at=1.5,
         c_west=40.0, c_riv=95.0, c_init=40.0, tend=15 * YR, dt=10.0, xt3d=True,
         ssm_chd=True, ssm_riv=True)


def k_field(p):
    k = np.full((p["nrow"], p["ncol"]), p["k_bg"])
    # buried gravel channel: rows 21-35 (y = 400-700 m from the north edge), columns 31-100
    k[20:35, 30:] = p["k_ch"]
    return k


def run(ws, **over):
    p = dict(P, **over)
    nr, nc = p["nrow"], p["ncol"]
    sim = flopy.mf6.MFSimulation(sim_name="mrt01", sim_ws=ws, exe_name=MF6)
    nstp = int(np.ceil(p["tend"] / p["dt"]))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(p["tend"], nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="simple", inner_dvclose=1e-8, outer_dvclose=1e-7)
    sim.register_ims_package(imsf, ["gwf"])
    dis = dict(nlay=1, nrow=nr, ncol=nc, delr=p["dx"], delc=p["dx"], top=p["top"], botm=p["bot"])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=34.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k_field(p))
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONC"], pname="CHD",
                            stress_period_data=[((0, i, 0), p["h_west"], p["c_west"]) for i in range(nr)])
    flopy.mf6.ModflowGwfriv(gwf, auxiliary=["CONC"], pname="RIV",
                            stress_period_data=[((0, i, nc - 1), p["riv_stage"], p["riv_cond"], p["riv_bot"], p["c_riv"])
                                                for i in range(nr)])
    rch = np.full((nr, nc), p["rch_mmyr"] / 1000 / YR); conc = np.full((nr, nc), p["rch_conc"])
    # landfill footprint x = 600-800 m, y = 500-700 m from north edge -> rows 26-35, cols 31-40
    rch[25:35, 30:40] = p["lf_mmyr"] / 1000 / YR; conc[25:35, 30:40] = p["lf_conc"]
    rlist = [((0, i, j), rch[i, j], conc[i, j]) for i in range(nr) for j in range(nc)]
    flopy.mf6.ModflowGwfrch(gwf, auxiliary=["CONC"], pname="RCH", stress_period_data=rlist)
    flopy.mf6.ModflowGwfwel(gwf, pname="WEL", stress_period_data=[((0,) + tuple(p["well"]), -p["q_well"])])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB", outer_maximum=100, inner_maximum=300,
                                inner_dvclose=1e-8, outer_dvclose=1e-6)
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=p["c_init"])
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=p["al"], ath1=p["at"], diffc=0.0, xt3d_off=not p["xt3d"])
    flopy.mf6.ModflowGwtmst(gwt, porosity=p["por"])
    src = [("RCH", "AUX", "CONC")]
    if p["ssm_chd"]:
        src.append(("CHD", "AUX", "CONC"))
    if p["ssm_riv"]:
        src.append(("RIV", "AUX", "CONC"))
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    ucn = gwt.output.concentration()
    t = np.array(ucn.get_times())
    i, j = p["well"]
    cw = np.array([ucn.get_data(totim=tt)[0, i, j] for tt in t])
    out = {"chloride_well_2yr_mg_per_L": float(np.interp(2 * YR, t, cw)),
           "chloride_well_15yr_mg_per_L": float(np.interp(15 * YR, t, cw))}
    # diagnostics: water budget
    bud = gwf.output.budget()
    rv = bud.get_data(text="RIV")[0]["q"]
    ch = bud.get_data(text="CHD")[0]["q"]
    out["_diag"] = {"riv_in": float(rv[rv > 0].sum()), "riv_out": float(-rv[rv < 0].sum()),
                    "chd_in": float(ch[ch > 0].sum()), "head_well": float(gwf.output.head().get_data()[0, i, j])}
    return out


if __name__ == "__main__":
    ans = run(os.path.join(RUNROOT, "run"))
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans)

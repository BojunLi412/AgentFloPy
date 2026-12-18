"""MRT05 reference: salinisation of a shallow irrigated aquifer; groundwater ET removes water but not salt,
irrigation return flow, canal seepage and regional inflow add salt, drains export it.
Units: m, d, TDS mg/L (= g/m3)."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "MRT05")
YR = 365.25
P = dict(nrow=40, ncol=80, dx=30.0, top=100.0, bot=85.0, K=8.0, sy=0.15, h_west=99.0, c_west=450.0,
         canal_stage=99.8, canal_bot=98.5, canal_cond=300.0, c_canal=350.0,
         rch_mmyr=220.0, c_rch=900.0, et_mmyr=900.0, et_ext=2.5,
         drn_elev=97.0, drn_cond=600.0, drn_row=25,
         por=0.30, al=20.0, at=2.0, c_init=450.0, tend=25 * YR, dt=30.0,
         obs=(10, 40), et_in_ssm=True, canal_in_ssm=True, xt3d=True)


def run(ws, **over):
    p = dict(P, **over)
    nr, nc = p["nrow"], p["ncol"]
    sim = flopy.mf6.MFSimulation(sim_name="mrt05", sim_ws=ws, exe_name=MF6)
    nstp = int(np.ceil(p["tend"] / p["dt"]))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(p["tend"], nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="moderate", inner_maximum=500,
                                inner_dvclose=1e-9, outer_dvclose=1e-8, outer_maximum=500, linear_acceleration="BICGSTAB")
    sim.register_ims_package(imsf, ["gwf"])
    dis = dict(nlay=1, nrow=nr, ncol=nc, delr=p["dx"], delc=p["dx"], top=p["top"], botm=p["bot"])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=98.5)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=p["K"])
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONC"], pname="CHD",
                            stress_period_data=[((0, i, 0), p["h_west"], p["c_west"]) for i in range(nr)])
    flopy.mf6.ModflowGwfriv(gwf, auxiliary=["CONC"], pname="CANAL",
                            stress_period_data=[((0, 0, j), p["canal_stage"], p["canal_cond"], p["canal_bot"], p["c_canal"])
                                                for j in range(1, nc)])
    # drains: east boundary column and one interior east-west collector along row drn_row
    dcells = sorted(set([(i, nc - 1) for i in range(nr)] + [(p["drn_row"], j) for j in range(20, nc)]))
    flopy.mf6.ModflowGwfdrn(gwf, pname="DRN", stress_period_data=[((0, i, j), p["drn_elev"], p["drn_cond"]) for i, j in dcells])
    flopy.mf6.ModflowGwfrch(gwf, auxiliary=["CONC"], pname="RCH", stress_period_data=[
        ((0, i, j), p["rch_mmyr"] / 1000 / YR, p["c_rch"]) for i in range(nr) for j in range(nc)])
    flopy.mf6.ModflowGwfevt(gwf, auxiliary=["CONC"], pname="EVT", stress_period_data=[
        ((0, i, j), p["top"], p["et_mmyr"] / 1000 / YR, p["et_ext"], 0.0) for i in range(nr) for j in range(nc)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB", outer_maximum=100,
                                inner_maximum=300, inner_dvclose=1e-8, outer_dvclose=1e-6)
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=p["c_init"])
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=p["al"], ath1=p["at"], diffc=0.0, xt3d_off=not p["xt3d"])
    flopy.mf6.ModflowGwtmst(gwt, porosity=p["por"])
    src = [("CHD", "AUX", "CONC"), ("RCH", "AUX", "CONC")]
    if p["canal_in_ssm"]:
        src.append(("CANAL", "AUX", "CONC"))
    if p["et_in_ssm"]:
        src.append(("EVT", "AUXMIXED", "CONC"))   # ET removes water at zero concentration
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    c = gwt.output.concentration().get_data()[0]
    q = gwf.output.budget().get_data(text="DRN")[0]
    nodes = q["node"] - 1; qd = -q["q"]
    cd = c.ravel()[nodes]
    fw = float(np.sum(qd * cd) / np.sum(qd))
    out = {"tds_drain_outflow_25yr_mg_per_L": fw, "tds_obs_well_25yr_mg_per_L": float(c[p["obs"]]),
           "_unweighted_drain_mean": float(np.mean(cd)), "_unweighted_active_drains": float(np.mean(cd[qd > 0]))}
    h = gwf.output.head().get_data()[0]
    bud = gwf.output.budget()
    out["_diag"] = {"hmin": float(h.min()), "hmax": float(h.max()), "depth_min": float(p["top"] - h.max()),
                    "Q_drn": float(qd.sum()), "Q_et": float(-bud.get_data(text="EVT")[0]["q"].sum()),
                    "Q_rch": float(bud.get_data(text="RCH")[0]["q"].sum()),
                    "Q_canal": float(bud.get_data(text="RIV")[0]["q"].sum()),
                    "Q_chd": float(bud.get_data(text="CHD")[0]["q"].sum()), "ndrn_active": int((qd > 0).sum())}
    return out


if __name__ == "__main__":
    ans = run(os.path.join(RUNROOT, "run"))
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(json.dumps(ans, indent=1))

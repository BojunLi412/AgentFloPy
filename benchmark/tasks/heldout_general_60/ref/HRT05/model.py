"""HRT05 reference: sulfate build-up in a mine pit lake (LAK + LKT). Steady groundwater flow with the lake
stage at equilibrium (net evaporation is balanced by groundwater inflow and pit-wall runoff); transient
transport of sulfate in the aquifer and the lake. Several inflows with their own concentrations: west and east
fixed-head boundaries, recharge, rainfall on the lake, pit-wall runoff; evaporation removes pure water.
Units: m, d, mg/L (= g/m3)."""
import json, os
import numpy as np
import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "HRT05")
YR = 365.25
P = dict(n=28, dx=50.0, top=100.0, botm=(80.0, 60.0, 30.0), kh=(2.0, 1.0, 0.5), kv_ratio=0.1,
         pit=(10, 18, 14, 22), h_w=92.0, h_e=91.5, c_w=180.0, c_e=260.0, rch_mmyr=25.0, c_rch=25.0,
         rain_mmyr=250.0, evap_mmyr=1800.0, runoff_Ls=1.4, Ls_to_m3d=86.4, c_rain=3.0, c_runoff=1500.0,
         bedleak_bottom=0.02, lake_strt=75.0, c_lake0=120.0, c_aq0=200.0, por=(0.10, 0.08, 0.05),
         al=20.0, at=2.0, tend=30 * YR, dt=30.0, thresh=600.0,
         runoff_conc_set=True, east_in_ssm=True, conn_mode="correct", aq_ic=True)


def run(ws, **over):
    p = dict(P, **over)
    n = p["n"]; nl = 3
    r0, r1, c0, c1 = p["pit"]
    sim = flopy.mf6.MFSimulation(sim_name="hrt05", sim_ws=ws, exe_name=MF6)
    nstp = int(np.ceil(p["tend"] / p["dt"]))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(p["tend"], nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="complex", inner_maximum=500, outer_maximum=500,
                                inner_dvclose=1e-9, outer_dvclose=1e-8, linear_acceleration="BICGSTAB")
    sim.register_ims_package(imsf, ["gwf"])
    idomain = np.ones((nl, n, n), dtype=int)
    idomain[0:2, r0:r1, c0:c1] = 0
    dis = dict(nlay=nl, nrow=n, ncol=n, delr=p["dx"], delc=p["dx"], top=p["top"], botm=list(p["botm"]), idomain=idomain)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=92.0)
    kh = np.array(p["kh"])[:, None, None] * np.ones((nl, n, n))
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=kh, k33=kh * p["kv_ratio"], save_specific_discharge=True)
    chd = [((l, i, 0), p["h_w"], p["c_w"]) for l in range(nl) for i in range(n)] + \
          [((l, i, n - 1), p["h_e"], p["c_e"]) for l in range(nl) for i in range(n)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONC"], pname="CHD", stress_period_data=chd)
    rl = [((0, i, j), p["rch_mmyr"] / 1000 / YR, p["c_rch"]) for i in range(n) for j in range(n) if idomain[0, i, j] == 1]
    flopy.mf6.ModflowGwfrch(gwf, auxiliary=["CONC"], pname="RCH", stress_period_data=rl)
    # lake connections
    conn = []
    ic = 0
    tops = [p["top"]] + list(p["botm"][:-1])
    for i in range(r0, r1):
        for j in range(c0, c1):
            if p["conn_mode"] in ("correct", "vertical_only"):
                conn.append((0, ic, (2, i, j), "VERTICAL", p["bedleak_bottom"], 0.0, 0.0, 0.0, 0.0)); ic += 1
            else:   # trap: bottom connections declared horizontal
                conn.append((0, ic, (2, i, j), "HORIZONTAL", p["bedleak_bottom"], p["botm"][2], p["botm"][1], 25.0, 50.0)); ic += 1
    if p["conn_mode"] != "vertical_only":
        for l in range(2):
            for j in range(c0, c1):
                for i in (r0 - 1, r1):
                    conn.append((0, ic, (l, i, j), "HORIZONTAL", "NONE", p["botm"][l], tops[l], 25.0, 50.0)); ic += 1
            for i in range(r0, r1):
                for j in (c0 - 1, c1):
                    conn.append((0, ic, (l, i, j), "HORIZONTAL", "NONE", p["botm"][l], tops[l], 25.0, 50.0)); ic += 1
    flopy.mf6.ModflowGwflak(gwf, pname="LAK", save_flows=True, nlakes=1, noutlets=0,
                            packagedata=[(0, p["lake_strt"], len(conn))], connectiondata=conn,
                            perioddata=[(0, "RAINFALL", p["rain_mmyr"] / 1000 / YR), (0, "EVAPORATION", p["evap_mmyr"] / 1000 / YR),
                                        (0, "RUNOFF", p["runoff_Ls"] * p["Ls_to_m3d"])],
                            observations={"lak.obs.csv": [("stage", "STAGE", 1)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                inner_maximum=300, inner_dvclose=1e-8, outer_dvclose=1e-6)
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=p["c_aq0"] if p["aq_ic"] else 0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=p["al"], ath1=p["at"], ath2=p["at"], atv=p["at"], diffc=0.0)
    por = np.array(p["por"])[:, None, None] * np.ones((nl, n, n))
    flopy.mf6.ModflowGwtmst(gwt, porosity=por)
    # east CHD gets its own aux concentration; if trap, its CONC aux is ignored by giving SSM only RCH and a
    # separate west-CHD package
    src = [("RCH", "AUX", "CONC")]
    if p["east_in_ssm"]:
        src.append(("CHD", "AUX", "CONC"))
    else:
        src.append(("CHD", "AUX", "CONCW"))
    if not p["east_in_ssm"]:
        # rebuild CHD with an extra aux column that zeroes the east boundary concentration
        gwf.remove_package("CHD")
        chd = [((l, i, 0), p["h_w"], p["c_w"], p["c_w"]) for l in range(nl) for i in range(n)] + \
              [((l, i, n - 1), p["h_e"], p["c_e"], 0.0) for l in range(nl) for i in range(n)]
        flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONC", "CONCW"], pname="CHD", stress_period_data=chd)
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    lkt_pd = [(0, "RAINFALL", p["c_rain"]), (0, "EVAPORATION", 0.0)]
    if p["runoff_conc_set"]:
        lkt_pd.append((0, "RUNOFF", p["c_runoff"]))
    flopy.mf6.ModflowGwtlkt(gwt, flow_package_name="LAK", pname="LKT", packagedata=[(0, p["c_lake0"])],
                            budgetcsv_filerecord="lkt.bud.csv",
                            lakeperioddata=lkt_pd, observations={"lkt.obs.csv": [("clake", "CONCENTRATION", 1)]})
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    obs = pd.read_csv(os.path.join(ws, "lkt.obs.csv"))
    t = np.concatenate([[0.0], obs["time"].values]); c = np.concatenate([[p["c_lake0"]], obs["CLAKE"].values])
    out = {"lake_sulfate_30yr_mg_per_L": float(np.interp(30 * YR, t, c))}
    m = int(np.argmax(c >= p["thresh"]))
    out["time_lake_exceeds_600_mg_per_L_yr"] = float((t[m - 1] + (p["thresh"] - c[m - 1]) * (t[m] - t[m - 1]) / (c[m] - c[m - 1])) / YR) if m > 0 else float("nan")
    st = pd.read_csv(os.path.join(ws, "lak.obs.csv"))["STAGE"].values
    bud = gwf.output.budget()
    ch = bud.get_data(text="CHD")[0]
    nodes = ch["node"] - 1; q = ch["q"]
    col = nodes % n
    lk = bud.get_data(text="LAK")[0]["q"]
    out["_diag"] = {"stage": float(st[-1]), "chd_west_in": float(q[(col == 0) & (q > 0)].sum()),
                    "chd_east_in": float(q[(col == n - 1) & (q > 0)].sum()), "chd_east_out": float(-q[(col == n - 1) & (q < 0)].sum()),
                    "gw_to_lake": float(-lk[lk < 0].sum()), "lake_to_gw": float(lk[lk > 0].sum()),
                    "series": {str(y): float(np.interp(y * YR, t, c)) for y in range(0, 31, 5)}}
    return out


if __name__ == "__main__":
    ans = run(os.path.join(RUNROOT, "run"))
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(json.dumps(ans, indent=1))

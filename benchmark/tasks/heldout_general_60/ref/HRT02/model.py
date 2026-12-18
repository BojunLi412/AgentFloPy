"""HRT02 reference: nitrate in a multi-aquifer supply well (MAW + MWT, flow-weighted pumped concentration),
three-layer aquifer system with unconfined top layer, farmland and urban recharge with different nitrate,
losing river, regional inflow, zero-order denitrification (given per unit aquifer volume) in the deep layer.
Units: m, d, mg/L as N (= g N / m3)."""
import json, os
import numpy as np
import pandas as pd
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
RUNROOT = os.path.join(os.environ.get("RT_RUNROOT", "/opt/agentflopy/scratch/bench4_rt_runs"), "HRT02")
YR = 365.25
N_PER_NO3 = 14.007 / 62.004
P = dict(nrow=40, ncol=60, dx=50.0, top=100.0, botm=(85.0, 78.0, 55.0), kh=(20.0, 2.0, 25.0), kv=(2.0, 0.05, 2.5),
         icelltype1=1, h_west=97.0, riv_stage=95.0, riv_bot=93.5, riv_cond=5000.0,
         c_west_N=3.0, c_riv_N=4.5, c_init_N=3.0,
         farm_x=2500.0, rch_farm_mmyr=350.0, no3_farm=140.0, rch_town_mmyr=250.0, no3_town=9.0,
         no3_to_N=N_PER_NO3,
         well=(20, 55), q_well=5000.0, rw=0.2, por=(0.25, 0.30, 0.25), al=20.0, at=2.0, atv=0.2,
         denit_bulk_mgL_yr=0.1, denit_per_water=True,
         tend=30 * YR, dt=30.0, riv_in_ssm=True, chd_in_ssm=True, extraction="mwt", xt3d=True)


def run(ws, **over):
    p = dict(P, **over)
    nr, nc = p["nrow"], p["ncol"]
    nl = 3
    sim = flopy.mf6.MFSimulation(sim_name="hrt02", sim_ws=ws, exe_name=MF6)
    nstp = int(np.ceil(p["tend"] / p["dt"]))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(p["tend"], nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    imsf = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="moderate", inner_maximum=500,
                                outer_maximum=500, inner_dvclose=1e-9, outer_dvclose=1e-8, linear_acceleration="BICGSTAB")
    sim.register_ims_package(imsf, ["gwf"])
    dis = dict(nlay=nl, nrow=nr, ncol=nc, delr=p["dx"], delc=p["dx"], top=p["top"], botm=list(p["botm"]))
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=96.0)
    kh = np.array(p["kh"])[:, None, None] * np.ones((nl, nr, nc)); kv = np.array(p["kv"])[:, None, None] * np.ones((nl, nr, nc))
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[p["icelltype1"], 0, 0], k=kh, k33=kv, save_specific_discharge=True)
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONC"], pname="CHD",
                            stress_period_data=[((l, i, 0), p["h_west"], p["c_west_N"]) for l in range(nl) for i in range(nr)])
    flopy.mf6.ModflowGwfriv(gwf, auxiliary=["CONC"], pname="RIV",
                            stress_period_data=[((0, i, nc - 1), p["riv_stage"], p["riv_cond"], p["riv_bot"], p["c_riv_N"]) for i in range(nr)])
    xc = (np.arange(nc) + 0.5) * p["dx"]
    rl = []
    for i in range(nr):
        for j in range(nc):
            if xc[j] < p["farm_x"]:
                rl.append(((0, i, j), p["rch_farm_mmyr"] / 1000 / YR, p["no3_farm"] * p["no3_to_N"]))
            else:
                rl.append(((0, i, j), p["rch_town_mmyr"] / 1000 / YR, p["no3_town"] * p["no3_to_N"]))
    flopy.mf6.ModflowGwfrch(gwf, auxiliary=["CONC"], pname="RCH", stress_period_data=rl)
    i, j = p["well"]
    top1 = p["top"]; b = p["botm"]
    conn = [(0, 0, (0, i, j), top1, b[0], 0.0, 0.0), (0, 1, (2, i, j), b[1], b[2], 0.0, 0.0)]
    flopy.mf6.ModflowGwfmaw(gwf, pname="MAW", save_flows=True, packagedata=[(0, p["rw"], b[2], 96.0, "THIEM", 2)],
                            connectiondata=conn, perioddata=[(0, "RATE", -p["q_well"])])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB", outer_maximum=200,
                                inner_maximum=300, inner_dvclose=1e-8, outer_dvclose=1e-6)
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=p["c_init_N"])
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=p["al"], ath1=p["at"], ath2=p["atv"], atv=p["atv"], diffc=0.0, xt3d_off=not p["xt3d"])
    por = np.array(p["por"])[:, None, None] * np.ones((nl, nr, nc))
    g = p["denit_bulk_mgL_yr"] / YR
    dec = np.zeros((nl, nr, nc))
    dec[2] = g / p["por"][2] if p["denit_per_water"] else g
    flopy.mf6.ModflowGwtmst(gwt, porosity=por, zero_order_decay=True, decay=dec)
    src = [("RCH", "AUX", "CONC")]
    if p["chd_in_ssm"]:
        src.append(("CHD", "AUX", "CONC"))
    if p["riv_in_ssm"]:
        src.append(("RIV", "AUX", "CONC"))
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    flopy.mf6.ModflowGwtmwt(gwt, flow_package_name="MAW", pname="MWT", packagedata=[(0, p["c_init_N"])],
                            observations={"mwt.obs.csv": [("cwell", "CONCENTRATION", 1)]})
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    obs = pd.read_csv(os.path.join(ws, "mwt.obs.csv"))
    t = np.concatenate([[0.0], obs["time"].values]); cmwt = np.concatenate([[p["c_init_N"]], obs["CWELL"].values])
    ucn = gwt.output.concentration()
    tu = np.concatenate([[0.0], ucn.get_times()])
    all_ = ucn.get_alldata()
    c1 = np.concatenate([[p["c_init_N"]], all_[:, 0, i, j]]); c3 = np.concatenate([[p["c_init_N"]], all_[:, 2, i, j]])
    # MAW connection flows (steady) for flow weighting
    mq = gwf.output.budget().get_data(text="MAW")[0]
    qcon = {int(n): -float(q) for n, q in zip(mq["node"], mq["q"])}   # positive = aquifer to well? (sign check below)
    if p["extraction"] == "mwt":
        cw, tw = cmwt, t
    elif p["extraction"] == "unweighted":
        cw, tw = 0.5 * (c1 + c3), tu
    elif p["extraction"] == "layer1":
        cw, tw = c1, tu
    out = {"no3N_pumped_15yr_mg_per_L": float(np.interp(15 * YR, tw, cw))}
    th = 6.0
    m = int(np.argmax(cw >= th))
    out["time_pumped_exceeds_6_mgN_per_L_yr"] = float((tw[m - 1] + (th - cw[m - 1]) * (tw[m] - tw[m - 1]) / (cw[m] - cw[m - 1])) / YR) if m > 0 else float("nan")
    # diagnostics
    n1 = 0 * nr * nc + i * nc + j + 1; n3 = 2 * nr * nc + i * nc + j + 1
    w1, w3 = qcon.get(n1, 0), qcon.get(n3, 0)
    cfw = (w1 * c1 + w3 * c3) / (w1 + w3)
    bud = gwf.output.budget()
    rv = bud.get_data(text="RIV")[0]["q"]
    h = gwf.output.head().get_data()
    out["_series"] = {str(y): float(np.interp(y * YR, tw, cw)) for y in range(1, 31)}
    out["_diag"] = {"q_layer1": w1, "q_layer3": w3, "fw_from_cells_15yr": float(np.interp(15 * YR, tu, cfw)),
                    "riv_in": float(rv[rv > 0].sum()), "riv_out": float(-rv[rv < 0].sum()),
                    "h_well_cell_l1": float(h[0, i, j]), "hmin_l1": float(h[0].min()), "hmax_l1": float(h[0].max())}
    return out


if __name__ == "__main__":
    ans = run(os.path.join(RUNROOT, "run"))
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(json.dumps(ans, indent=1))

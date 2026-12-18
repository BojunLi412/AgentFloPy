"""HPK01 reference: creek -> lake -> weir -> creek system (SFR + LAK + MVR) with a nearby pumping MAW, steady state."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
FT = 0.3048
YR = 365.25
CFS = FT ** 3 * 86400.0           # m3/d per cfs
GPM = 0.003785411784 * 1440.0      # m3/d per gpm
P = dict(nrow=30, ncol=40, cell=100.0, top=32.0, b1=22.0, b2=-18.0, k1=8.0, k2=20.0,
         hw=29.0, he=23.5, rch_mm_yr=300.0, rain_in_yr=34.0, evap_in_yr=45.0,
         qin_cfs=5.0, up_row=15, up_cols=(1, 11), up_rtp=(29.0, 27.5), up_w=8.0,
         dn_cols=(21, 40), dn_rtp=(26.5, 24.0), dn_w=10.0, man=0.035, rbth=1.0, rhk=0.5,
         lake_rows=(11, 19), lake_cols=(12, 20), sed_k=0.05, sed_b=0.5, crest=27.2, crest_len=4.0,
         maw_rc=(22, 28), maw_diam_in=20.0, maw_gpm=1200.0)


def run(ws, trap=None):
    os.makedirs(ws, exist_ok=True)
    nrow, ncol, cell = P["nrow"], P["ncol"], P["cell"]
    lake = np.zeros((nrow, ncol), bool)
    lake[P["lake_rows"][0] - 1:P["lake_rows"][1], P["lake_cols"][0] - 1:P["lake_cols"][1]] = True
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_maximum=500, outer_dvclose=1e-6, inner_dvclose=1e-8,
                         linear_acceleration="BICGSTAB")
    g = flopy.mf6.ModflowGwf(sim, modelname="valley", save_flows=True, newtonoptions="UNDER_RELAXATION")
    idm = np.ones((2, nrow, ncol), int)
    if trap != "lake_cells_active":
        idm[0][lake] = 0
    flopy.mf6.ModflowGwfdis(g, nlay=2, nrow=nrow, ncol=ncol, delr=cell, delc=cell, top=P["top"],
                            botm=[P["b1"], P["b2"]], idomain=idm)
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=[P["k1"], P["k2"]])
    flopy.mf6.ModflowGwfic(g, strt=27.0)
    chd = []
    for lay in range(2):
        for i in range(nrow):
            chd.append(((lay, i, 0), P["hw"]))
            chd.append(((lay, i, ncol - 1), P["he"]))
    flopy.mf6.ModflowGwfchd(g, stress_period_data=chd)
    flopy.mf6.ModflowGwfrcha(g, recharge=P["rch_mm_yr"] / 1000 / YR)
    flopy.mf6.ModflowGwfoc(g, head_filerecord="valley.hds", budget_filerecord="valley.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    # ---- SFR: upstream creek (reaches 0..n_up-1) and downstream creek (separate, not connected)
    r = P["up_row"] - 1
    pd, cd = [], []
    upc = list(range(P["up_cols"][0] - 1, P["up_cols"][1]))
    dnc = list(range(P["dn_cols"][0] - 1, P["dn_cols"][1]))
    for seg, cols, (z0, z1), w in [(0, upc, P["up_rtp"], P["up_w"]), (1, dnc, P["dn_rtp"], P["dn_w"])]:
        n = len(cols)
        start = len(pd)
        grad = (z0 - z1) / ((n - 1) * cell)
        for k, c in enumerate(cols):
            rtp = z0 - grad * k * cell
            ifno = start + k
            con = []
            if k > 0:
                con.append(ifno - 1)
            if k < n - 1:
                con.append(-(ifno + 1))
            pd.append((ifno, (0, r, c), cell, w, grad, rtp, P["rbth"], P["rhk"], P["man"], len(con), 1.0, 0))
            cd.append([ifno] + con)
    nup = len(upc)
    sfrkw = {} if trap == "sfr_no_time_conversion" else {"time_conversion": 86400.0}
    flopy.mf6.ModflowGwfsfr(g, pname="SFR-1", nreaches=len(pd), packagedata=pd, connectiondata=cd, mover=True,
                            perioddata=[(0, "INFLOW", P["qin_cfs"] * CFS)], stage_filerecord="valley.sfr.stg",
                            budget_filerecord="valley.sfr.cbc", **sfrkw)
    # ---- LAK
    bedleak = P["sed_k"] / P["sed_b"]
    conn = []
    for i in range(nrow):
        for j in range(ncol):
            if not lake[i, j]:
                continue
            conn.append((0, len(conn), (1, i, j), "VERTICAL", bedleak, 0.0, 0.0, 0.0, 0.0))
            for di, dj in [(-1, 0), (1, 0), (0, -1), (0, 1)]:
                if not lake[i + di, j + dj]:
                    conn.append((0, len(conn), (0, i + di, j + dj), "HORIZONTAL", bedleak, P["b1"], P["top"], cell / 2, cell))
    lakkw = {} if trap == "lak_no_time_conversion" else {"time_conversion": 86400.0}
    flopy.mf6.ModflowGwflak(
        g, pname="LAK-1", nlakes=1, noutlets=1, packagedata=[(0, P["crest"], len(conn))], connectiondata=conn,
        outlets=[(0, 0, -1, "WEIR", P["crest"], P["crest_len"], 0.0, 0.0)], mover=True,
        stage_filerecord="valley.lak.stg", budget_filerecord="valley.lak.cbc",
        perioddata=[(0, "RAINFALL", P["rain_in_yr"] * 0.0254 / YR), (0, "EVAPORATION", P["evap_in_yr"] * 0.0254 / YR)], **lakkw)
    # ---- MAW (screened through layer 2)
    rw = P["maw_diam_in"] * 0.0254 / 2.0
    mi, mj = P["maw_rc"][0] - 1, P["maw_rc"][1] - 1
    flopy.mf6.ModflowGwfmaw(g, pname="MAW-1", nmawwells=1, packagedata=[(0, rw, P["b2"], 25.0, "THIEM", 1)],
                            connectiondata=[(0, 0, (1, mi, mj), P["b1"], P["b2"], 0.0, 0.0)],
                            perioddata=[(0, "RATE", -P["maw_gpm"] * GPM)], head_filerecord="valley.maw.hds",
                            budget_filerecord="valley.maw.cbc")
    # ---- MVR: creek end -> lake; lake outlet -> downstream creek
    mvp = [("SFR-1", nup - 1, "LAK-1", 0, "FACTOR", 1.0)]
    if trap != "no_outlet_mover":
        mvp.append(("LAK-1", 0, "SFR-1", nup, "FACTOR", 1.0))
    flopy.mf6.ModflowGwfmvr(g, maxmvr=2, maxpackages=2, packages=[("SFR-1",), ("LAK-1",)], perioddata=mvp,
                            budget_filerecord="valley.mvr.cbc")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError("MF6 failed " + ws)
    stage = float(flopy.utils.HeadFile(os.path.join(ws, "valley.lak.stg"), text="STAGE").get_data().ravel()[0])
    sb = flopy.utils.CellBudgetFile(os.path.join(ws, "valley.sfr.cbc"))
    ext = sb.get_data(text="EXT-OUTFLOW")[-1]
    qgauge = -float(ext["q"][ext["node"] == len(pd)].sum())       # outflow of last downstream reach (m3/d)
    hmaw = float(flopy.utils.HeadFile(os.path.join(ws, "valley.maw.hds"), text="HEAD").get_data().ravel()[0])
    hcell = float(flopy.utils.HeadFile(os.path.join(ws, "valley.hds")).get_data()[1, mi, mj])
    lb = flopy.utils.CellBudgetFile(os.path.join(ws, "valley.lak.cbc"))
    q = lb.get_data(text="GWF")[-1]["q"]
    out = {"lake_stage_m": stage, "gauge_flow_cfs": qgauge / CFS, "wellbore_head_m": hmaw,
           "_cell_head": hcell, "_lake_net_gw": float(q.sum())}
    if trap == "cell_head_reported":
        out["wellbore_head_m"] = hcell
    return out


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans)

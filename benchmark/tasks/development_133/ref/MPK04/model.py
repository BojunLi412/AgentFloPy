"""MPK04 reference: flow-through kettle lake (LAK) in a two-layer anisotropic sand aquifer, steady state."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
FT = 0.3048
YR = 365.25
P = dict(Lx=3000.0, Ly=2000.0, top=120.0, b1=100.0, b2=60.0, k1=6.0, k2=12.0, anis=0.1,
         hw=116.0, he=108.0, rch_in_yr=9.0, rain_in_yr=33.0, evap_mm_yr=760.0,
         sed_k_ftd=0.25, sed_b=2.0, lake_rows=(15, 26), lake_cols=(22, 33))


def lake_mask(cell=50.0):
    """Lake footprint (true = lake) on a grid with the given cell size (defined in 50 m units)."""
    f = int(round(50.0 / cell))
    nrow, ncol = int(P["Ly"] / cell), int(P["Lx"] / cell)
    m50 = np.zeros((40, 60), bool)
    r0, r1 = P["lake_rows"][0] - 1, P["lake_rows"][1] - 1
    c0, c1 = P["lake_cols"][0] - 1, P["lake_cols"][1] - 1
    m50[r0:r1 + 1, c0:c1 + 1] = True
    for (ri, ci, dr, dc) in [(r0, c0, 1, 1), (r0, c1, 1, -1), (r1, c0, -1, 1), (r1, c1, -1, -1)]:
        for (a, b) in [(0, 0), (1, 0), (0, 1)]:
            m50[ri + a * dr, ci + b * dc] = False
    return np.kron(m50, np.ones((f, f), bool)) if f > 1 else m50


def run(ws, trap=None, cell=50.0, newton=True, icell2=1):
    os.makedirs(ws, exist_ok=True)
    nrow, ncol = int(P["Ly"] / cell), int(P["Lx"] / cell)
    lake = lake_mask(cell)
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8, outer_maximum=500)
    g = flopy.mf6.ModflowGwf(sim, modelname="kettle", save_flows=True, **({"newtonoptions": ""} if newton else {}))
    idm = np.ones((2, nrow, ncol), int)
    if trap != "lake_cells_active":
        idm[0][lake] = 0
    flopy.mf6.ModflowGwfdis(g, nlay=2, nrow=nrow, ncol=ncol, delr=cell, delc=cell, top=P["top"],
                            botm=[P["b1"], P["b2"]], idomain=idm)
    k = [P["k1"], P["k2"]]
    k33 = k if trap == "isotropic" else [P["k1"] * P["anis"], P["k2"] * P["anis"]]
    flopy.mf6.ModflowGwfnpf(g, icelltype=[1, icell2], k=k, k33=k33)
    flopy.mf6.ModflowGwfic(g, strt=112.0)
    chd = []
    for lay in range(2):
        for i in range(nrow):
            chd.append(((lay, i, 0), P["hw"]))
            chd.append(((lay, i, ncol - 1), P["he"]))
    flopy.mf6.ModflowGwfchd(g, stress_period_data=chd)
    flopy.mf6.ModflowGwfrcha(g, recharge=P["rch_in_yr"] * 0.0254 / YR)
    flopy.mf6.ModflowGwfoc(g, head_filerecord="kettle.hds", budget_filerecord="kettle.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    bedleak = P["sed_k_ftd"] * FT / P["sed_b"]
    if trap == "bedleak_is_K":
        bedleak = P["sed_k_ftd"] * FT
    conn = []
    for i in range(nrow):
        for j in range(ncol):
            if not lake[i, j]:
                continue
            conn.append((0, len(conn), (1, i, j), "VERTICAL", bedleak, 0.0, 0.0, 0.0, 0.0))
            for di, dj in [(-1, 0), (1, 0), (0, -1), (0, 1)]:
                ii, jj = i + di, j + dj
                if not lake[ii, jj]:
                    conn.append((0, len(conn), (0, ii, jj), "HORIZONTAL", bedleak, P["b1"], P["top"], cell / 2, cell))
    flopy.mf6.ModflowGwflak(
        g, nlakes=1, packagedata=[(0, 110.0, len(conn))], connectiondata=conn,
        stage_filerecord="kettle.lak.stg", budget_filerecord="kettle.lak.cbc",
        perioddata=[(0, "RAINFALL", P["rain_in_yr"] * 0.0254 / YR), (0, "EVAPORATION", P["evap_mm_yr"] / 1000 / YR)])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError("MF6 failed " + ws)
    stage = float(flopy.utils.HeadFile(os.path.join(ws, "kettle.lak.stg"), text="STAGE").get_data().ravel()[0])
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "kettle.lak.cbc"))
    q = cb.get_data(text="GWF")[-1]["q"]       # lake perspective: + = aquifer -> lake
    rain = cb.get_data(text="RAINFALL")[-1]["q"].sum()
    evap = cb.get_data(text="EVAPORATION")[-1]["q"].sum()
    return {"lake_stage_m": stage, "gw_inflow_to_lake_m3_per_d": float(q[q > 0].sum()),
            "_gw_outflow": float(q[q < 0].sum()), "_rain": float(rain), "_evap": float(evap)}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans)

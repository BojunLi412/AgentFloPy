"""HPK07 reference: calibrate lakebed-sediment K so a steady LAK stage matches an observed stage.

Stepped lake basin (shallow rim through layer 1, deep centre through layers 1-2), anisotropic 3-layer aquifer,
nearby pumping well. `simulate(ksed, ...)` runs one forward model; `run()` fits ksed with a 1-D root search."""
import json, os, shutil
import numpy as np
import flopy
from scipy.optimize import brentq

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
FT = 0.3048
YR = 365.25
CFS = FT ** 3 * 86400.0
GPM = 0.003785411784 * 1440.0
P = dict(n=40, cell=50.0, top=100.0, botm=[94.0, 88.0, 40.0], k=[5.0, 0.1, 20.0], anis=0.1,
         hw=99.0, he=95.0, rch_in_yr=8.0, rain_in_yr=30.0, pan_in_yr=52.0, pan_coef=0.70, qin_cfs=1.0,
         outer=(14, 27), inner=(18, 23), sed_b=0.6, well_rc=(21, 33), well_gpm=250.0,
         gauge_zero_m=97.00, gauge_ft=4.52)
OBS_STAGE = P["gauge_zero_m"] + P["gauge_ft"] * FT


def simulate(ksed, ws, trap=None):
    os.makedirs(ws, exist_ok=True)
    n, cell = P["n"], P["cell"]
    outer = np.zeros((n, n), bool)
    outer[P["outer"][0] - 1:P["outer"][1], P["outer"][0] - 1:P["outer"][1]] = True
    inner = np.zeros((n, n), bool)
    inner[P["inner"][0] - 1:P["inner"][1], P["inner"][0] - 1:P["inner"][1]] = True
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_maximum=500, outer_dvclose=1e-7, inner_dvclose=1e-9,
                         linear_acceleration="BICGSTAB")
    g = flopy.mf6.ModflowGwf(sim, modelname="pond", save_flows=True, newtonoptions="UNDER_RELAXATION")
    idm = np.ones((3, n, n), int)
    idm[0][outer] = 0
    if trap != "deep_basin_cells_active":
        idm[1][inner] = 0
    flopy.mf6.ModflowGwfdis(g, nlay=3, nrow=n, ncol=n, delr=cell, delc=cell, top=P["top"], botm=P["botm"], idomain=idm)
    k33 = P["k"] if trap == "isotropic" else [k * P["anis"] for k in P["k"]]
    flopy.mf6.ModflowGwfnpf(g, icelltype=1, k=P["k"], k33=k33)
    flopy.mf6.ModflowGwfic(g, strt=97.0)
    chd = []
    for lay in range(3):
        for i in range(n):
            chd.append(((lay, i, 0), P["hw"]))
            chd.append(((lay, i, n - 1), P["he"]))
    flopy.mf6.ModflowGwfchd(g, stress_period_data=chd)
    flopy.mf6.ModflowGwfrcha(g, recharge=P["rch_in_yr"] * 0.0254 / YR)
    wi, wj = P["well_rc"][0] - 1, P["well_rc"][1] - 1
    flopy.mf6.ModflowGwfwel(g, stress_period_data=[((2, wi, wj), -P["well_gpm"] * GPM)])
    flopy.mf6.ModflowGwfoc(g, head_filerecord="pond.hds", budget_filerecord="pond.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    bl = ksed / P["sed_b"]
    conn = []

    def add(cellid, typ, belev=0.0, telev=0.0):
        cl, cw = (cell / 2, cell) if typ == "HORIZONTAL" else (0.0, 0.0)
        conn.append((0, len(conn), cellid, typ, bl, belev, telev, cl, cw))
    for i in range(n):
        for j in range(n):
            if not outer[i, j]:
                continue
            deep = inner[i, j]
            if deep and trap != "deep_basin_cells_active":
                add((2, i, j), "VERTICAL")
            else:
                add((1, i, j), "VERTICAL")
            for di, dj in [(-1, 0), (1, 0), (0, -1), (0, 1)]:
                ii, jj = i + di, j + dj
                if not outer[ii, jj]:
                    add((0, ii, jj), "HORIZONTAL", P["botm"][0], P["top"])
                elif deep and not inner[ii, jj] and trap != "deep_basin_cells_active":
                    add((1, ii, jj), "HORIZONTAL", P["botm"][1], P["botm"][0])
    evap = P["pan_in_yr"] * P["pan_coef"] * 0.0254 / YR
    if trap == "pan_coefficient_ignored":
        evap = P["pan_in_yr"] * 0.0254 / YR
    flopy.mf6.ModflowGwflak(
        g, pname="LAK-1", nlakes=1, packagedata=[(0, 97.0, len(conn))], connectiondata=conn,
        stage_filerecord="pond.lak.stg", budget_filerecord="pond.lak.cbc",
        perioddata=[(0, "RAINFALL", P["rain_in_yr"] * 0.0254 / YR), (0, "EVAPORATION", evap),
                    (0, "INFLOW", P["qin_cfs"] * CFS)])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError("MF6 failed " + ws)
    stage = float(flopy.utils.HeadFile(os.path.join(ws, "pond.lak.stg"), text="STAGE").get_data().ravel()[0])
    q = flopy.utils.CellBudgetFile(os.path.join(ws, "pond.lak.cbc")).get_data(text="GWF")[-1]["q"]
    return stage, float(q.sum())


def run(ws, trap=None, obs=None):
    """Fit lakebed K (m/d) so the simulated stage equals the observed stage."""
    obs = OBS_STAGE if obs is None else obs
    if trap == "gauge_reading_as_m":
        obs = P["gauge_zero_m"] + P["gauge_ft"]
    if trap == "gauge_ft_ignored_datum":
        obs = P["gauge_ft"] * FT
    hist = []

    def f(lnk):
        s, qn = simulate(np.exp(lnk), os.path.join(ws, "fwd"), trap=trap)
        hist.append((float(np.exp(lnk)), s, qn))
        return s - obs
    a, b = np.log(1e-4), np.log(10.0)
    fa, fb = f(a), f(b)
    if fa * fb < 0:
        lnk = brentq(f, a, b, xtol=1e-6)
    else:                      # no root in the bracket (only reachable in trap runs): best bound
        lnk = a if abs(fa) < abs(fb) else b
    ksed = float(np.exp(lnk))
    stage, qnet = simulate(ksed, os.path.join(ws, "fwd"), trap=trap)
    out = {"lakebed_k_m_per_d": ksed, "lake_seepage_loss_m3_per_d": -qnet, "_stage": stage, "_obs": obs,
           "_nfev": len(hist)}
    if trap == "report_leakance":
        out["lakebed_k_m_per_d"] = ksed / P["sed_b"]
    return out


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans)

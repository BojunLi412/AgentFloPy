"""XSA02 reference: smart-weir (ditch level) control of a sandy polder field strip through the MF6 API
(6.8.1 libmf6, raw xmipy).  The ditch level is a CHD boundary whose head is changed daily by a groundwater
feedback rule.  Trap variants are switched by keywords."""
import json, os, shutil
import numpy as np
import pandas as pd
import flopy
from xmipy import XmiWrapper

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XSA02"))
LIB = "/opt/agentflopy/envs/flopy/bin/libmf6.so"
P = dict(ncol=81, delc=100.0, bots=[-3.0, -23.0], kh=[10.0, 20.0], kv=[1.0, 2.0], sy=0.15, ss=[1e-4, 1e-5],
         seep_head=-0.70, seep_c=500.0, crop=0.9, L0=-0.90, htarget=-0.60, gain=0.6, rate=0.10,
         Lmin=-1.30, Lmax=-0.30, mw_col=41, ndays=122)


def weather():
    df = pd.read_csv(os.path.join(INP, "weather_daily_2025.csv"))
    return (df["precip_mm"].values - P["crop"] * df["makkink_et_mm"].values) / 1000.0     # m/d


GRID = dict(refine=1)


def build(ws, nsub=1, iconvert=1, seep_cond_mode="area", steady_ic=True, crop=None, weather_shift=0, refine=1):
    if os.path.exists(ws):
        shutil.rmtree(ws)
    GRID["refine"] = refine
    nd = P["ndays"]; nc = P["ncol"] * refine; dx = 1.0 / refine
    ditch = list(range(refine)) + list(range(nc - refine, nc))          # 1-m wide ditch cells at both ends
    sim = flopy.mf6.MFSimulation(sim_name="polder", sim_ws=ws, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=nd + 1, time_units="days", perioddata=[(1.0, 1, 1.0)] + [(1.0, nsub, 1.0)] * nd)
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, outer_maximum=100, inner_dvclose=1e-8,
                         linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="field", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=1, ncol=nc, delr=dx, delc=P["delc"], top=0.0, botm=P["bots"])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=P["kh"], k33=P["kv"])
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[iconvert, 0], sy=[P["sy"], 0.0], ss=P["ss"],
                            steady_state={0: True} if steady_ic else None, transient={1: True} if steady_ic else {0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=P["L0"])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [[(0, 0, j), P["L0"]] for j in ditch]}, pname="DITCH")
    cond = dx * P["delc"] / P["seep_c"] if seep_cond_mode == "area" else 1.0 / P["seep_c"]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: [[(1, 0, j), P["seep_head"], cond] for j in range(nc)]}, pname="SEEP")
    net = weather() if crop is None else (pd.read_csv(os.path.join(INP, "weather_daily_2025.csv"))["precip_mm"].values
                                          - crop * pd.read_csv(os.path.join(INP, "weather_daily_2025.csv"))["makkink_et_mm"].values) / 1000.0
    field = [j for j in range(nc) if j not in ditch]
    rch = {0: [[(0, 0, j), 0.0] for j in field]}
    for d in range(nd):
        dd = min(max(d - weather_shift, 0), nd - 1)          # trap: weather of date d applied on day d+shift
        rch[d + 1] = [[(0, 0, j), float(net[dd])] for j in field]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch, pname="RCH")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="field.cbc", head_filerecord="field.hds",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)


def run_controlled(ws, var="HEAD", when="pre_prepare_solve", nsub=1, set_x=False):
    """when='pre_prepare_solve': new ditch level written after prepare_time_step, before prepare_solve (correct).
    when='post_prepare_solve': written after prepare_solve (= modflowapi timestep_start callback); MF6 copies CHD
    heads into X in prepare_solve (chd_ad), so the change only acts from the next step unless X is also set."""
    cwd = os.getcwd(); os.chdir(ws)
    mf6 = XmiWrapper(LIB, working_directory=".")
    mf6.initialize()
    addr = mf6.get_var_address(var, "FIELD", "DITCH")
    xaddr = mf6.get_var_address("X", "FIELD")
    rf = GRID["refine"]
    nc = P["ncol"] * rf
    imw = nc // 2                       # field centre (x = 40.5 m for refine 1; symmetric neighbour otherwise)
    chd_nodes = list(range(rf)) + list(range(nc - rf, nc))
    L = P["L0"]; h = None; k = 0; levels = []; hs = []
    while mf6.get_current_time() < mf6.get_end_time():
        mf6.prepare_time_step(mf6.get_time_step())
        newday = k >= 1 and (k - 1) % nsub == 0
        if newday:
            L = float(np.clip(L + np.clip(P["gain"] * (P["htarget"] - h), -P["rate"], P["rate"]), P["Lmin"], P["Lmax"]))
            levels.append(L)
        if newday and when == "pre_prepare_solve":
            mf6.get_value_ptr(addr).ravel()[:len(chd_nodes)] = L
        mf6.prepare_solve(1)
        if newday and when == "post_prepare_solve":
            mf6.get_value_ptr(addr).ravel()[:len(chd_nodes)] = L
            if set_x:
                x = mf6.get_value_ptr(xaddr)
                for n in chd_nodes:
                    x[n] = L
        for it in range(200):
            if mf6.solve(1):
                break
        else:
            raise RuntimeError("no convergence")
        mf6.finalize_solve(1)
        if k == 0 or (k - 1) % nsub == nsub - 1:
            h = float(mf6.get_value_ptr(xaddr)[imw]); hs.append(h)
        mf6.finalize_time_step()
        k += 1
    mf6.finalize()
    os.chdir(cwd)
    return levels, hs


def results(ws, levels, hs, swap_sign=False):
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "field.cbc"))
    times = np.array(cbc.get_times())
    dt = np.diff(np.concatenate([[0.0], times]))
    q = np.array([[float(v) for v in r["q"]] for r in cbc.get_data(text="CHD")])        # per ditch cell, +ve into aquifer
    tr = times > 1.0 + 1e-9
    qin = float(np.sum(np.clip(q[tr], 0, None).sum(axis=1) * dt[tr]))
    qout = float(np.sum(np.clip(-q[tr], 0, None).sum(axis=1) * dt[tr]))
    if swap_sign:
        qin, qout = qout, qin
    hd = np.array(hs[1:])
    return dict(inlet_m3=qin, net_drainage_m3=qout - qin, h_mw_max_m=float(hd.max()), h_mw_min_m=float(hd.min()),
                weir_level_day122_m=float(levels[-1]))


def compute_answer(ws, build_kw=None, run_kw=None, swap_sign=False):
    build_kw = dict(build_kw or {}); run_kw = dict(run_kw or {})
    if "nsub" in build_kw:
        run_kw["nsub"] = build_kw["nsub"]
    build(ws, **build_kw)
    levels, hs = run_controlled(ws, **run_kw)
    return results(ws, levels, hs, swap_sign=swap_sign), (levels, hs)


if __name__ == "__main__":
    ans, (levels, hs) = compute_answer(os.path.join(HERE, "run"))
    print(json.dumps(ans, indent=1))
    print("h0", hs[0], "levels[:10]", np.round(levels[:10], 3))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)

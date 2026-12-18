"""XSS09 reference: open pit advancing in stages in the delivered pre-mining model (DISU quadtree grid, GNC, SFR).

    solve(variant=None, ws=None) -> dict of answers (+ diagnostics under keys that start with "_")
Run as a script: writes answer.json next to this file and prints the wall time.

Everything is read from tasks/coverage_94/inputs/XSS09/ (the delivered model and the data files), as the solver gets it.
Model units: metres and days. The data give dates, bore rates in L/s; the answers are in ML and ML/d.
"""
from __future__ import annotations
import csv, datetime, json, shutil, sys, time
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, INPUTS, scratch, run_mf6, clean_binaries

HERE = Path(__file__).resolve().parent
TID = "XSS09"
INP = INPUTS / TID

# ------------------------------------------------------------------------------------------ numbers of the text
DATE0 = datetime.date(2027, 1, 1)                 # day 0: start of stage 1
END_PUMPING = datetime.date(2031, 1, 1)
END_SIM = datetime.date(2046, 1, 1)
VOID_K = 10000.0                                  # m/d, all directions
VOID_SS, VOID_SY = 5.0e-6, 1.0
DRAIN_COND = 500.0                                # m2/d per pit-floor cell
LAKE_LEVEL = 165.0                                # m AHD: threshold of the time key
CREEK_SHARE = 0.65                                # share of the mine water that is released to the creek
NLAY = 3
KEYS = ["sump_volume_ML", "creek_flow_gauge_end_of_pumping_ML_per_d", "creek_flow_gauge_2046_ML_per_d",
        "drawdown_mb3_end_of_pumping_m", "pit_lake_days_to_165m"]

# time steps of the reference: (number of steps, multiplier) for the stage periods and the recovery period
STEPS_STAGE = (40, 1.2)
STEPS_RECOVERY = (70, 1.12)


def in_poly(x, y, poly):
    inside = False
    n = len(poly)
    for i in range(n):
        x0, y0 = poly[i]
        x1, y1 = poly[(i + 1) % n]
        if (y0 > y) != (y1 > y) and x < (x1 - x0) * (y - y0) / (y1 - y0) + x0:
            inside = not inside
    return inside


def read_inputs(INP=INP):
    sched = []
    with open(INP / "pit_schedule.csv") as f:
        for r in csv.DictReader(f):
            gj = json.loads((INP / r["footprint_file"]).read_text())
            ring = gj["features"][0]["geometry"]["coordinates"][0]
            poly = [tuple(p) for p in ring[:-1]] if ring[0] == ring[-1] else [tuple(p) for p in ring]
            day = (datetime.date.fromisoformat(r["start_date"]) - DATE0).days
            sched.append(dict(stage=int(r["stage"]), day=day, floor=float(r["floor_m_AHD"]), poly=poly))
    bores = []
    with open(INP / "dewatering_bores.csv") as f:
        for r in csv.DictReader(f):
            bores.append(dict(name=r["bore"], x=float(r["x_m"]), y=float(r["y_m"]), top=float(r["screen_top_m_AHD"]),
                              bot=float(r["screen_bottom_m_AHD"]), radius=float(r["radius_m"]),
                              rate_Ls=float(r["rate_L_per_s"])))
    mon = {}
    with open(INP / "monitoring.csv") as f:
        for r in csv.DictReader(f):
            mon[r["point"]] = (float(r["x_m"]), float(r["y_m"]), int(r["layer"]) if r["layer"] else None)
    return sched, bores, mon


def build(variant, ws):
    v = dict(variant or {})
    inp = Path(v.get("inputs_dir", INP))             # (verification: the refined check grid lives in scratch)
    delivered = inp == INP
    sched, bores, mon = read_inputs(inp)
    t_stop = (END_PUMPING - DATE0).days
    t_end = (END_SIM - DATE0).days
    assert [s["day"] for s in sched] == [0, 365, 912] and t_stop == 1461 and t_end == 6940

    if ws.exists():
        shutil.rmtree(ws)
    shutil.copytree(inp / "model", ws)
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), exe_name=str(MF6), verbosity_level=0)
    gwf = sim.get_model("valley")
    disu = gwf.disu
    nodes = disu.nodes.get_data()
    top, bot, area = disu.top.array, disu.bot.array, disu.area.array
    c2 = disu.cell2d.get_data()
    xc, yc = np.array(c2["xc"], dtype=float), np.array(c2["yc"], dtype=float)
    ncpl = nodes // NLAY
    assert (nodes == 2217 and ncpl == 739) or not delivered
    # the text: nodes are numbered layer by layer, every layer has the same cells in plan
    assert np.allclose(xc[:ncpl], xc[ncpl:2 * ncpl]) and np.allclose(yc[:ncpl], yc[2 * ncpl:])
    assert np.allclose(bot[:ncpl], 170.0) and np.allclose(bot[ncpl:2 * ncpl], 140.0) and np.allclose(bot[2 * ncpl:], 100.0)
    half = 0.5 * np.sqrt(area[:ncpl])

    def cell_at(x, y):
        """0-based plan-view cell that holds the point."""
        cand = np.where((np.abs(xc[:ncpl] - x) <= half) & (np.abs(yc[:ncpl] - y) <= half))[0]
        assert len(cand) == 1, (x, y, cand)
        return int(cand[0])

    # ---- mined-out cells per stage: cell centre inside the footprint, cell entirely above the stage floor
    mined = np.full(nodes, -1)                       # stage index (0-based) at which a cell becomes void
    stage_new, stage_drains = [], []
    for i, s in enumerate(sched):
        inside = np.array([in_poly(xc[n], yc[n], s["poly"]) for n in range(ncpl)])
        new = []
        for k in range(NLAY):
            for n in np.where(inside)[0]:
                node = k * ncpl + n
                if bot[node] >= s["floor"] - 1e-6 and mined[node] < 0:
                    mined[node] = i
                    new.append(int(node))
        stage_new.append(new)
        # drains: in every column of the pit as it stands after this stage, the lowest mined-out cell, at its bottom
        dr = []
        for n in range(ncpl):
            col = [k * ncpl + n for k in range(NLAY) if mined[k * ncpl + n] >= 0]
            if col:
                dr.append((int(max(col)), float(bot[max(col)])))
        stage_drains.append(dr)
    if delivered:                                  # counts stated in the text
        assert [len(x) for x in stage_new] == [78, 24, 83], [len(x) for x in stage_new]
        assert [len(x) for x in stage_drains] == [78, 78, 161]

    # ---- time
    tfac = float(v.get("tstep_factor", 1.0))
    def steps(ns, tm):
        return int(round(ns * tfac)), tm ** (1.0 / tfac)
    bounds = [s["day"] for s in sched] + [t_stop, t_end]
    steady_len = float(v.get("steady_len", 1.0))
    perioddata = [(steady_len, 1, 1.0)]
    for a, b in zip(bounds[:-1], bounds[1:]):
        ns, tm = steps(*(tuple(v.get("recovery_steps", STEPS_RECOVERY)) if a == t_stop else STEPS_STAGE))
        if v.get("equal_steps"):
            ns, tm = int(v["equal_steps"]), 1.0
        perioddata.append((float(b - a), ns, tm))
    nper = len(perioddata)
    sim.tdis.nper = nper
    sim.tdis.perioddata = perioddata

    # ---- solver
    if v.get("loose_solver") is True:
        pass                                           # the delivered IMS file and CONTINUE stay (trap)
    elif isinstance(v.get("loose_solver"), dict):      # (exploration) other loose settings, CONTINUE stays
        sim.remove_package("ims")
        ims = flopy.mf6.ModflowIms(sim, **v["loose_solver"])
        sim.register_ims_package(ims, ["valley"])
    else:
        sim.name_file.continue_ = False
        sim.remove_package("ims")
        kw = dict(print_option="SUMMARY", complexity="COMPLEX", linear_acceleration="BICGSTAB",
                  outer_dvclose=1e-5, outer_maximum=500, inner_maximum=300, inner_dvclose=1e-6,
                  rcloserecord=[1e-3, "STRICT"], under_relaxation="DBD", under_relaxation_theta=0.8,
                  under_relaxation_kappa=1e-4, under_relaxation_gamma=0.0, under_relaxation_momentum=0.0,
                  backtracking_number=20, backtracking_tolerance=1.05, backtracking_reduction_factor=0.1,
                  backtracking_residual_limit=0.002)
        kw.update(v.get("ims", {}))
        ims = flopy.mf6.ModflowIms(sim, **kw)
        sim.register_ims_package(ims, ["valley"])
    gwf.name_file.newtonoptions = v.get("newton", "NEWTON UNDER_RELAXATION")
    if v.get("no_gnc"):
        gwf.remove_package("gnc")
    gwf.name_file.save_flows = bool(v.get("save_all_flows", False))

    # ---- layers able to desaturate
    npf, sto = gwf.npf, gwf.sto
    if not v.get("keep_confined"):
        npf.icelltype = 1
        sto.iconvert = 1
    if v.get("tvs") == "skip":
        sto.steady_state = {0: True}
        sto.transient = {1: True}
    elif v.get("no_steady_start"):                     # trap: the transient run starts from the IC file (190 m everywhere);
        sto.steady_state = {0: False}                  # period 1 (1 day, no pit yet) is transient as well
        sto.transient = {k: True for k in range(0, nper)}
    else:
        sto.steady_state = {0: True}
        sto.transient = {k: True for k in range(1, nper)}

    # ---- void: TVK and TVS at the start of each stage
    tvk, tvs = {}, {}
    for i, new in enumerate(stage_new):
        rk, rs = [], []
        for node in new:
            rk.append(((node,), "K", float(v.get("void_k", VOID_K))))
            if v.get("tvk_k33", True):
                rk.append(((node,), "K33", float(v.get("void_k33", v.get("void_k", VOID_K)))))
            rs.append(((node,), "SS", VOID_SS))
            rs.append(((node,), "SY", float(v.get("void_sy", VOID_SY))))
        tvk[i + 1], tvs[i + 1] = rk, rs
    if not v.get("no_void"):
        flopy.mf6.ModflowUtltvk(npf, perioddata=tvk, filename="valley.npf.tvk")
        if v.get("tvs") != "none":
            flopy.mf6.ModflowUtltvs(sto, perioddata=tvs, print_input=True, filename="valley.sto.tvs",
                                    disable_storage_change_integration=(v.get("tvs") == "disable"))

    # ---- pit drains (sump), dewatering bores, discharge to the creek
    drn_spd = {0: []}
    for i, dr in enumerate(stage_drains):
        # 500 m2/d per 62.5 m pit-floor cell (on the refined check grid: the same per unit area)
        drn_spd[i + 1] = [((node,), elev, DRAIN_COND * float(v.get("drain_cond_factor", 1.0)) * area[node] / 62.5 ** 2)
                          for node, elev in dr]
    drn_spd[len(sched) + 1] = []
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=drn_spd, maxbound=max(len(d) for d in stage_drains), mover=True,
                            save_flows=True, pname="PIT", filename="valley.pit.drn")
    lfac = float(v.get("bore_rate_factor", 86.4))     # L/s -> m3/d
    pk, cn, pd0, pd1, pd2 = [], [], [], [], []
    for w, b in enumerate(bores):
        n = cell_at(b["x"], b["y"])
        conns = []
        for k in range(NLAY):
            node = k * ncpl + n
            st, sb = min(b["top"], top[node] if k == 0 else bot[node - ncpl]), max(b["bot"], bot[node])
            if st - sb > 1e-6:
                conns.append((node, st, sb))
        assert len(conns) == 2 and mined[[c[0] for c in conns]].max() < 0
        pk.append([w, b["radius"], b["bot"], float(v.get("maw_strt", 185.0)), "THIEM", len(conns)])
        for j, (node, st, sb) in enumerate(conns):
            cn.append([w, j, (node,), st, sb, 0.0, 0.0])
        pd0.append([w, "RATE", 0.0])
        pd1.append([w, "RATE", -b["rate_Ls"] * lfac])
        pd2.append([w, "RATE", 0.0])
    flopy.mf6.ModflowGwfmaw(gwf, mover=True, save_flows=True, nmawwells=len(bores), packagedata=pk, connectiondata=cn,
                            perioddata={0: pd0, 1: pd1, len(sched) + 1: pd2}, pname="DW", filename="valley.dw.maw",
                            head_filerecord="valley.dw.hds", budget_filerecord="valley.dw.bud")
    sfr = gwf.get_package("SFR-1")
    sfr.mover = True
    rc = sfr.packagedata.get_data()
    reach_nodes = np.array([int(c[0]) if isinstance(c, tuple) else int(c) for c in rc["cellid"]])
    def reach_at(x, y):
        """0-based reach in the cell that holds the point (refined check grid: the reach nearest to the point)."""
        if not delivered:
            return int(np.argmin(np.hypot(xc[reach_nodes] - x, yc[reach_nodes] - y)))
        n = cell_at(x, y)
        r = np.where(reach_nodes == n)[0]
        assert len(r) == 1, (x, y, n, r)
        return int(r[0])
    r_dis = reach_at(mon["DISCHARGE"][0], mon["DISCHARGE"][1]) + int(v.get("reach_shift", 0))
    r_gauge = reach_at(mon["GAUGE"][0], mon["GAUGE"][1])
    assert r_dis < r_gauge
    if delivered:                                  # the text: 42 reaches; (reach 23 takes the mine water, the gauge is reach 31)
        assert len(rc) == 42 and (r_dis + 1, r_gauge + 1) == (23, 31) or v.get("reach_shift")
        assert [round(b["rate_Ls"] * 86.4, 1) for b in bores] == [518.4, 345.6]
    share = float(v.get("creek_share", CREEK_SHARE))
    mvr_spd = {0: []}
    for i, dr in enumerate(stage_drains):
        mvr_spd[i + 1] = ([("PIT", j, "SFR-1", r_dis, "FACTOR", share) for j in range(len(dr))] +
                          [("DW", w, "SFR-1", r_dis, "FACTOR", share) for w in range(len(bores))])
    mvr_spd[len(sched) + 1] = []
    if not v.get("no_mvr"):
        flopy.mf6.ModflowGwfmvr(gwf, maxmvr=max(len(x) for x in mvr_spd.values()), maxpackages=3,
                                packages=[("PIT",), ("DW",), ("SFR-1",)], perioddata=mvr_spd,
                                budget_filerecord="valley.mvr.bud")
    sfr.obs.initialize(filename="valley.sfr.obs", continuous={"valley.sfr.obs.csv": [("gauge", "downstream-flow", (r_gauge,)),
                                                                                   ("discharge_reach", "downstream-flow", (r_dis,)),
                                                                                   ("last", "ext-outflow", (len(rc) - 1,))]})
    gwf.remove_package("oc")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="valley.hds", budget_filerecord="valley.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    n_mb3 = (mon["MB3"][2] - 1) * ncpl + cell_at(mon["MB3"][0], mon["MB3"][1])
    if v.get("mb3_layer_offset_forgotten"):
        n_mb3 = cell_at(mon["MB3"][0], mon["MB3"][1])
    n_mb3 += int(v.get("mb3_node_shift", 0))
    n_pit = (mon["PITGAUGE"][2] - 1) * ncpl + cell_at(mon["PITGAUGE"][0], mon["PITGAUGE"][1])
    assert mined[n_pit] == 1 and mined[n_mb3] < 0
    if delivered:
        assert all(abs(area[n] - 62.5 ** 2) < 1e-6 for n in np.where(mined >= 0)[0])
    info = dict(bounds=bounds, nper=nper, t_stop=t_stop, t_end=t_end, n_mb3=n_mb3, n_pit=n_pit, r_gauge=r_gauge,
                r_dis=r_dis, ncpl=ncpl, mined=mined, stage_new=stage_new, stage_drains=stage_drains, top=top, bot=bot,
                area=area, nreach=len(rc))
    return sim, info


def solve(variant=None, ws=None, keep=False):
    v = dict(variant or {})
    ws = Path(ws) if ws else scratch(TID, "ref")
    sim, info = build(v, ws)
    sim.write_simulation(silent=True)
    t_run = run_mf6(ws, must_converge=not v.get("loose_solver", False))
    txt = (ws / "mfsim.lst").read_text()
    n_fail = txt.count("did not converge for stress period") // 2 if "did not converge" in txt else 0
    lst = (ws / "valley.lst").read_text()
    hf = flopy.utils.HeadFile(ws / "valley.hds")
    cb = flopy.utils.CellBudgetFile(ws / "valley.cbc", precision="double")
    times = np.array(hf.get_times())
    kk = hf.get_kstpkper()
    t = times - float(v.get("steady_len", 1.0))      # days since the start of stage 1
    t_stop, t_end = info["t_stop"], info["t_end"]
    allh = np.array([hf.get_data(totim=x).ravel() for x in times])
    h_mb3, h_pit = allh[:, info["n_mb3"]], allh[:, info["n_pit"]]
    # sump: water removed by the pit drains = what the mover takes from them
    q_sump, q_drn_left = np.zeros(len(times)), np.zeros(len(times))
    names = [x.decode().strip() if isinstance(x, bytes) else str(x).strip() for x in cb.get_unique_record_names()]
    for n, ksp in enumerate(kk):
        if "DRN-TO-MVR" in names:
            d = cb.get_data(text="DRN-TO-MVR", kstpkper=ksp)
            if d and len(d[0]):
                q_sump[n] = -d[0]["q"].sum()
        d = cb.get_data(text="DRN", kstpkper=ksp)
        d = [x for x in d if len(x)]
        if d:
            q_drn_left[n] = -sum(x["q"].sum() for x in d)
    if v.get("sump_from_drn_term"):
        q_use = q_drn_left                             # trap: only the part the mover does not take
    elif v.get("sump_from_mvr_term"):
        q_use = q_sump
    else:
        q_use = q_sump + q_drn_left                    # all water removed by the pit-floor drains
    dt = np.diff(np.concatenate([[0.0], times]))
    vol = np.cumsum(q_use * dt)
    obs = np.genfromtxt(ws / "valley.sfr.obs.csv", delimiter=",", names=True)
    q_gauge = -obs["GAUGE"]                           # downstream-flow is negative (leaving the reach)
    q_outlet = -obs["LAST"]                           # flow leaving the model at the last reach
    if v.get("gauge_from_outlet"):
        q_gauge = q_outlet
    maw = flopy.utils.HeadFile(ws / "valley.dw.hds", text="HEAD").get_alldata().reshape(len(times), -1)
    mb = flopy.utils.CellBudgetFile(ws / "valley.dw.bud", precision="double")
    q_maw = np.array([mb.get_data(text="RATE", kstpkper=ksp)[0]["q"].sum() if mb.get_data(text="RATE", kstpkper=ksp) else 0.0
                      for ksp in kk])
    try:
        q_maw_mvr = np.array([mb.get_data(text="RATE-TO-MVR", kstpkper=ksp)[0]["q"].sum() for ksp in kk])
    except Exception:
        q_maw_mvr = np.zeros(len(kk))
    ans = {
        "sump_volume_ML": float(np.interp(t_stop, t, vol)) / 1000.0,
        "creek_flow_gauge_end_of_pumping_ML_per_d": float(np.interp(t_stop, t, q_gauge)) / 1000.0,
        "creek_flow_gauge_2046_ML_per_d": float(q_gauge[-1]) / 1000.0,
        "drawdown_mb3_end_of_pumping_m": float(h_mb3[0] - np.interp(t_stop, t, h_mb3)),
    }
    after = np.where((t > t_stop + 1e-9) & (h_pit >= LAKE_LEVEL))[0]
    if len(after):
        n = after[0]
        tt = t[n - 1] + (LAKE_LEVEL - h_pit[n - 1]) / (h_pit[n] - h_pit[n - 1]) * (t[n] - t[n - 1])
        ans["pit_lake_days_to_165m"] = float(tt - t_stop)
    else:
        ans["pit_lake_days_to_165m"] = None
    bud = flopy.utils.Mf6ListBudget(ws / "valley.lst")
    inc = bud.get_incremental()
    i_stop = int(np.argmin(abs(t - t_stop)))
    ans["_diag"] = dict(
        run_s=t_run, nsteps=int(len(times)), n_nonconverged_steps=n_fail,
        n_tvs_set_lines=lst.count("TVS package: Setting"),
        max_abs_percent_discrepancy=float(np.max(np.abs(inc["PERCENT_DISCREPANCY"]))),
        head_mb3_0=float(h_mb3[0]), head_pit_0=float(h_pit[0]), pit_level_end=float(h_pit[-1]),
        pit_level_at_stop=float(h_pit[i_stop]),
        gauge_premining_ML_d=float(q_gauge[0] / 1000.0), gauge_min_ML_d=float(q_gauge.min() / 1000.0),
        gauge_end_ML_d=float(q_gauge[-1] / 1000.0), outlet_at_stop_ML_d=float(np.interp(t_stop, t, q_outlet) / 1000.0),
        outlet_end_ML_d=float(q_outlet[-1] / 1000.0), r_gauge=info["r_gauge"] + 1, r_dis=info["r_dis"] + 1, nreach=info["nreach"],
        sump_rate_at_stop_ML_d=float(np.interp(t_stop, t, q_use) / 1000.0), sump_rate_max_ML_d=float(q_use.max() / 1000.0),
        vol_at_stage_ML=[float(np.interp(b, t, vol) / 1000.0) for b in info["bounds"][:4]],
        drn_term_volume_ML=float(np.interp(t_stop, t, np.cumsum(q_drn_left * dt)) / 1000.0),
        maw_head_min=[float(x) for x in maw[1:i_stop + 1].min(axis=0)],
        maw_rate_at_stop_m3d=float(q_maw[i_stop]), maw_to_mvr_at_stop_m3d=float(q_maw_mvr[i_stop]),
        records=names,
    )
    ans["_series"] = dict(t=t.tolist(), q_sump_ML_d=(q_use / 1000.0).tolist(), h_pit=h_pit.tolist(), h_mb3=h_mb3.tolist(),
                          q_gauge_ML_d=(q_gauge / 1000.0).tolist())
    if not keep:
        clean_binaries(ws)
    return ans


if __name__ == "__main__":
    t0 = time.time()
    a = solve()
    wall = time.time() - t0
    out = {k: a[k] for k in KEYS}
    (HERE / "answer.json").write_text(json.dumps(out, indent=1))
    (HERE / "reference_diag.json").write_text(json.dumps({"wall_s": wall, **a["_diag"]}, indent=1))
    print(json.dumps(out, indent=1))
    print(json.dumps(a["_diag"], indent=1))
    print(f"wall time {wall:.1f} s")

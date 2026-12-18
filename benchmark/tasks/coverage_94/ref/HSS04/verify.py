"""HSS04 verification -> verify.json.   python verify.py [section ...]   (all sections: about 12 minutes; use sr)

Sections
  refine      time-step halving, horizontal refinement (50 m cells), vertical refinement (every layer split in two)
  solver      the other solver settings, tighter closure
  restart     independent check of all numeric keys: the same history as a chain of separate runs WITHOUT TVK and
              TVS; at each caving the run stops, the properties are changed in the arrays and the heads of the caved
              cells are lowered by hand so that every cell keeps its stored water (alternative formulation of the
              storage-change integration)
  budget      the pumped volume from the cumulative DRN term of the listing file; global water balance
  open        choices the text leaves open (Newton under-relaxation keyword, interblock averaging, length of the
              steady period)
  infeasible  proof for the null key: the farm-bore drawdown record, the same with the mine never closed, and the
              steady state with all drains running for ever
"""
import json, sys, time
from pathlib import Path
import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
import model
from model import (LX, LY, DX, TOP, BOTM, UNITS, CAVED, CAVED_LAYERS, RECH_MM_YR, YEAR, H_NORTH, H_SOUTH,
                   DRAIN_C_LS_PER_M, SEAM_FLOOR, PANELS, T_CLOSE, T_END, FARM_BORE, VW2, TRIGGER_M, WINDOW,
                   WINDOW_STEPS, DAY, KEYS, IMS_SETS)
from common import MF6, scratch, run_mf6, clean_binaries

TID = "HSS04"
TOL = json.loads((HERE / "tol.json").read_text())
REF = json.loads((HERE / "answer.json").read_text())
NUM = [k for k in KEYS if REF[k] is not None]
OUT = HERE / "verify.json"


def rel(a):
    """Change of every numeric key relative to the reference, and that change over the tolerance."""
    d = {}
    for k in NUM:
        if a.get(k) is None:
            d[k] = {"value": None}
            continue
        tol = abs(REF[k]) * TOL[k][1] if TOL[k][0] == "rel" else TOL[k][1]
        d[k] = {"value": a[k], "rel_change": (a[k] - REF[k]) / REF[k], "change_over_tol": abs(a[k] - REF[k]) / tol}
    d["farm_bore_trigger_day"] = a.get("farm_bore_trigger_day")
    if "_diag" in a:
        d["farm_dd_max_m"] = a["_diag"]["farm_dd_max"]
        d["ims_set"] = a["_diag"].get("ims_set")
        d["run_s"] = a["_diag"]["run_s"]
    return d


def save(section, data):
    allv = json.loads(OUT.read_text()) if OUT.exists() else {}
    allv[section] = data
    OUT.write_text(json.dumps(allv, indent=1, default=float))
    print(f"--- {section}")
    print(json.dumps(data, indent=1, default=float))


# ------------------------------------------------------------------------------------------------- restart chain
def stored(h, bot, dz, ss, sy):
    """Water stored in a cell per unit area as MF6 counts it (suptechinfo eqs. 6-1 and 6-8), linear saturation."""
    sf = np.clip((h - bot) / dz, 0.0, 1.0)
    return sy * dz * sf + ss * dz * sf * (h - bot - 0.5 * dz * sf)


def head_for_storage(vol, bot, dz, ss, sy, hmax):
    """Head at which the cell holds `vol` with the storage properties ss, sy (bisection; vol is monotone in h)."""
    lo, hi = bot, max(hmax, bot + dz) + 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if stored(mid, bot, dz, ss, sy) < vol:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def restart_chain():
    nlay, nrow, ncol = 6, int(LY / DX), int(LX / DX)
    tops = np.array([TOP] + BOTM[:-1])
    bots = np.array(BOTM)
    kh = np.array([u[0] for u in UNITS])[:, None, None] * DAY * np.ones((nlay, nrow, ncol))
    kv = np.array([u[1] for u in UNITS])[:, None, None] * DAY * np.ones((nlay, nrow, ncol))
    ss = np.array([u[2] for u in UNITS])[:, None, None] * np.ones((nlay, nrow, ncol))
    sy = np.array([u[3] for u in UNITS])[:, None, None] * np.ones((nlay, nrow, ncol))
    xc = (np.arange(ncol) + 0.5) * DX
    yc = LY - (np.arange(nrow) + 0.5) * DX
    cells = {}
    for name, x0, x1, y0, y1, t0, t1 in PANELS:
        cells[name] = [(i, j) for i in np.where((yc > y0) & (yc < y1))[0] for j in np.where((xc > x0) & (xc < x1))[0]]
        assert len(cells[name]) == 60
    cdrn = DRAIN_C_LS_PER_M * DAY / 1000.0
    chd = [((0, 0, j), H_NORTH) for j in range(ncol)] + [((0, nrow - 1, j), H_SOUTH) for j in range(ncol)]
    rech = RECH_MM_YR / 1000.0 / YEAR

    def run(name, strt, periods, drains, steady=False):
        ws = scratch(TID, "restart_" + name)
        for iset in range(len(IMS_SETS)):
            sim = flopy.mf6.MFSimulation(sim_name="seg", sim_ws=str(ws), exe_name=str(MF6))
            flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(periods), perioddata=periods)
            flopy.mf6.ModflowIms(sim, **IMS_SETS[iset])
            gwf = flopy.mf6.ModflowGwf(sim, modelname="seg", newtonoptions="NEWTON UNDER_RELAXATION")
            flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=DX, delc=DX, top=TOP, botm=BOTM)
            flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=kh, k33=kv)
            flopy.mf6.ModflowGwfic(gwf, strt=strt)
            flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=ss, sy=sy,
                                    steady_state={0: True} if steady else None, transient=None if steady else {0: True})
            flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
            flopy.mf6.ModflowGwfrcha(gwf, recharge=rech)
            if drains:
                flopy.mf6.ModflowGwfdrn(gwf, save_flows=True,
                                        stress_period_data=[((5, i, j), SEAM_FLOOR, cdrn) for (i, j) in drains])
            flopy.mf6.ModflowGwfoc(gwf, head_filerecord="seg.hds", budget_filerecord="seg.cbc",
                                   saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
            sim.write_simulation(silent=True)
            try:
                run_mf6(ws)
                break
            except RuntimeError as ex:
                if iset == len(IMS_SETS) - 1 or "convergence failure" not in str(ex):
                    raise
        hf = flopy.utils.HeadFile(ws / "seg.hds")
        times = np.array(hf.get_times())
        kk = hf.get_kstpkper()
        q = np.zeros(len(times))
        if drains:
            cb = flopy.utils.CellBudgetFile(ws / "seg.cbc", precision="double")
            for n, ksp in enumerate(kk):
                q[n] = -cb.get_data(text="DRN", kstpkper=ksp)[0]["q"].sum()
        dt = np.diff(np.concatenate([[0.0], times]))
        h_farm = hf.get_ts((0, 19, 30))[:, 1]
        h_vw2 = hf.get_ts((3, 19, 39))[:, 1]
        hend = hf.get_data(kstpkper=kk[-1])
        clean_binaries(ws)
        return dict(t=times, vol=np.cumsum(q * dt), h_farm=h_farm, h_vw2=h_vw2, hend=hend)

    def cave(name, h):
        """Change the properties of the caved zone of a panel and lower its heads so that the stored water stays."""
        h = h.copy()
        for k in CAVED_LAYERS:
            dz = tops[k] - bots[k]
            for (i, j) in cells[name]:
                vol = stored(h[k, i, j], bots[k], dz, ss[k, i, j], sy[k, i, j])
                kh[k, i, j] = kv[k, i, j] = CAVED["k"] * DAY
                ss[k, i, j], sy[k, i, j] = CAVED["ss"], CAVED["sy"]
                if h[k, i, j] > bots[k]:
                    h[k, i, j] = head_for_storage(vol, bots[k], dz, CAVED["ss"], CAVED["sy"], h[k, i, j])
        return h

    s0 = run("steady", 240.0, [(1.0, 1, 1.0)], [], steady=True)
    h = s0["hend"]
    h0_farm, h0_vw2 = h[0, 19, 30], h[3, 19, 39]
    geo = (30, 1.2)
    segs = [("s1", 0.0, [(320.0,) + geo], ["LW1"], None),
            ("s2", 320.0, [(30.0,) + tuple(WINDOW_STEPS), (300.0,) + geo], ["LW1", "LW2"], "LW1"),
            ("s3", 650.0, [(310.0,) + geo], ["LW1", "LW2", "LW3"], "LW2"),
            ("s4", 960.0, [(330.0,) + geo], ["LW1", "LW2", "LW3", "LW4"], "LW3"),
            ("s5", 1290.0, [(535.0,) + geo], ["LW1", "LW2", "LW3", "LW4"], "LW4"),
            ("s6", 1825.0, [(5475.0,) + geo], [], None)]
    T, V, DF, DV = [0.0], [0.0], [0.0], [0.0]
    for name, tstart, periods, drn, caved in segs:
        if caved:
            h = cave(caved, h)
        r = run(name, h, periods, [c for p in drn for c in cells[p]])
        T += list(tstart + r["t"])
        V += list(V[-1] + r["vol"])
        DF += list(h0_farm - r["h_farm"])
        DV += list(h0_vw2 - r["h_vw2"])
        h = r["hend"]
    T, V = np.array(T), np.array(V)
    return {"pumped_volume_ML": float(np.interp(T_CLOSE, T, V)) / 1000.0,
            "inflow_after_lw1_caving_L_per_s": float(np.interp(WINDOW[1], T, V) - np.interp(WINDOW[0], T, V))
                                              / (WINDOW[1] - WINDOW[0]) / DAY * 1000.0,
            "drawdown_vw2_day7300_m": float(DV[-1]),
            "farm_bore_trigger_day": None if max(DF) <= TRIGGER_M else float(T[np.argmax(np.array(DF) > TRIGGER_M)]),
            "_farm_dd_max": float(max(DF))}


# ---------------------------------------------------------------------------------------------------- sections
def sec_refine():
    d = {}
    for name, var in [("time_steps_halved", {"tstep_factor": 2}),
                      ("cells_50m", {"refine_xy": 2}),
                      ("layers_split_in_two", {"refine_z": 2})]:
        d[name] = rel(model.solve(var, scratch(TID, "v_" + name)))
        save("refine", d)


def sec_solver():
    d = {}
    for name, var in [("ims_set_1_backtracking", {"ims_set": 1}), ("ims_set_2_theta05", {"ims_set": 2}),
                      ("closure_10x_tighter", {"ims": {"outer_dvclose": 1e-5, "inner_dvclose": 1e-6,
                                                       "rcloserecord": [1e-3, "STRICT"]}}),
                      ("flopy_complex_preset_only", {"ims_replace": {"complexity": "COMPLEX"}})]:
        try:
            d[name] = rel(model.solve(var, scratch(TID, "v_" + name)))
        except Exception as ex:
            d[name] = {"failed": str(ex)[-200:]}
        save("solver", d)


def sec_restart():
    t0 = time.time()
    a = restart_chain()
    d = rel(a)
    d["farm_dd_max_m"] = a["_farm_dd_max"]
    d["wall_s"] = time.time() - t0
    save("restart", d)


def sec_budget():
    ws = scratch(TID, "v_budget")
    a = model.solve({}, ws, keep=True)
    bud = flopy.utils.Mf6ListBudget(ws / "mine.lst")
    cum = bud.get_cumulative()
    t = cum["totim"] - 1.0
    n = int(np.argmin(abs(t - T_CLOSE)))
    names = cum.dtype.names
    row = {k: float(cum[k][n]) for k in names if k not in ("totim", "time_step", "stress_period")}
    drn_out = row["DRN_OUT"]
    sto = (row.get("STO-SS_IN", 0) - row.get("STO-SS_OUT", 0)) + (row.get("STO-SY_IN", 0) - row.get("STO-SY_OUT", 0))
    ext = (row.get("RCHA_IN", row.get("RCH_IN", 0)) + row.get("CHD_IN", 0) - row.get("CHD_OUT", 0))
    clean_binaries(ws)
    save("budget", {"day": float(t[n]), "listing_cumulative_DRN_OUT_ML": drn_out / 1000.0,
                    "reference_pumped_volume_ML": a["pumped_volume_ML"],
                    "rel_diff": (drn_out / 1000.0 - a["pumped_volume_ML"]) / a["pumped_volume_ML"],
                    "from_storage_ML": sto / 1000.0, "recharge_plus_net_fixed_head_ML": ext / 1000.0,
                    "balance_ML": (sto + ext - drn_out) / 1000.0,
                    "drainable_water_of_caved_zones_before_caving_ML": 4 * 600000.0 * 0.01 * 84.0 / 1000.0,
                    "max_abs_percent_discrepancy_of_any_step": a["_diag"]["max_abs_percent_discrepancy"],
                    "terms_m3": row})


def sec_open():
    d = {}
    for name, var in [("newton_without_under_relaxation_keyword", {"newton": "NEWTON"}),
                      ("steady_period_0p001_day", {"steady_len": 0.001}),
                      ("year_365_days_for_recharge", {"rech_factor": 365.25 / 365.0}),
                      ("window_steps_geometric_60", {"window_steps": [60, 1.05]}),
                      ("averaging_logarithmic", {"cell_averaging": "LOGARITHMIC"}),
                      ("averaging_amt_lmk", {"cell_averaging": "AMT-LMK"})]:
        try:
            d[name] = rel(model.solve(var, scratch(TID, "v_" + name)))
        except Exception as ex:
            d[name] = {"failed": str(ex)[-200:]}
        save("open", d)


def sec_infeasible():
    d = {"trigger_m": TRIGGER_M}
    a = model.solve({}, scratch(TID, "v_inf_ref"))
    s = a["_series"]
    dd = np.array(s["dd_farm"])
    d["reference"] = {"max_drawdown_m": float(dd.max()), "day_of_max": float(s["t"][int(dd.argmax())]),
                      "monotone_rising": bool(np.all(np.diff(dd) > -1e-6)),
                      "drawdown_at_days": {str(int(x)): float(np.interp(x, s["t"], dd)) for x in (320, 1290, 1825, 3650, 5475, 7300)},
                      "max_over_trigger": float(dd.max() / TRIGGER_M)}
    b = model.solve({"permanent_drains": True}, scratch(TID, "v_inf_perm"))
    d["mine_never_closed_to_day_7300"] = {"max_drawdown_m": b["_diag"]["farm_dd_max"], "trigger_day": b["farm_bore_trigger_day"]}
    c = model.solve({"permanent_drains": True, "all_steady": True}, scratch(TID, "v_inf_steady"))
    d["steady_state_all_drains_for_ever"] = {"drawdown_m": c["_diag"]["farm_dd_end"],
                                             "over_trigger": c["_diag"]["farm_dd_end"] / TRIGGER_M}
    save("infeasible", d)


if __name__ == "__main__":
    secs = sys.argv[1:] or ["budget", "restart", "solver", "open", "infeasible", "refine"]
    for s in secs:
        globals()["sec_" + s]()

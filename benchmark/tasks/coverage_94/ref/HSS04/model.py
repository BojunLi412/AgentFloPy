"""HSS04 reference: longwall mine beneath an aquifer-aquitard system (TVK + TVS), built from the task text alone.

    solve(variant=None, ws=None) -> dict of answers (+ diagnostics under keys that start with "_")
Run as a script: writes answer.json next to this file and prints the wall time.

Units of the model: metres and days. The text gives K in m/s, recharge in mm/yr, the drain conductance in L/s per
metre of head; it asks for L/s and ML.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, scratch, run_mf6, clean_binaries

HERE = Path(__file__).resolve().parent
TID = "HSS04"
DAY = 86400.0

# ----------------------------------------------------------------------------------------------- the text's numbers
LX, LY, DX = 6000.0, 4000.0, 100.0                      # domain (m) and cell size
TOP = 250.0
BOTM = [220.0, 180.0, 140.0, 100.0, 60.0, 56.0]         # layer bottoms, m AHD
#            Kh (m/s)  Kv (m/s)  Ss (1/m)  Sy
UNITS = [(5.0e-5, 5.0e-6, 1.0e-5, 0.10),                # 1 alluvium and weathered rock
         (3.0e-9, 3.0e-10, 5.0e-6, 0.01),               # 2 claystone
         (3.0e-9, 3.0e-10, 5.0e-6, 0.01),               # 3 claystone
         (2.0e-7, 2.0e-9, 2.0e-6, 0.01),                # 4 sandstone
         (2.0e-7, 2.0e-9, 2.0e-6, 0.01),                # 5 sandstone
         (1.0e-6, 1.0e-7, 5.0e-6, 0.01)]                # 6 coal seam
CAVED = dict(k=2.0e-6, ss=1.0e-5, sy=0.08)              # caved zone: isotropic K (m/s), Ss, Sy; layers 4-6 in a panel
CAVED_LAYERS = (3, 4, 5)                                # 0-based: model layers 4, 5, 6
RECH_MM_YR = 25.0
YEAR = 365.25                                           # days per year (stated in the text)
H_NORTH, H_SOUTH = 246.0, 234.0                         # fixed heads in layer 1, rows 1 and 40
DRAIN_C_LS_PER_M = 2.0                                  # L/s per metre of head, per drained cell
SEAM_FLOOR = 56.0
# panels: x from..to, y from..to (m), extraction start and end (days)
PANELS = [("LW1", 2100.0, 2400.0, 1000.0, 3000.0, 0.0, 320.0),
          ("LW2", 2500.0, 2800.0, 1000.0, 3000.0, 320.0, 650.0),
          ("LW3", 2900.0, 3200.0, 1000.0, 3000.0, 650.0, 960.0),
          ("LW4", 3300.0, 3600.0, 1000.0, 3000.0, 960.0, 1290.0)]
T_CLOSE, T_END = 1825.0, 7300.0
FARM_BORE = (3050.0, 2050.0, 1)                         # x, y, model layer (1-based)
VW2 = (3950.0, 2050.0, 4)                               # sandstone piezometer
TRIGGER_M = 2.0
WINDOW = (320.0, 350.0)                                 # the 30 days after the caving of LW1
WINDOW_STEPS = (120, 1.0)                               # time steps of the reference inside that window

# Solver settings. The reference uses set 0. The caving events are hard steps for the Newton iteration (cells that
# are full lose most of their saturation at once); variant runs that do not converge with set 0 fall back to the
# next sets. All converged sets give the same answers (verify.py).
_IMS = dict(complexity="COMPLEX", linear_acceleration="BICGSTAB", outer_dvclose=1e-4, outer_maximum=500,
            inner_maximum=200, inner_dvclose=1e-5, rcloserecord=[1e-2, "STRICT"])
IMS_SETS = [
    dict(_IMS, under_relaxation="DBD", under_relaxation_theta=0.7, under_relaxation_kappa=0.1,
         under_relaxation_gamma=0.0, under_relaxation_momentum=0.0, backtracking_number=0),
    dict(_IMS, under_relaxation="DBD", under_relaxation_theta=0.8, under_relaxation_kappa=1e-4,
         under_relaxation_gamma=0.0, under_relaxation_momentum=0.0, backtracking_number=20,
         backtracking_tolerance=1.05, backtracking_reduction_factor=0.1, backtracking_residual_limit=0.002),
    dict(_IMS, under_relaxation="DBD", under_relaxation_theta=0.5, under_relaxation_kappa=0.05,
         under_relaxation_gamma=0.0, under_relaxation_momentum=0.0, backtracking_number=0, outer_maximum=1500),
    dict(_IMS, under_relaxation="SIMPLE", under_relaxation_gamma=0.3, backtracking_number=0, outer_maximum=3000),
]

KEYS = ["pumped_volume_ML", "inflow_after_lw1_caving_L_per_s", "drawdown_vw2_day7300_m", "farm_bore_trigger_day"]


def cell_of(x, y, dx):
    """(row, col), 0-based, of the cell that holds the point; y is counted from the south edge."""
    return int((LY - y) // dx), int(x // dx)


def build(variant, ws):
    v = dict(variant or {})
    rxy = int(v.get("refine_xy", 1))                 # split every cell rxy x rxy in plan
    rz = int(v.get("refine_z", 1))                   # split every layer in rz sublayers
    tfac = float(v.get("tstep_factor", 1.0))         # more time steps per period (2 = halved steps, roughly)
    kfac = float(v.get("k_unit_factor", DAY))        # m/s -> m/d
    dx = DX / rxy
    nrow, ncol = int(round(LY / dx)), int(round(LX / dx))
    nlay0 = len(BOTM)
    tops0 = [TOP] + BOTM[:-1]
    botm, lay_of = [], []
    for k in range(nlay0):
        for j in range(1, rz + 1):
            botm.append(tops0[k] - (tops0[k] - BOTM[k]) * j / rz)
            lay_of.append(k)
    nlay = len(botm)
    lay_of = np.array(lay_of)

    # --- time: steady pre-mining period, then one period per interval between the dates of the text, plus a break
    #     30 days after the caving of LW1 (the end of the window of the second key)
    dates = sorted({0.0, T_CLOSE, T_END, WINDOW[0], WINDOW[1]} | {p[5] for p in PANELS} | {p[6] for p in PANELS})
    if v.get("no_window_break"):
        dates.remove(WINDOW[1])
    if v.get("coarse_periods"):                      # (exploration) yearly periods
        dates = [0.0] + [YEAR * i for i in range(1, 20)] + [T_END]
    assert dates[0] == 0.0 and dates[-1] == T_END
    nstp0 = v.get("nstp", 30)
    tsmult = float(v.get("tsmult", 1.2))
    perioddata = [(float(v.get("steady_len", 1.0)), 1, 1.0)]
    for a, b in zip(dates[:-1], dates[1:]):
        n = int(round(nstp0 * tfac))
        if v.get("one_step"):
            n, tm = int(v["one_step"]), 1.0
        elif (a, b) == WINDOW:                       # the 30-day window of the second key: finer steps
            n0, tm0 = v.get("window_steps", WINDOW_STEPS)
            n, tm = int(round(n0 * tfac)), tm0 ** (1.0 / tfac)
        else:
            tm = tsmult ** (1.0 / tfac)
        perioddata.append((b - a, n, tm))
    nper = len(perioddata)

    def period_of(t):
        """0-based stress period that starts at day t (period 0 is the steady pre-mining period)."""
        if v.get("coarse_periods"):
            return 1 + int(np.searchsorted(np.array(dates[:-1]), t - 1e-9))   # first period starting at or after t
        return 1 + dates.index(t)

    sim = flopy.mf6.MFSimulation(sim_name="mine", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=nper, perioddata=perioddata)
    ims = dict(IMS_SETS[int(v.get("ims_set", 0))])
    ims.update(v.get("ims", {}))
    ims = v.get("ims_replace", ims)
    flopy.mf6.ModflowIms(sim, **ims)
    newton = v.get("newton", "NEWTON UNDER_RELAXATION")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="mine", newtonoptions=newton)   # only DRN saves its flows (disk)
    flopy.mf6.ModflowGwfdis(gwf, length_units="METERS", nlay=nlay, nrow=nrow, ncol=ncol, delr=dx, delc=dx,
                            top=TOP, botm=botm)
    units = v.get("_units", UNITS)                   # (design exploration only)
    caved = v.get("_caved", CAVED)
    kh = np.array([units[k][0] for k in lay_of]) * kfac
    kv = np.array([units[k][1] for k in lay_of]) * kfac
    ss = np.array([units[k][2] for k in lay_of])
    sy = np.array([units[k][3] for k in lay_of])
    conv_bedrock = int(v.get("iconvert_bedrock", 1))
    iconv = np.array([1 if (k == 0) else conv_bedrock for k in lay_of])
    ones = np.ones((nlay, nrow, ncol))
    npf = flopy.mf6.ModflowGwfnpf(gwf, icelltype=iconv[:, None, None] * ones.astype(int), k=kh[:, None, None] * ones,
                                  k33=kv[:, None, None] * ones,
                                  alternative_cell_averaging=v.get("cell_averaging"))
    flopy.mf6.ModflowGwfic(gwf, strt=240.0)

    # --- storage: steady in period 1 (0-based 0), transient afterwards
    tvs_mode = v.get("tvs", "on")           # on | skip (STO blocks for periods 1 and 2 only) | disable | none
    if v.get("all_steady"):
        sto_kw = dict(steady_state={0: True})
    elif tvs_mode == "skip":
        sto_kw = dict(steady_state={0: True}, transient={1: True})
    else:                                   # a PERIOD block in every period, or MF6 6.8.1 skips the TVS data
        sto_kw = dict(steady_state={0: True}, transient={k: True for k in range(1, nper)})
    sto = flopy.mf6.ModflowGwfsto(gwf, iconvert=iconv[:, None, None] * ones.astype(int), ss=ss[:, None, None] * ones,
                                  sy=sy[:, None, None] * ones, **sto_kw)

    # --- boundaries
    chd = []
    for k in np.where(lay_of == 0)[0]:               # (with refine_z: only sublayers whose bottom is below the head)
        for j in range(ncol):
            if botm[k] < H_NORTH:
                chd.append(((int(k), 0, j), H_NORTH))
            if botm[k] < H_SOUTH:
                chd.append(((int(k), nrow - 1, j), H_SOUTH))
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    rech = RECH_MM_YR / 1000.0 / YEAR * float(v.get("rech_factor", 1.0))
    flopy.mf6.ModflowGwfrcha(gwf, recharge=rech)

    # --- panels: cells, drains, caved zone
    seam_layers = [int(k) for k in np.where(lay_of == 5)[0]]
    kdrn = seam_layers[-1]                         # the drain sits in the (lowest) seam sublayer, at the seam floor
    cdrn = DRAIN_C_LS_PER_M * float(v.get("drain_unit_factor", DAY / 1000.0)) / rxy ** 2   # per cell, m2/d
    xc = (np.arange(ncol) + 0.5) * dx
    yc = LY - (np.arange(nrow) + 0.5) * dx
    panel_cells = {}
    for name, x0, x1, y0, y1, t0, t1 in PANELS:
        rows = np.where((yc > y0) & (yc < y1))[0]
        cols = np.where((xc > x0) & (xc < x1))[0]
        cells = [(int(i), int(j)) for i in rows for j in cols]
        assert len(cells) * dx * dx == (x1 - x0) * (y1 - y0) == 600000.0, name    # text: 300 m x 2000 m
        if rxy == 1:
            assert len(rows) == 20 and len(cols) == 3
        panel_cells[name] = cells
    drn_spd, tvk_spd, tvs_spd = {}, {}, {}
    perm = bool(v.get("permanent_drains", False))    # infeasibility proof: the mine is never closed
    for kper in range(1, nper):
        t = dates[kper - 1]
        lst = []
        for name, x0, x1, y0, y1, t0, t1 in PANELS:
            if period_of(t0) <= kper and (perm or kper < period_of(T_CLOSE)):
                lst += [((kdrn, i, j), SEAM_FLOOR, cdrn) for (i, j) in panel_cells[name]]
        drn_spd[kper] = lst
    drn_spd[0] = []
    kcav = caved["k"] * kfac
    cav_layers = [int(k) for k in np.where(np.isin(lay_of, CAVED_LAYERS))[0]]
    for name, x0, x1, y0, y1, t0, t1 in PANELS:
        kper = period_of(t1)
        rows_k, rows_s = [], []
        for k in cav_layers:
            for (i, j) in panel_cells[name]:
                rows_k.append(((k, i, j), "K", kcav))
                if v.get("tvk_k33", True):
                    rows_k.append(((k, i, j), "K33", kcav))
                rows_s.append(((k, i, j), "SS", caved["ss"]))
                rows_s.append(((k, i, j), "SY", caved["sy"]))
        if rxy == 1 and rz == 1:
            assert len(rows_s) == 2 * 180                 # text: 180 caved cells per panel (SS and SY each)
        tvk_spd[kper] = tvk_spd.get(kper, []) + rows_k
        tvs_spd[kper] = tvs_spd.get(kper, []) + rows_s
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=drn_spd, maxbound=4 * 60 * rxy * rxy, save_flows=True)
    if not v.get("no_tvk"):
        flopy.mf6.ModflowUtltvk(npf, perioddata=tvk_spd, print_input=False)
    if tvs_mode != "none":
        flopy.mf6.ModflowUtltvs(sto, perioddata=tvs_spd, print_input=True,
                                disable_storage_change_integration=(tvs_mode == "disable"))
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="mine.hds", budget_filerecord="mine.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    # observation cells: the 100 m cell that holds the point (in a refined grid: all its sub-cells, averaged)
    def obs_cells(pt):
        r0, c0 = cell_of(pt[0], pt[1], DX)
        ks = [int(k) for k in np.where(lay_of == pt[2] - 1)[0]]
        return [(k, r0 * rxy + a, c0 * rxy + b) for k in ks for a in range(rxy) for b in range(rxy)]
    farm_cells, vw2_cells = obs_cells(FARM_BORE), obs_cells(VW2)
    if rxy == 1 and rz == 1:
        assert [tuple(x + 1 for x in c) for c in farm_cells] == [(1, 20, 31)]
        assert [tuple(x + 1 for x in c) for c in vw2_cells] == [(4, 20, 40)]
    info = dict(dates=dates, nper=nper, farm=farm_cells, vw2=vw2_cells, dx=dx, nlay=nlay, lay_of=lay_of,
                panel_cells=panel_cells, kdrn=kdrn, cav_layers=cav_layers, botm=np.array(botm), nrow=nrow, ncol=ncol,
                perioddata=perioddata, ntvk=sum(len(x) for x in tvk_spd.values()), ntvs=sum(len(x) for x in tvs_spd.values()))
    return sim, info


def solve(variant=None, ws=None, keep=False):
    v = dict(variant or {})
    ws = Path(ws) if ws else scratch(TID, "ref")
    sets = [int(v["ims_set"])] if "ims_set" in v else list(range(len(IMS_SETS)))
    for n, iset in enumerate(sets):
        sim, info = build(dict(v, ims_set=iset), ws)
        sim.write_simulation(silent=True)
        try:
            t_run = run_mf6(ws)
            break
        except RuntimeError as ex:
            if n == len(sets) - 1 or "convergence failure" not in str(ex):
                raise
    lst = (ws / "mine.lst").read_text()
    n_tvs_set = lst.count("TVS package: Setting")
    hf = flopy.utils.HeadFile(ws / "mine.hds")
    cb = flopy.utils.CellBudgetFile(ws / "mine.cbc", precision="double")
    times = np.array(hf.get_times())
    kk = hf.get_kstpkper()
    t = times - float(v.get("steady_len", 1.0))      # days since the start of mining (after the steady period)
    # --- heads at the two points
    hfarm = hf.get_ts(info["farm"])[:, 1:].mean(axis=1)
    hvw2 = hf.get_ts(info["vw2"])[:, 1:].mean(axis=1)
    dd_farm = hfarm[0] - hfarm
    dd_vw2 = hvw2[0] - hvw2
    # --- drain outflow per step (m3/d, positive = out of the ground) and step lengths
    q = np.zeros(len(times))
    for n, ksp in enumerate(kk):
        d = cb.get_data(text="DRN", kstpkper=ksp)
        if d and len(d[0]):
            q[n] = -d[0]["q"].sum()
    dt = np.diff(np.concatenate([[0.0], times]))
    vol = np.cumsum(q * dt)                            # m3, the model's own cumulative drain outflow
    def vol_at(day):
        return float(np.interp(day, t, vol))
    ans = {
        "pumped_volume_ML": vol_at(T_CLOSE) / 1000.0,
        "inflow_after_lw1_caving_L_per_s": (vol_at(WINDOW[1]) - vol_at(WINDOW[0])) / (WINDOW[1] - WINDOW[0]) / DAY * 1000.0,
        "drawdown_vw2_day7300_m": float(np.interp(T_END, t, dd_vw2)),
    }
    # first day the farm-bore drawdown exceeds the trigger (linear interpolation between output times), else None
    above = np.where(dd_farm > TRIGGER_M)[0]
    if len(above):
        n = above[0]
        day = t[n] if n == 0 else t[n - 1] + (TRIGGER_M - dd_farm[n - 1]) / (dd_farm[n] - dd_farm[n - 1]) * (t[n] - t[n - 1])
        ans["farm_bore_trigger_day"] = float(day)
    else:
        ans["farm_bore_trigger_day"] = None
    # --- diagnostics
    hend = hf.get_data(kstpkper=kk[-1])
    hclose = hf.get_data(totim=times[np.argmin(abs(t - T_CLOSE))])
    bud = flopy.utils.Mf6ListBudget(ws / "mine.lst")
    inc = bud.get_incremental()
    pd_max = float(np.max(np.abs(inc["PERCENT_DISCREPANCY"])))
    ans["_diag"] = dict(
        run_s=t_run, ims_set=iset, nsteps=int(len(times)), n_tvs_set_lines=n_tvs_set, ntvk=info["ntvk"], ntvs=info["ntvs"],
        max_abs_percent_discrepancy=pd_max,
        farm_dd_max=float(dd_farm.max()), farm_dd_max_day=float(t[np.argmax(dd_farm)]), farm_dd_end=float(dd_farm[-1]),
        farm_head0=float(hfarm[0]), vw2_head0=float(hvw2[0]), vw2_dd_close=float(np.interp(T_CLOSE, t, dd_vw2)),
        vw2_head_end=float(hvw2[-1]),
        q_Ls_at=dict((str(int(d)), float(np.interp(d, t, q)) / 86.4) for d in (320, 650, 960, 1290, 1825)),
        vol_ML_at=dict((str(int(d)), vol_at(d) / 1000.0) for d in (320, 650, 960, 1290, 1825)),
        q_max_Ls=float(q.max() / 86.4), min_head=float(hend.min()), min_head_close=float(hclose.min()),
        v30_after=dict((str(int(d)), (vol_at(d + 30) - vol_at(d)) / 1000.0) for d in (0, 320, 650, 960, 1290)),
        v30_max=float(max((vol_at(d + 30) - vol_at(d)) / 1000.0 for d in np.arange(0, 1795.01, 1.0))),
    )
    ans["_series"] = dict(t=t.tolist(), q_Ls=(q / 86.4).tolist(), dd_farm=dd_farm.tolist(), dd_vw2=dd_vw2.tolist())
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

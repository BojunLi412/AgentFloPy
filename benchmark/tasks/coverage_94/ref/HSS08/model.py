"""HSS08 reference: fen on a valley floor, nested DISV grid, array-based RCH and EVT driven by time-array
series, a ditch (open-water strip + outfall weir) that is backfilled on 1 October 2026 (TVK + removal of the weir).
The task text is in make_record.py; every number below is from that text (EXT_DEPTH is the client's answer to the
one question the text leaves open).

    solve(variant=None, ws=None) -> dict of answers (+ diagnostics under keys starting with '_')
Run as a script: writes answer.json and prints the wall time."""
import sys, json, time
from pathlib import Path
import numpy as np
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import *  # noqa
import flopy
from flopy.utils.lgrutil import Lgr

TID = "HSS08"
from tol import KEYS, TOL  # noqa

# ---------------------------------------------------------------- data of the request
LX, LY, DP, NCPP = 900.0, 600.0, 20.0, 2   # domain, coarse cell size (m), refinement factor
FEN = (300.0, 600.0, 60.0, 300.0)          # fen rectangle x0, x1, y0, y1 (m)
REFINE = (260.0, 640.0, 0.0, 340.0)        # rectangle in which every 20 m cell is split into 2 x 2 cells of 10 m
YV = 300.0                                 # valley floor: y <= 300 m
BASE = 22.0                                # aquifer base (m)
STAGE = 30.0                               # stream stage (m)
K_SAND, K_FEN = 1.0e-4, 2.0e-5             # m/s
SY_SAND, SY_FEN = 0.25, 0.18
SS = 1.0e-5                                # 1/m
DITCH = (440.0, 450.0, 80.0, 260.0)        # ditch strip x0, x1, y0, y1 (m): 10 m wide, 180 m long
UPSLOPE = 0.06
K_DITCH, K_FILL = 1.0e-1, 1.0e-5           # m/s
WEIR_CREST, WEIR_COND = 30.45, 50000.0    # m, m2/d (at the southern end of the ditch)
SEEP_LEAK = 1.0                            # surface-seepage conductance per unit area (1/d)
EXT_DEPTH = 0.75                           # m  (the value the client gives when asked)
P1 = (385.0, 205.0)
DAYS = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
P_MM = [62, 46, 52, 44, 58, 66, 74, 70, 58, 60, 64, 68]          # precipitation, mm/month
R_MM = [48, 34, 28, 12, 6, 2, 0, 0, 4, 18, 40, 52]               # net recharge of the upland, mm/month
PET_MMD = [0.3, 0.5, 1.0, 1.9, 2.8, 3.4, 3.6, 3.0, 1.9, 1.0, 0.5, 0.3]   # potential ET, mm/d
NYEAR = 3                                  # 2025, 2026, 2027 (no leap year)
T_BACKFILL = 365.0 + sum(DAYS[:9])         # 1 October 2026 00:00 = day 638
assert T_BACKFILL == 638.0 and sum(DAYS) == 365
SEC = 86400.0


def land(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    return np.where(y <= YV, 30.6 + 0.003 * y, 31.5 + UPSLOPE * (y - YV))


def build_grid(ncpp=NCPP, dp=DP):
    """Nested DISV grid: dp-m cells, every cell inside the rectangle REFINE split into ncpp x ncpp cells."""
    ncol, nrow = int(round(LX / dp)), int(round(LY / dp))
    idom = np.ones((1, nrow, ncol), int)
    rf = REFINE
    j0, j1 = int(round(rf[0] / dp)), int(round(rf[1] / dp))
    i0, i1 = int(round((LY - rf[3]) / dp)), int(round((LY - rf[2]) / dp))
    idom[0, i0:i1, j0:j1] = 0
    lgr = Lgr(1, nrow, ncol, np.full(ncol, dp), np.full(nrow, dp), 40.0, np.full((1, nrow, ncol), BASE), idom,
              ncpp=ncpp, ncppl=[1], xllp=0.0, yllp=0.0)
    gp = lgr.to_disv_gridprops()
    xc = np.array([c[1] for c in gp["cell2d"]]); yc = np.array([c[2] for c in gp["cell2d"]])
    return gp, xc, yc


def solve(variant=None, ws=None):
    v = dict(variant or {})
    ext = v.get("ext", EXT_DEPTH)
    dtmax = v.get("dt", 1.0)                       # time step (d)
    ncpp = v.get("ncpp", NCPP); dp = v.get("dp", DP)
    newton = v.get("newton", True)
    ws = Path(ws) if ws else scratch(TID, v.get("name", "ref"))

    gp, xc, yc = build_grid(ncpp, dp)
    ncpl = gp["ncpl"]
    dfine = dp / ncpp
    area_h = np.zeros(ncpl)                        # cell areas from the vertices
    vx = {vv[0]: (vv[1], vv[2]) for vv in gp["vertices"]}
    for c in gp["cell2d"]:
        pts = np.array([vx[i] for i in c[4:4 + c[3]]])
        area_h[c[0]] = 0.5 * abs(np.dot(pts[:, 0], np.roll(pts[:, 1], -1)) - np.dot(pts[:, 1], np.roll(pts[:, 0], -1)))
    assert abs(area_h.sum() - LX * LY) < 1e-6
    fen = (xc > FEN[0]) & (xc < FEN[1]) & (yc > FEN[2]) & (yc < FEN[3])
    valley = yc <= YV
    assert abs(area_h[fen].sum() - 72000.0) < 1e-6 and abs(area_h[valley].sum() - 270000.0) < 1e-6
    refined = (xc > REFINE[0]) & (xc < REFINE[1]) & (yc > REFINE[2]) & (yc < REFINE[3])
    if dp == DP and ncpp == NCPP:
        assert ncpl == 2319 and refined.sum() == 1292 and (~refined).sum() == 1027 and fen.sum() == 720
        assert np.allclose(area_h[refined], 100.0) and np.allclose(area_h[~refined], 400.0)
    ditch = (xc > DITCH[0]) & (xc < DITCH[1]) & (yc > DITCH[2]) & (yc < DITCH[3])
    assert abs(area_h[ditch].sum() - 1800.0) < 1e-6 and (ditch & ~fen).sum() == 0
    if dp == DP and ncpp == NCPP:
        assert ditch.sum() == 18
    half = np.sqrt(area_h) / 2.0                    # cells are squares
    stream = (yc - half) < 1e-6                     # every cell that touches the southern edge y = 0
    assert abs((2 * half[stream]).sum() - LX) < 1e-6
    if dp == DP and ncpp == NCPP:
        assert stream.sum() == 26 + 38
    top = land(xc, yc)
    if v.get("numbering_trap"):
        # stream cells addressed with the row/column arithmetic of the regular 20 m grid (cell = row * ncol + column), as if
        # the nested DISV grid still numbered its cells like the regular grid it was made from
        nrow_p, ncol_p = int(round(LY / dp)), int(round(LX / dp))
        idx = (nrow_p - 1) * ncol_p + np.arange(ncol_p)
        stream = np.zeros(ncpl, bool); stream[idx] = True
    k = np.where(fen, K_FEN, K_SAND) * SEC
    k_open = k.copy(); k_open[ditch] = v.get("k_ditch", K_DITCH) * SEC
    sy = np.where(fen, SY_FEN, SY_SAND)
    weir = np.where(ditch & (yc < yc[ditch].min() + 1e-6))[0]      # southernmost ditch cell(s)
    dist = np.hypot(xc - P1[0], yc - P1[1])
    ip1 = np.where(dist < dist.min() + 1e-6)[0]      # the cell that contains P1 (refined test grids: the 4 around it)
    if dp == DP and ncpp == NCPP:
        assert len(ip1) == 1 and dist.min() < 1e-9   # P1 is a cell centre of the prescribed grid
    assert fen[ip1].all() and not ditch[ip1].any() and abs(area_h[weir].sum() - 10.0 * dfine) < 1e-6

    # ---- monthly rates (m/d) per zone
    def rch_arr(m):
        return np.where(valley, P_MM[m], R_MM[m]) / 1000.0 / DAYS[m]

    def pet_arr(m):
        f = v.get("pet_factor", 1.0)
        a = np.where(valley, PET_MMD[m] / 1000.0, 0.0) * f
        if v.get("pet_per_month"):
            a = a / DAYS[m]
        return a
    rch_mean = np.where(valley, sum(P_MM), sum(R_MM)) / 1000.0 / 365.0
    pet_mean = np.where(valley, sum(p * d for p, d in zip(PET_MMD, DAYS)), 0.0) / 1000.0 / 365.0
    if v.get("pet_per_month"):
        pet_mean = np.where(valley, sum(PET_MMD), 0.0) / 1000.0 / 365.0

    # ---- simulation: period 1 steady (1 d, annual-mean rates, ditch open), then one stress period per month
    t_end = 365.0 * NYEAR
    T0 = 1.0                                        # length of the steady period; 1 Jan 2025 00:00 is t = T0
    sim = flopy.mf6.MFSimulation(sim_name="fen", sim_ws=str(ws), exe_name=str(MF6))
    months = DAYS * NYEAR
    nstp = [max(1, int(round(d / dtmax))) for d in months]
    KB = 1 + 12 + 9                                 # (0-based) stress period that starts on 1 October 2026
    assert abs(sum(months[:KB - 1]) - T_BACKFILL) < 1e-9
    flopy.mf6.ModflowTdis(sim, nper=1 + len(months), time_units="days",
                          perioddata=[(T0, 1, 1.0)] + [(float(d), n, 1.0) for d, n in zip(months, nstp)])
    if v.get("ims_default"):                        # what a solver gets who does not touch the solver settings
        flopy.mf6.ModflowIms(sim, complexity=v["ims_default"])
    else:
        flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=1e-4,
                             outer_maximum=200, inner_maximum=200, linear_acceleration="bicgstab",
                             under_relaxation="dbd" if newton else None, under_relaxation_theta=0.9 if newton else None,
                             under_relaxation_kappa=0.0001 if newton else None, under_relaxation_gamma=0.0 if newton else None)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="fen", save_flows=True,
                               newtonoptions="newton" if newton else None)
    flopy.mf6.ModflowGwfdisv(gwf, nlay=1, ncpl=ncpl, nvert=gp["nvert"], vertices=gp["vertices"], cell2d=gp["cell2d"],
                             top=top, botm=np.full((1, ncpl), BASE), length_units="meters")
    flopy.mf6.ModflowGwfic(gwf, strt=top)
    npf = flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=k_open, save_specific_discharge=False,
                                  xt3doptions="xt3d" if v.get("xt3d") else None)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=v.get("iconvert", 1), ss=v.get("ss", SS), sy=sy,
                            steady_state={0: True}, transient={1: True})
    # stream
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, int(i)), STAGE) for i in np.where(stream)[0]])
    # surface seepage on the valley floor (pname seep) and the outfall weir of the ditch (pname weir)
    seep = [((0, int(i)), float(top[i]), float(v.get("seep_leak", SEEP_LEAK) * area_h[i])) for i in np.where(valley)[0]]
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=seep, pname="seep", filename="fen.seep.drn", save_flows=True)
    wspd = {0: [((0, int(i)), WEIR_CREST, v.get("weir_cond", WEIR_COND) / len(weir)) for i in weir]}
    if not v.get("weir_stays"):
        wspd[KB] = []
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=wspd, pname="weir", filename="fen.weir.drn", save_flows=True)
    # backfill: TVK at the start of the stress period of October 2026
    if not v.get("no_tvk"):
        names = v.get("tvk_names", ["K"])            # the reference (no XT3D) needs K only; see the evidence folder
        flopy.mf6.ModflowUtltvk(npf, perioddata={v.get("tvk_period", KB): [((0, int(i)), nm, K_FILL * SEC)
                                                                         for nm in names for i in np.where(ditch)[0]]},
                                filename="fen.npf.tvk")
    # recharge and ET: time-array series (stepwise, one array per month), mean rates in the steady period
    tas_r, tas_e = {0.0: rch_mean}, {0.0: pet_mean}
    if v.get("ss_january"):                      # steady period driven by the first monthly record
        tas_r, tas_e = {0.0: rch_arr(0)}, {0.0: pet_arr(0)}
    t = T0
    for yr in range(NYEAR):
        for m in range(12):
            tas_r[t] = rch_arr(m); tas_e[t] = pet_arr(m)
            t += DAYS[m]
    assert abs(t - (T0 + t_end)) < 1e-9
    tas_r[t] = rch_arr(0); tas_e[t] = pet_arr(0)          # closing record at the end of the simulation
    method = v.get("tas_method", "stepwise")
    rcha = flopy.mf6.ModflowGwfrcha(gwf, recharge="TIMEARRAYSERIES rchtas", save_flows=True)
    rcha.tas.initialize(filename="fen.rch.tas", tas_array=tas_r, time_series_namerecord="rchtas",
                        interpolation_methodrecord=method)
    surf = top if not v.get("surface_default") else np.zeros(ncpl)
    evta = flopy.mf6.ModflowGwfevta(gwf, surface=surf, depth=np.full(ncpl, ext), rate="TIMEARRAYSERIES pettas",
                                    save_flows=True)
    evta.tas.initialize(filename="fen.evt.tas", tas_array=tas_e, time_series_namerecord="pettas",
                        interpolation_methodrecord=method)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="fen.hds", budget_filerecord="fen.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    rt = run_mf6(ws)

    # ---- results
    hds = flopy.utils.HeadFile(str(ws / "fen.hds"))
    times = np.array(hds.get_times())               # simulation time; calendar day = time - T0
    head = hds.get_alldata()[:, 0, 0, :]
    cbc = flopy.utils.CellBudgetFile(str(ws / "fen.cbc"), precision="double")
    kk = cbc.get_kstpkper()
    dts = np.diff(np.concatenate([[0.0], times]))
    day_end = times - T0                            # end of each step in days after 1 Jan 2025 00:00

    def volume(text, mask, t0, t1, paknam=None):
        """volume (m3, positive out of the aquifer) through the cells in mask between calendar days t0 and t1."""
        vol = 0.0
        recs = cbc.get_data(text=text, paknam2=paknam) if paknam else cbc.get_data(text=text)
        assert len(recs) == len(times)
        for n, r in enumerate(recs):
            a, b = day_end[n] - dts[n], day_end[n]
            if b <= t0 + 1e-9 or a >= t1 - 1e-9:
                continue
            assert a >= t0 - 1e-9 and b <= t1 + 1e-9, "time steps must not straddle the period limits"
            if r.dtype.names:                       # list record (boundary packages)
                q = np.zeros(ncpl); np.add.at(q, r["node"] - 1, r["q"])
            else:                                   # full array (storage)
                q = np.asarray(r, float).ravel()
            vol += -q[mask].sum() * dts[n]
        return vol

    allc = np.ones(ncpl, bool)
    out = {}
    out["ditch_outflow_2025_m3"] = volume("DRN", allc, 0.0, 365.0, "WEIR")
    out["fen_et_2027_m3"] = volume("EVTA", fen, 730.0, 1095.0)
    def depth_p1(year, month):                      # depth to water at P1 at the end of the last day of the month
        t = 365.0 * (year - 2025) + sum(DAYS[:month])
        n = int(np.argmin(np.abs(day_end - t))); assert abs(day_end[n] - t) < 1e-9
        return float(np.mean(land(*P1) - head[n, ip1]))
    out["p1_depth_31aug2026_m"] = depth_p1(2026, 8)
    out["p1_depth_31aug2027_m"] = depth_p1(2027, 8)
    out["_fen_seepage_2027_m3"] = volume("DRN", fen, 730.0, 1095.0, "SEEP")
    # ---- diagnostics
    out["_p1_depth_aug2025"] = depth_p1(2025, 8)
    out["_chd_2027_m3"] = volume("CHD", allc, 730.0, 1095.0)
    out["_rch_fen_2027_m3"] = -volume("RCHA", fen, 730.0, 1095.0)
    out["_sto_fen_2027_m3"] = volume("STO-SS", fen, 730.0, 1095.0) + (volume("STO-SY", fen, 730.0, 1095.0)
                                                                       if v.get("iconvert", 1) else 0.0)
    out["_fen_et_2025_m3"] = volume("EVTA", fen, 0.0, 365.0)
    out["_fen_seep_2025_m3"] = volume("DRN", fen, 0.0, 365.0, "SEEP")
    out["_valley_et_2027_m3"] = volume("EVTA", valley, 730.0, 1095.0)
    out["_head_above_top_max"] = float((head[1:] - top).max())
    out["_upland_min_depth"] = float((top - head[1:])[:, ~valley].min())
    out["_valley_notfen_depth_range"] = [float((top - head[1:])[:, valley & ~fen].min()), float((top - head[1:])[:, valley & ~fen].max())]
    out["_fen_depth_range"] = [float((top - head[1:])[:, fen & ~ditch].min()), float((top - head[1:])[:, fen & ~ditch].max())]
    out["_min_sat"] = float((head - BASE).min())
    out["_p1_series"] = [float(np.mean(land(*P1) - head[int(np.argmin(np.abs(day_end - d)))][ip1])) for d in np.cumsum([0] + DAYS * 3)[1:]]
    lst = (ws / "fen.lst").read_text()
    i = lst.rfind("VOLUME BUDGET FOR ENTIRE MODEL")
    out["_budget_tail"] = lst[i:i + 2600]
    pd_ = [float(x.split()[-1]) for x in lst.splitlines() if "PERCENT DISCREPANCY" in x]
    out["_max_pct_discrepancy"] = max(abs(np.array(pd_)))
    out["_mf6_s"] = rt
    out["_ncpl"] = ncpl
    return out


if __name__ == "__main__":
    t0 = time.time()
    a = solve()
    wall = time.time() - t0
    ans = {k: a[k] for k in KEYS}
    (REF / TID / "answer.json").write_text(json.dumps(ans, indent=1))
    print(json.dumps(ans, indent=1)); print("wall time s:", round(wall, 1))
    for k, val in a.items():
        if k.startswith("_") and k not in ("_budget_tail", "_p1_series"):
            print(k, val)
    print("p1 depth at month ends:", np.round(a["_p1_series"], 3))
    print(a["_budget_tail"])

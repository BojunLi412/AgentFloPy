"""HSS05 reference: levee under a flood wave, land-side relief wells (MAW flowing wells) that discharge through the
water mover (MVR) into a concrete collector channel (SFR), adaptive time stepping (ATS).  Model units: feet, hours.

    solve(variant=None, ws=None) -> dict of the four graded answers (plus extras under keys starting with '_').

`variant` (a dict of switches) changes one thing at a time for the trap, refinement and alternative runs:
    manning     'full' (default: LENGTH_CONVERSION 3.28081 + TIME_CONVERSION 3600) | 'time_only' | 'none'
    xsec        True (default: 4-point cross-section table with vertical walls) | False (plain RWID reach)
    stage       'linearend' (default) | 'linear' | 'step_start' | 'step_end' | 'step_mean'   (river stage in time)
    ats         True (default) | False (equal steps of length dtmax in each period)
    dtmax       (0.25, 2.0) hours for the two periods ; dt0, dtadj
    one_step_per_record   True: one period per hydrograph record, one time step each (linear stage)
    per_record  True: one period per hydrograph record, adaptive steps restarting in each (linear stage)
    screen_layers  (1, 2) default (1-based layers the screens are open to)
    river_layers   (1, 2) default
    volume      'weighted' (default) | 'unweighted'  (how the event volume is accumulated from the saved rates)
    refine      1 (default) | 3 : horizontal refinement factor (odd, so that cell centres are kept) ; vrefine 1 | 2
    fwrlen      smoothing length of the flowing-well conductance (default 0.05 ft)
    no_well_storage, ss, outer_maximum, drn_wells (wells as DRN cells instead of MAW) ...
    maw_specified_re   effective cell radius (ft) for hand-computed well conductances (CONDEQN SPECIFIED)
"""
from __future__ import annotations
import csv, sys, time
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import INPUTS, REF, MF6, scratch, run_mf6  # noqa: E402

TID = "HSS05"
INP = INPUTS / TID

# ---------------------------------------------------------------- the request, in numbers
LX, LY = 4000.0, 1500.0            # ft: across the valley (x, from the river bank), along the levee (y, northward)
DELR = DELC = 50.0                 # ft
NROW, NCOL = 30, 80
ELEV = [0.0, -10.0, -20.0, -30.0, -40.0, -50.0, -60.0, -70.0, -80.0]   # ft: top of the sand, then layer bottoms
KH_FT_D = [40.0, 40.0, 120.0, 120.0, 350.0, 350.0, 350.0, 350.0]        # ft/day
ANISO = 4.0                                  # Kh / Kv
SS = 2.0e-5                                  # 1/ft
# buried gravel channel: 600 <= y <= 800 ft, 0 <= x <= 1200 ft, elevation 0 to -40 ft (layers 1-4)
CH_Y, CH_X, CH_KH_FT_D, CH_LAYERS = (600.0, 800.0), (0.0, 1200.0), 250.0, (1, 2, 3, 4)
H0 = 8.0                           # ft: pre-flood river stage = initial head everywhere
RIVER_LAYERS = (1, 2, 3, 4)              # river bank: column 1, layers 1-4
WELL_RADIUS = 0.5                  # ft
LOSS_GPM_PER_FT = 250.0            # outlet/riser loss: 1 ft of head per 250 gpm
GPM = 60.0 / 7.48052               # ft3/h per gpm (1 ft3 = 7.48052 gal)
ACFT = 43560.0                     # ft3 per acre-ft
# collector channel: column 11 (x = 525 ft), rows 4-28, flows south, outfall at y = 100 ft
DITCH_COL, DITCH_ROWS = 11, (4, 28)
DITCH_W, DITCH_WALL, DITCH_N, DITCH_S, DITCH_INV_OUT, Y_OUT = 3.0, 4.0, 0.017, 0.0003, 7.00, 100.0
GAUGE_Y = 175.0                    # staff gauge (row 27)
HEAD_XY = (475.0, 825.0)           # capped well RW-4 (row 14, column 10), top sand layer
T_END, T_SPLIT = 240.0, 48.0       # h
DT0, DTMIN, DTMAX, DTADJ, DTFAIL = 0.05, 1.0e-4, (0.25, 2.0), 2.0, 5.0

KEYS = ["peak_head_rw4_ft", "peak_relief_flow_gpm", "peak_channel_stage_ft", "relief_volume_acre_ft"]
TOL = {"peak_head_rw4_ft": ["abs", 0.25], "peak_relief_flow_gpm": ["rel", 0.04],
       "peak_channel_stage_ft": ["abs", 0.04], "relief_volume_acre_ft": ["rel", 0.04]}


def read_inputs():
    with open(INP / "flood_hydrograph.csv") as f:
        hydro = [(float(r["time_h"]), float(r["river_stage_ft"])) for r in csv.DictReader(f)]
    with open(INP / "relief_wells.csv") as f:
        wells = [dict(r) for r in csv.DictReader(f)]
    for w in wells:
        for k in ("x_ft", "y_ft", "screen_top_elev_ft", "screen_bottom_elev_ft", "outlet_elev_ft"):
            w[k] = float(w[k])
    return hydro, wells


def stage_at(hydro, t):
    return float(np.interp(t, [h[0] for h in hydro], [h[1] for h in hydro]))


def solve(variant=None, ws=None) -> dict:
    v = dict(variant or {})
    hydro, wells = read_inputs()
    assert hydro[0] == (0.0, H0) and hydro[-1][0] == T_END and len(hydro) == 18
    assert len(wells) == 8 and sum(w["status"] == "in service" for w in wells) == 7
    rf, vrf = int(v.get("refine", 1)), int(v.get("vrefine", 1))
    nrow, ncol, dx = NROW * rf, NCOL * rf, DELR / rf
    assert abs(nrow * dx - LY) < 1e-6 and abs(ncol * dx - LX) < 1e-6
    elev = [ELEV[0]]
    lay_of = []                                    # original (1-based) layer of every model layer
    for k in range(len(KH_FT_D)):
        for s in range(vrf):
            elev.append(ELEV[k] + (ELEV[k + 1] - ELEV[k]) * (s + 1) / vrf)
            lay_of.append(k + 1)
    nlay = len(lay_of)
    xc = (np.arange(ncol) + 0.5) * dx
    yc = LY - (np.arange(nrow) + 0.5) * dx          # row 1 is the northern row
    col_of = lambda x: int(x // dx)
    row_of = lambda y: int((LY - y) // dx)

    kh = np.zeros((nlay, nrow, ncol))
    for kk in range(nlay):
        kh[kk] = KH_FT_D[lay_of[kk] - 1]
    in_ch = np.outer((yc > CH_Y[0]) & (yc < CH_Y[1]), (xc > CH_X[0]) & (xc < CH_X[1]))
    for kk in range(nlay):
        if lay_of[kk] in CH_LAYERS:
            kh[kk][in_ch] = CH_KH_FT_D
    if rf == 1 and vrf == 1:
        assert in_ch.sum() == 4 * 24               # rows 15-18, columns 1-24
        assert set(np.where(in_ch.any(axis=1))[0] + 1) == {15, 16, 17, 18}
    kh = kh / 24.0                                  # ft/h
    k33 = kh / ANISO
    ss = float(v.get("ss", SS))

    ws = Path(ws) if ws else scratch(TID, v.get("name", "ref"))
    sim = flopy.mf6.MFSimulation(sim_name="levee", sim_ws=str(ws), exe_name=str(MF6), verbosity_level=0)

    # ---- time: two periods, adaptive stepping (or equal steps) ; or one period per hydrograph record
    dtmax = tuple(v.get("dtmax", DTMAX))
    dt0, dtadj = float(v.get("dt0", DT0)), float(v.get("dtadj", DTADJ))
    stage_mode = v.get("stage", "linearend")
    use_ats = bool(v.get("ats", True))
    if v.get("one_step_per_record") or stage_mode.startswith("step") or v.get("per_record"):
        bounds = [h[0] for h in hydro]
    else:
        bounds = [0.0, T_SPLIT, T_END]
    perlen = np.diff(bounds)
    nper = len(perlen)
    dtm = [dtmax[0] if bounds[i + 1] <= T_SPLIT else dtmax[1] for i in range(nper)]
    if v.get("one_step_per_record"):
        pdata = [(float(p), 1, 1.0) for p in perlen]
        use_ats = False
    else:
        pdata = [(float(p), max(1, int(round(p / d))), 1.0) for p, d in zip(perlen, dtm)]
    ats = [(i, dt0, DTMIN, dtm[i], dtadj, DTFAIL) for i in range(nper)] if use_ats else None
    tdis = flopy.mf6.ModflowTdis(sim, time_units="hours", nper=nper, perioddata=pdata)
    if ats:
        flopy.mf6.ModflowUtlats(tdis, maxats=len(ats), perioddata=ats)
    flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_maximum=int(v.get("outer_maximum", 300)),
                         outer_dvclose=1e-6, inner_maximum=200, inner_dvclose=1e-7, rcloserecord=[1e-4, "strict"],
                         linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="levee", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, length_units="feet", nlay=nlay, nrow=nrow, ncol=ncol, delr=dx, delc=dx,
                            top=elev[0], botm=elev[1:])
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=kh, k33=k33, save_specific_discharge=False)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=ss, sy=0.0, transient={0: True})

    # ---- river bank: prescribed head in column 1 of the river layers
    rlay = tuple(v.get("river_layers", RIVER_LAYERS))
    jriv = [j for j in range(ncol) if xc[j] < DELR / 2 + 1e-6]      # column 1 (its centre x = 25 ft is the bank line)
    rcells = [(kk, i, j) for kk in range(nlay) if lay_of[kk] in rlay for i in range(nrow) for j in jriv]
    if rf == 1 and vrf == 1 and rlay == RIVER_LAYERS:
        assert len(rcells) == 120
    if stage_mode in ("linearend", "linear"):
        ts = {"filename": "river.ts", "time_series_namerecord": "stage", "interpolation_methodrecord": stage_mode,
              "timeseries": [(t, s) for t, s in hydro]}
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [(c, "stage") for c in rcells]}, timeseries=ts,
                                pname="river")
    else:                                           # piecewise constant per hydrograph record
        spd = {}
        for i in range(nper):
            a, b = hydro[i][1], hydro[i + 1][1]
            val = {"step_start": a, "step_end": b, "step_mean": 0.5 * (a + b)}[stage_mode]
            spd[i] = [(c, val) for c in rcells]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=spd, pname="river")

    # ---- collector channel (SFR): one reach per cell, column 11, rows 4-28, flowing south
    jd = col_of((DITCH_COL - 0.5) * DELR)
    rows = [i for i in range(nrow) if (DITCH_ROWS[0] - 1) * DELC < (LY - yc[i]) < DITCH_ROWS[1] * DELC]
    nreach = len(rows)
    if rf == 1:
        assert nreach == 25 and rows[0] == 3 and rows[-1] == 27 and jd == 10
    assert abs(nreach * dx - 1250.0) < 1e-6 and abs((yc[rows[-1]] - dx / 2) - Y_OUT) < 1e-6
    use_x = bool(v.get("xsec", True))
    pk, conn = [], []
    for r, i in enumerate(rows):
        rtp = DITCH_INV_OUT + DITCH_S * (yc[i] - Y_OUT)
        ncon = (1 if r > 0 else 0) + (1 if r < nreach - 1 else 0)
        pk.append((r, (0, i, jd), dx, DITCH_W, DITCH_S, rtp, 0.5, 0.0, DITCH_N, ncon, 1.0, 0))
        c = [r]
        if r > 0:
            c.append(r - 1)
        if r < nreach - 1:
            c.append(-(r + 1))
        conn.append(tuple(c))
    man = v.get("manning", "full")
    conv = {"full": dict(length_conversion=3.28081, time_conversion=3600.0),
            "time_only": dict(time_conversion=3600.0), "none": {}}[man]
    gauge_reach = [r for r, i in enumerate(rows) if abs(yc[i] - GAUGE_Y) < dx / 2 + 1e-9][-1]
    if rf == 1:
        assert rows[gauge_reach] == 26 and gauge_reach == 23      # row 27, reach 24 (1-based)
    sfr_obs = {"sfr_obs.csv": [("stage", "stage", (gauge_reach,)), ("depth", "depth", (gauge_reach,)),
                               ("qout", "ext-outflow", (nreach - 1,)), ("qds", "downstream-flow", (gauge_reach,))]}
    sfr = flopy.mf6.ModflowGwfsfr(gwf, mover=True, nreaches=nreach, packagedata=pk, connectiondata=conn,
                                  crosssections=[(r, "channel_xsec.txt") for r in range(nreach)] if use_x else None,
                                  perioddata={0: [(0, "inflow", 0.0)]}, observations=sfr_obs, pname="ditch",
                                  budget_filerecord="ditch.bud", **conv)
    if use_x:
        # rectangular section with vertical walls: x as a fraction of RWID, height above the invert
        tab = [(0.0, DITCH_WALL, 1.0), (0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (1.0, DITCH_WALL, 1.0)]
        flopy.mf6.ModflowUtlsfrtab(gwf, nrow=4, ncol=3, table=tab, filename="channel_xsec.txt", pname="xsec")

    # ---- relief wells (MAW flowing wells) and the mover
    act = [w for w in wells if w["status"] == "in service"]
    scr = tuple(v.get("screen_layers", (1, 2, 3, 4)))
    fwcond = LOSS_GPM_PER_FT * GPM                  # ft2/h
    fwrlen = float(v.get("fwrlen", 0.05))
    wcell = []
    for w in act:
        assert w["screen_top_elev_ft"] == ELEV[0] and w["screen_bottom_elev_ft"] == ELEV[4]
        wcell.append((row_of(w["y_ft"]), col_of(w["x_ft"])))
    if rf == 1:
        assert [c[0] + 1 for c in wcell] == [5, 8, 11, 17, 20, 23, 26] and all(c[1] == 9 for c in wcell)
    wlay = [kk for kk in range(nlay) if lay_of[kk] in scr]
    mvr_pd = []
    if v.get("drn_wells"):
        # trap variant: the wells as head-dependent outlets directly on the cells (no well-bore correction)
        drn = []
        for n, (i, j) in enumerate(wcell):
            tt = sum((elev[kk] - elev[kk + 1]) * kh[kk, i, j] for kk in wlay)
            for kk in wlay:
                drn.append(((kk, i, j), act[n]["outlet_elev_ft"], fwcond * (elev[kk] - elev[kk + 1]) * kh[kk, i, j] / tt))
        flopy.mf6.ModflowGwfdrn(gwf, stress_period_data={0: drn}, mover=True, pname="relief",
                                observations={"maw_obs.csv": [("q", "drn", (wlay[0], wcell[0][0], wcell[0][1]))]})
        rr = {i: r for r, i in enumerate(rows)}
        for n, (i, j) in enumerate(wcell):
            for m in range(len(wlay)):
                mvr_pd.append(("relief", n * len(wlay) + m, "ditch", rr[i], "factor", 1.0))
    else:
        mpk, mcn, mpd, mobs = [], [], [], []
        for n, (i, j) in enumerate(wcell):
            re_spec = v.get("maw_specified_re")              # alternative: conductances computed by hand (SPECIFIED)
            mpk.append((n, WELL_RADIUS, elev[wlay[-1] + 1], H0, "SPECIFIED" if re_spec else "THIEM", len(wlay), f"w{n + 1}"))
            for m, kk in enumerate(wlay):
                cw = 2 * np.pi * kh[kk, i, j] * (elev[kk] - elev[kk + 1]) / np.log(re_spec / WELL_RADIUS) if re_spec else 0.0
                mcn.append((n, m, (kk, i, j), elev[kk], elev[kk + 1], cw, 0.0))
            mpd.append((n, "flowing_well", act[n]["outlet_elev_ft"], fwcond, fwrlen))
            mobs += [(f"q{n + 1}", "fw-to-mvr", (n,)), (f"h{n + 1}", "head", (n,)), (f"fw{n + 1}", "fw-rate", (n,)),
                     (f"g{n + 1}", "maw", f"w{n + 1}")]
        flopy.mf6.ModflowGwfmaw(gwf, flowing_wells=True, mover=True, boundnames=True, nmawwells=len(wcell), packagedata=mpk,
                                connectiondata=mcn, perioddata={0: mpd}, observations={"maw_obs.csv": mobs},
                                no_well_storage=bool(v.get("no_well_storage", False)), pname="relief",
                                budget_filerecord="relief.bud")
        rr = {i: r for r, i in enumerate(rows)}
        for n, (i, j) in enumerate(wcell):
            mvr_pd.append(("relief", n, "ditch", rr[i], "factor", 1.0))
    flopy.mf6.ModflowGwfmvr(gwf, maxmvr=len(mvr_pd), maxpackages=2, packages=[("relief",), ("ditch",)],
                            perioddata={0: mvr_pd}, budget_filerecord="mvr.bud")

    # ---- output
    ih, jh = row_of(HEAD_XY[1]), col_of(HEAD_XY[0])
    if rf == 1:
        assert (ih + 1, jh + 1) == (14, 10)
    hobs = [("h_rw4", "head", (0, ih, jh)), ("h_toe", "head", (0, ih, col_of(425.0))),
            ("h_far", "head", (0, ih, ncol - 1)), ("h_riv", "head", (0, ih, 0))]
    flopy.mf6.ModflowUtlobs(gwf, continuous={"head_obs.csv": hobs}, digits=12, pname="hobs")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="levee.hds", saverecord=[("HEAD", "ALL" if v.get("save_all_heads") else "LAST")],
                           printrecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    wall = run_mf6(ws)

    # ---- answers
    H = np.genfromtxt(ws / "head_obs.csv", delimiter=",", names=True)
    S = np.genfromtxt(ws / "sfr_obs.csv", delimiter=",", names=True)
    t = H["time"]
    dt = np.diff(np.concatenate([[0.0], t]))
    assert abs(t[-1] - T_END) < 1e-6
    if v.get("drn_wells"):
        qtot = -S["QOUT"]                           # ft3/h (lined channel: outflow = sum of the well flows)
    else:
        M = np.genfromtxt(ws / "maw_obs.csv", delimiter=",", names=True)
        qtot = -sum(M[f"Q{n + 1}"] for n in range(len(wcell)))
    vol = float(np.sum(qtot * dt)) if v.get("volume", "weighted") == "weighted" else float(np.mean(qtot) * T_END)
    ans = {"peak_head_rw4_ft": float(H["H_RW4"].max()),
           "peak_relief_flow_gpm": float(qtot.max() / GPM),
           "peak_channel_stage_ft": float(S["STAGE"].max()),
           "relief_volume_acre_ft": vol / ACFT,
           "_nstep": int(len(t)), "_wall_s": wall, "_t_peak_head_h": float(t[np.argmax(H["H_RW4"])]),
           "_t_peak_flow_h": float(t[np.argmax(qtot)]), "_peak_depth_ft": float(S["DEPTH"].max()),
           "_peak_qout_gpm": float((-S["QOUT"]).max() / GPM), "_vol_out_acft": float(np.sum(-S["QOUT"] * dt) / ACFT),
           "_h_toe_peak": float(H["H_TOE"].max()), "_h_far_peak": float(H["H_FAR"].max()),
           "_h_far_end": float(H["H_FAR"][-1]), "_dt_min": float(dt.min()), "_dt_max": float(dt.max()),
           "_ws": str(ws)}
    if not v.get("drn_wells"):
        ans["_q_wells_peak_gpm"] = [float((-M[f"Q{n + 1}"]).max() / GPM) for n in range(len(wcell))]
        ans["_hwell_peak"] = [float(M[f"H{n + 1}"].max()) for n in range(len(wcell))]
        ans["_fwrate_obs_peak"] = float(max((-M[f"FW{n + 1}"]).max() for n in range(len(wcell))))
        ans["_maw_gwf_peak_gpm"] = float((sum(M[f"G{n + 1}"] for n in range(len(wcell)))).max() / GPM)
    return ans


if __name__ == "__main__":
    import json
    t0 = time.time()
    a = solve()
    wall = time.time() - t0
    out = {k: a[k] for k in KEYS}
    (REF / TID / "answer.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(a, indent=1))
    print(f"wall time of the whole reference workflow: {wall:.1f} s")

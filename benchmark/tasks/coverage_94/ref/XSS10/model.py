"""XSS10 reference: dam foundation with a grout curtain installed panel by panel (TVK) in a refined child model
that is joined to the owner's valley model by a GWF-GWF exchange with ghost-node correction; flood on the reservoir
with adaptive time stepping (ATS).  Units of the delivered model: metres and seconds.

    solve(variant=None, ws=None) -> dict with the five graded answers (one of them None) plus extras ('_...').

The valley model is loaded from tasks/coverage_94/inputs/XSS10/model/ (as a solver has to do) and everything the request does
not repeat is taken from it.  `variant` switches (one thing at a time for traps, refinement and alternatives):
    tvk        'iso' (default: K = Kg, K22 = 1, K33 = 1 as ratios, because NPF has K22OVERK / K33OVERK)
               | 'k_only' | 'absolute' (K22 = K33 = Kg written as absolute values) | 'k_k22' (K33 left alone)
               | 'abs_arrays' (NPF rewritten with absolute K22 / K33 arrays and absolute TVK values: same physics)
    overlap    True: the parent cells beneath the child are left active ; exg_angle0, exg_ihc1: wrong exchange columns
    gnc        False: exchange without ghost-node correction
    tvk_period_days   n: stress periods of n days during the works; a panel becomes effective at the first period
               start on or after its completion day
    flood_dtmax_s     maximum step in the flood period (default 1800) ; dtmax_scale: scales every maximum step, dt0_s
    ats        False: equal steps of the maximum length instead of adaptive stepping
    time_as_days      True: all times fed to the model in days / as given, although the model's time unit is seconds
    lugeon     conversion (default 1.3e-7 m/s per Lugeon)
    row_from_south    True: child rows counted from the southern edge when placing curtain, drains and piezometers
    parent_layers_for_panels  True: panel depth taken with the parent's layer numbers in the child
    steady     True: storage left as delivered (STEADY-STATE in every period)
    work_days  other period boundaries before the flood (days) ; ts_method 'linear' ; ims {...}
    ncpp, ncppl       refinement of the child (default 3 and (2, 2, 2)) ; all_panels_from_start ; no_curtain
    steady_only       'none' | 'full': one steady-state run without / with the complete curtain (reservoir 300 m)
"""
from __future__ import annotations
import csv, sys, time, warnings
from pathlib import Path
import numpy as np
import flopy
from flopy.utils.lgrutil import Lgr

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import INPUTS, REF, MF6, scratch, run_mf6  # noqa: E402

warnings.filterwarnings("ignore")
TID = "XSS10"
INP = INPUTS / TID

# ---------------------------------------------------------------- the request, in numbers
DAY = 86400.0
LU = 1.3e-7                        # m/s per Lugeon (stated in the request)
CH_ROWS, CH_COLS, CH_LAYS = (15, 22), (9, 32), (1, 3)   # parent rows, columns, layers replaced by the child (1-based)
NCPP, NCPPL = 3, (2, 2, 2)         # 3 x 3 child cells per parent cell; every parent layer split in two
N_CURTAIN = (5236.0, 5240.0)       # the curtain is the 4 m of rock between these northings
N_DRAIN, E_DRAIN, Z_DRAIN = 5226.0, (2108.0, 2372.0), (270.0, 258.0)   # drain line: northing, east range, depth range
DRAIN_LEVEL, DRAIN_COND = 271.0, 2.0e-6                 # m ; m2/s per child cell
PZ_A, PZ_B = (2222.0, 5234.0), (2258.0, 5214.0)         # (E, N), both at the foundation contact (top child layer)
TARGET_A = 280.0                   # m: design criterion for PZ-A
WORK_DAYS = [0, 5, 10, 15, 20, 26, 31, 36, 43, 45, 50, 52]   # period boundaries before the flood (days)
FLOOD, T_END = (52.0, 56.0), 60.0
DT0, DTMIN, DTADJ, DTFAIL = 600.0, 1.0, 2.0, 5.0
DTMAX_WORKS, DTMAX_FLOOD, DTMAX_AFTER = 86400.0, 1800.0, 21600.0

KEYS = ["pza_head_before_m", "pza_head_day45_m", "gallery_inflow_day50_L_per_min", "pzb_peak_flood_m",
        "day_pza_below_280_m"]
TOL = {"pza_head_before_m": ["abs", 0.10], "pza_head_day45_m": ["abs", 0.10],
       "gallery_inflow_day50_L_per_min": ["rel", 0.02], "pzb_peak_flood_m": ["abs", 0.10],
       "day_pza_below_280_m": ["abs", 1.0]}


def read_inputs():
    with open(INP / "grouting_schedule.csv") as f:
        panels = [dict(r) for r in csv.DictReader(f)]
    for p in panels:
        for k in ("east_from_m", "east_to_m", "top_elev_m", "bottom_elev_m", "completion_day", "residual_lugeon"):
            p[k] = float(p[k])
    with open(INP / "reservoir_levels.csv") as f:
        levels = [(float(r["day"]), float(r["level_m"])) for r in csv.DictReader(f)]
    return panels, levels


def load_parent():
    sim0 = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), verbosity_level=0)
    g = sim0.get_model("valley")
    d = g.dis
    P = dict(nlay=d.nlay.get_data(), nrow=d.nrow.get_data(), ncol=d.ncol.get_data(), delr=d.delr.array, delc=d.delc.array,
             top=d.top.array, botm=d.botm.array, idomain=d.idomain.array, xo=d.xorigin.get_data(), yo=d.yorigin.get_data(),
             k=g.npf.k.array, k22=g.npf.k22.array, k33=g.npf.k33.array,
             k22overk=bool(g.npf.k22overk.get_data()), k33overk=bool(g.npf.k33overk.get_data()),
             icelltype=g.npf.icelltype.array, ss=g.sto.ss.array, strt=g.ic.strt.array,
             res=g.get_package("reservoir").stress_period_data.get_data()[0],
             tw=g.get_package("tailwater").stress_period_data.get_data()[0],
             ghb=g.get_package("abutments").stress_period_data.get_data()[0],
             time_units=sim0.tdis.time_units.get_data())
    assert P["time_units"].lower() == "seconds" and P["k22overk"] and P["k33overk"]
    assert (P["nlay"], P["nrow"], P["ncol"]) == (4, 36, 40) and (P["xo"], P["yo"]) == (2000.0, 5000.0)
    return P


def solve(variant=None, ws=None) -> dict:
    v = dict(variant or {})
    panels, levels = read_inputs()
    assert len(panels) == 8 and sorted(p["completion_day"] for p in panels) == [5, 10, 15, 20, 26, 31, 36, 43]
    P = load_parent()
    ncpp, ncppl = int(v.get("ncpp", NCPP)), tuple(v.get("ncppl", NCPPL))
    nlp, nrp, ncp = P["nlay"], P["nrow"], P["ncol"]

    # ---- child grid (flopy Lgr): parent rows 15-22, columns 9-32, layers 1-3
    mask = np.ones((nlp, nrp, ncp), dtype=int)
    mask[CH_LAYS[0] - 1:CH_LAYS[1], CH_ROWS[0] - 1:CH_ROWS[1], CH_COLS[0] - 1:CH_COLS[1]] = 0
    assert (P["idomain"][mask == 0] == 1).all()                    # the child block is fully active rock
    ring = np.zeros_like(mask)
    ring[:, CH_ROWS[0] - 2:CH_ROWS[1] + 1, CH_COLS[0] - 2:CH_COLS[1] + 1] = 1
    assert (P["idomain"][(ring == 1)] == 1).all()                  # ... and surrounded by active parent cells
    lgr = Lgr(nlp, nrp, ncp, P["delr"], P["delc"], P["top"], P["botm"], mask, ncpp=ncpp,
              ncppl=list(ncppl) + [0], xllp=P["xo"], yllp=P["yo"])
    nlc, nrc, ncc = lgr.get_shape()
    dxc = float(P["delr"][0]) / ncpp
    topc, botc = lgr.get_top_botm()
    if ncpp == 3 and ncppl == (2, 2, 2):
        assert (nlc, nrc, ncc) == (6, 24, 72) and abs(dxc - 4.0) < 1e-12
        assert np.allclose(botc[:, 0, 0], [264.0, 258.0, 249.0, 240.0, 228.0, 216.0])
        assert (lgr.xll, lgr.yll) == (2096.0, 5168.0)
    # every child cell takes the properties of the parent cell it lies in
    kc_of = [k for k in range(CH_LAYS[0] - 1, CH_LAYS[1]) for _ in range(ncppl[k])]
    rep = lambda a: np.array([np.repeat(np.repeat(a[kp, CH_ROWS[0] - 1:CH_ROWS[1], CH_COLS[0] - 1:CH_COLS[1]], ncpp, 0),
                                        ncpp, 1) for kp in kc_of])
    kc, k22c, k33c, ssc = rep(P["k"]), rep(P["k22"]), rep(P["k33"]), rep(P["ss"])
    xll, yll = lgr.xll, lgr.yll
    ytop = yll + nrc * dxc
    south = bool(v.get("row_from_south", False))
    col_of = lambda e: int((e - xll) // dxc)
    row_of = (lambda n: int((n - yll) // dxc)) if south else (lambda n: int((ytop - n) // dxc))
    zmid = 0.5 * (np.concatenate([[topc[0, 0]], botc[:-1, 0, 0]]) + botc[:, 0, 0])
    ztop_l = np.concatenate([[topc[0, 0]], botc[:-1, 0, 0]])
    xcc = xll + (np.arange(ncc) + 0.5) * dxc

    # ---- time
    steady_only = v.get("steady_only")
    tscale = 1.0 if v.get("time_as_days") else DAY               # trap: days used as if they were seconds
    if steady_only:
        days = [0.0]
    else:
        wd = list(v.get("work_days", WORK_DAYS))
        if v.get("tvk_period_days"):
            n = float(v["tvk_period_days"])
            wd = sorted(set(list(np.arange(0.0, 52.0, n)) + [52.0]))
        days = [float(d) for d in wd] + [FLOOD[1], T_END]
    t0 = 1.0 * tscale                                             # the steady period: "day -1 to day 0"
    perlen = [t0] + [(b - a) * tscale for a, b in zip(days[:-1], days[1:])]
    nper = len(perlen)
    sc = float(v.get("dtmax_scale", 1.0))
    dt0 = float(v.get("dt0_s", DT0))
    dtmax = []
    for a, b in zip(days[:-1], days[1:]):
        dtmax.append((float(v.get("flood_dtmax_s", DTMAX_FLOOD)) if (a >= FLOOD[0] and b <= FLOOD[1]) else
                      DTMAX_WORKS if b <= FLOOD[0] else DTMAX_AFTER) * sc)
    use_ats = bool(v.get("ats", True))
    pdata = [(perlen[0], 1, 1.0)] + [(pl, max(1, int(round(pl / dm))), 1.0) for pl, dm in zip(perlen[1:], dtmax)]
    ws = Path(ws) if ws else scratch(TID, v.get("name", "ref"))
    sim = flopy.mf6.MFSimulation(sim_name="dam", sim_ws=str(ws), exe_name=str(MF6), verbosity_level=0)
    tdis = flopy.mf6.ModflowTdis(sim, time_units="seconds", nper=nper, perioddata=pdata)
    if use_ats and nper > 1:
        flopy.mf6.ModflowUtlats(tdis, maxats=nper - 1, perioddata=[(i + 1, min(dt0, dtmax[i]), DTMIN, dtmax[i], DTADJ, DTFAIL)
                                                                  for i in range(nper - 1)])
    imskw = dict(complexity="MODERATE", outer_dvclose=1e-6, outer_maximum=200, inner_maximum=300, inner_dvclose=1e-7,
                 rcloserecord=[1e-8, "strict"], linear_acceleration="bicgstab")       # as in the delivered model
    imskw.update(v.get("ims", {}))
    ims = flopy.mf6.ModflowIms(sim, **imskw)
    transient = None if (v.get("steady") or steady_only) else {1: True}

    # ---- parent (the delivered model with the child block switched off and the reservoir level as a time series)
    gp = flopy.mf6.ModflowGwf(sim, modelname="valley", save_flows=True)
    idom_p = P["idomain"].copy()
    if not v.get("overlap"):
        idom_p = idom_p * mask
    flopy.mf6.ModflowGwfdis(gp, length_units="meters", nlay=nlp, nrow=nrp, ncol=ncp, delr=P["delr"], delc=P["delc"],
                            top=P["top"], botm=P["botm"], idomain=idom_p, xorigin=P["xo"], yorigin=P["yo"])
    flopy.mf6.ModflowGwfic(gp, strt=P["strt"])
    flopy.mf6.ModflowGwfnpf(gp, icelltype=P["icelltype"], k=P["k"], k22overk=True, k33overk=True, k22=P["k22"], k33=P["k33"])
    flopy.mf6.ModflowGwfsto(gp, iconvert=0, ss=P["ss"], sy=0.0, steady_state={0: True}, transient=transient)
    in_child = lambda c: mask[c] == 0
    res = [tuple(r["cellid"]) for r in P["res"]]
    tw = [(tuple(r["cellid"]), float(r["head"])) for r in P["tw"]]
    assert len(res) == 396 and len(tw) == 168 and not any(in_child(c) for c in res) and not any(in_child(c) for c, _ in tw)
    assert all(abs(float(r["head"]) - 300.0) < 1e-9 for r in P["res"])
    ts = {"filename": "reservoir.ts", "time_series_namerecord": "level", "interpolation_methodrecord": v.get("ts_method", "linearend"),
          "timeseries": [(0.0, levels[0][1])] + [(t0 + d * tscale, l) for d, l in levels]}
    flopy.mf6.ModflowGwfchd(gp, stress_period_data={0: [(c, "level") for c in res]}, timeseries=ts, pname="reservoir")
    flopy.mf6.ModflowGwfchd(gp, stress_period_data={0: tw}, pname="tailwater")
    flopy.mf6.ModflowGwfghb(gp, stress_period_data={0: [(tuple(r["cellid"]), float(r["bhead"]), float(r["cond"]))
                                                        for r in P["ghb"]]}, pname="abutments")
    hsave = [("HEAD", "ALL" if v.get("save_all_heads") else "LAST")]
    flopy.mf6.ModflowGwfoc(gp, head_filerecord="valley.hds", saverecord=hsave, printrecord=[("BUDGET", "LAST")])

    # ---- child
    gc = flopy.mf6.ModflowGwf(sim, modelname="dam", save_flows=True)
    flopy.mf6.ModflowGwfdis(gc, length_units="meters", nlay=nlc, nrow=nrc, ncol=ncc, delr=dxc, delc=dxc, top=topc,
                            botm=botc, idomain=lgr.get_idomain(), xorigin=xll, yorigin=yll)
    flopy.mf6.ModflowGwfic(gc, strt=285.0)
    abs_arrays = v.get("tvk", "iso") == "abs_arrays"
    if abs_arrays:
        npf = flopy.mf6.ModflowGwfnpf(gc, icelltype=0, k=kc, k22=k22c * kc, k33=k33c * kc)
    else:
        npf = flopy.mf6.ModflowGwfnpf(gc, icelltype=0, k=kc, k22overk=True, k33overk=True, k22=k22c, k33=k33c)
    flopy.mf6.ModflowGwfsto(gc, iconvert=0, ss=ssc, sy=0.0, steady_state={0: True}, transient=transient)

    # curtain panels (TVK): the row of child cells between N 5236 and 5240
    lu = float(v.get("lugeon", LU))
    irow_c = row_of(0.5 * (N_CURTAIN[0] + N_CURTAIN[1]))
    if ncpp == 3 and not south:
        assert irow_c == 6                                        # child row 7
    nrow_c = max(1, int(round((N_CURTAIN[1] - N_CURTAIN[0]) / dxc)))
    rows_c = [row_of(N_CURTAIN[1] - (i + 0.5) * dxc) for i in range(nrow_c)]
    tvk_mode = v.get("tvk", "iso")
    per_start_day = {i + 1: days[i] for i in range(len(days) - 1)}   # transient period index -> start day
    tvk = {}
    ncell_total = 0
    for p in panels:
        cols = [j for j in range(ncc) if p["east_from_m"] < xcc[j] < p["east_to_m"]]
        if v.get("parent_layers_for_panels"):
            # trap: depth converted with the parent's layer numbers and used as child layer numbers
            pb = np.concatenate([[P["top"][0, 0]], P["botm"][:, 0, 0]])
            pz = 0.5 * (pb[:-1] + pb[1:])
            lays = [k for k in range(len(pz)) if p["bottom_elev_m"] < pz[k] < p["top_elev_m"] and k < nlc]
        else:
            lays = [k for k in range(nlc) if p["bottom_elev_m"] < zmid[k] < p["top_elev_m"]]
        if ncpp == 3 and ncppl == (2, 2, 2) and not v.get("parent_layers_for_panels"):
            assert len(cols) == 9 and len(lays) == {240.0: 4, 228.0: 5, 216.0: 6}[p["bottom_elev_m"]]
        kg = p["residual_lugeon"] * lu
        if v.get("no_curtain") or steady_only == "none":
            continue
        if steady_only == "full" or v.get("all_panels_from_start"):
            iper = 0
        else:
            cand = [i for i, d in per_start_day.items() if d >= p["completion_day"] - 1e-9]
            iper = min(cand)
        for r in rows_c:
            for k in lays:
                for j in cols:
                    c = (k, r, j)
                    ncell_total += 1
                    rec = [(c, "K", kg)]
                    if tvk_mode == "iso":
                        rec += [(c, "K22", 1.0), (c, "K33", 1.0)]           # ratios (K22OVERK / K33OVERK)
                    elif tvk_mode in ("absolute", "abs_arrays"):
                        rec += [(c, "K22", kg), (c, "K33", kg)]
                    elif tvk_mode == "k_k22":
                        rec += [(c, "K22", 1.0)]
                    tvk.setdefault(iper, []).extend(rec)
    if ncpp == 3 and ncppl == (2, 2, 2) and tvk and not v.get("parent_layers_for_panels"):
        assert ncell_total == 9 * (4 + 6 + 6 + 5 + 5 + 6 + 4 + 6)       # 378 curtain cells
    if tvk:
        flopy.mf6.ModflowUtltvk(npf, perioddata=tvk)

    # gallery drains
    ir_d = row_of(N_DRAIN)
    cols_d = [j for j in range(ncc) if E_DRAIN[0] < xcc[j] < E_DRAIN[1]]
    lays_d = [k for k in range(nlc) if Z_DRAIN[1] < zmid[k] < Z_DRAIN[0]]
    cond = DRAIN_COND * (4.0 / dxc) ** -1 * (2.0 / len(lays_d))   # same conductance per metre of drain line and depth
    if ncpp == 3 and ncppl == (2, 2, 2):
        assert len(cols_d) == 66 and len(lays_d) == 2 and abs(cond - DRAIN_COND) < 1e-18 and (south or ir_d == 9)
    drn = [((k, ir_d, j), DRAIN_LEVEL, cond, "gallery") for k in lays_d for j in cols_d]
    flopy.mf6.ModflowGwfdrn(gc, boundnames=True, stress_period_data={0: drn}, pname="gallery",
                            observations={"gallery.csv": [("q", "drn", "gallery")]})
    ca, cb = (0, row_of(PZ_A[1]), col_of(PZ_A[0])), (0, row_of(PZ_B[1]), col_of(PZ_B[0]))
    if ncpp == 3 and not south:
        assert (ca[1] + 1, ca[2] + 1) == (8, 32) and (cb[1] + 1, cb[2] + 1) == (13, 41)
    flopy.mf6.ModflowUtlobs(gc, continuous={"pz.csv": [("pza", "head", ca), ("pzb", "head", cb)]}, digits=12)
    flopy.mf6.ModflowGwfoc(gc, head_filerecord="dam.hds", saverecord=hsave, printrecord=[("BUDGET", "LAST")])

    # ---- exchange with ghost nodes
    exg = lgr.get_exchange_data(angldegx=True, cdist=False)
    assert len(exg) == 2 * (nrc + ncc) * nlc + nrc * ncc              # four sides in every child layer + the base
    if v.get("exg_angle0"):                                           # trap: the ANGLDEGX column filled with zeros
        exg = [e[:6] + [0.0] for e in exg]
    if v.get("exg_ihc1"):                                             # trap: every horizontal connection as IHC = 1
        exg = [e[:2] + [1 if e[2] == 2 else e[2]] + e[3:] for e in exg]
    use_gnc = bool(v.get("gnc", True))
    ex = flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="valley", exgmnameb="dam", nexg=len(exg),
                                 auxiliary=["ANGLDEGX"], exchangedata=exg, print_flows=False, filename="valley_dam.gwfgwf")
    if use_gnc:
        flopy.mf6.ModflowGwfgnc(ex, filename="valley_dam.gnc", **lgr.get_gnc_data())
    sim.register_ims_package(ims, ["valley", "dam"])
    sim.write_simulation(silent=True)
    wall = run_mf6(ws)

    # ---- answers
    H = np.genfromtxt(ws / "pz.csv", delimiter=",", names=True)
    G = np.genfromtxt(ws / "gallery.csv", delimiter=",", names=True)
    t = np.atleast_1d(H["time"])
    day = (t - t0) / tscale
    ha, hb, q = np.atleast_1d(H["PZA"]), np.atleast_1d(H["PZB"]), -np.atleast_1d(G["Q"]) * 60000.0   # L/min
    ans = {"_wall_s": wall, "_nstep": int(len(t)), "_ws": str(ws), "_pza": float(ha[-1]), "_pzb": float(hb[-1]),
           "_gallery_L_per_min": float(q[-1])}
    if steady_only:
        return ans
    at = lambda d, y: float(np.interp(d, day, y))
    below = np.where((ha < TARGET_A) & (day > 0) & (day <= FLOOD[0] + 1e-9))[0]
    if ha[0] < TARGET_A:
        d_cross = 0.0                                             # already below before the works start
    elif len(below):
        i = below[0]
        d_cross = float(day[i - 1] + (ha[i - 1] - TARGET_A) / (ha[i - 1] - ha[i]) * (day[i] - day[i - 1]))
    else:
        d_cross = None
    fl = day >= FLOOD[0] - 1e-9
    ans.update({"pza_head_before_m": float(ha[0]), "pza_head_day45_m": at(45.0, ha),
                "gallery_inflow_day50_L_per_min": at(50.0, q), "pzb_peak_flood_m": float(hb[fl].max()),
                "day_pza_below_280_m": d_cross,
                "_pza_min_to_day52": float(ha[day <= FLOOD[0] + 1e-9].min()), "_pza_day52": at(52.0, ha),
                "_pzb_before": float(hb[0]), "_pzb_day50": at(50.0, hb), "_pzb_day52": at(52.0, hb),
                "_day_pzb_peak": float(day[fl][np.argmax(hb[fl])]), "_gallery_before": float(q[0]),
                "_gallery_day40": at(40.0, q), "_pza_day40": at(40.0, ha), "_pza_day44": at(44.0, ha), "_pza_day47": at(47.0, ha), "_gallery_peak_flood": float(q[fl].max()), "_pza_peak_flood": float(ha[fl].max()),
                "_pza_series": [(float(d), float(h)) for d, h in zip(day, ha) if abs(d - round(d)) < 1e-6 and d <= 52]})
    return ans


if __name__ == "__main__":
    import json
    t0_ = time.time()
    a = solve()
    wall = time.time() - t0_
    (REF / TID / "answer.json").write_text(json.dumps({k: a[k] for k in KEYS}, indent=1))
    print(json.dumps(a, indent=1))
    print(f"wall time of the whole reference workflow: {wall:.1f} s")

"""XPS01 reference: wellhead-protection particle tracking with PRT driven by archived GWF output (FMI).

Run:  PYTHONNOUSERSITE=1 <flopy python> model.py      -> writes answer.json next to this file.

The function run_case(ws, **opts) is reused by verify.py and traps/*/run.py.  Options (defaults = reference):
  rch_face   'top' (IFLOWFACE=-1 on RCH) | None (MF6 default: distributed) | 'IFACE6' (MODPATH-style aux name)
  riv_face   'top' (IFLOWFACE=-1 on RIV) | None
  weak_stop  True (STOP_AT_WEAK_SINK) | False
  release    'times' (single RELEASETIMES entry) | 'period_first' (PERIOD 2 FIRST -> fills forward)
  ultimate   True (track beyond the record) | False (stop at end of record = MF6 default)
  final      'steady' (append a steady period with 2024-average rates) | 'extend_last' (EXTEND_TRACKING only,
             so the last transient month's flows are extended)
  tt_origin  'trelease' | 't'  (travel time = t - trelease, or naive t)
  nstp       time steps per monthly stress period
  refine     1 (50-m grid) | 2 (25-m grid)
  coupling   'fmi' (separate PRT simulation) | 'exchange' (GWF-PRT exchange, same simulation)
"""
import json
import os
import shutil
import sys

import numpy as np
import pandas as pd
import flopy

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, "..", "..", "inputs", "XPS01")
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

GPM = 0.003785411784 * 1440.0          # m3/d per US gpm
RCH = 10.0 * 0.0254 / 365.25           # 10 in/yr -> m/d
LX, LY = 3000.0, 2000.0
TOP_W, TOP_E = 104.0, 96.0
BOT = [80.0, 75.0, 55.0]
KH = [25.0, 0.2, 15.0]
KV = [2.5, 0.01, 1.5]
SY1 = 0.18
SS = [2e-5, 1e-4, 5e-6]
POR = [0.25, 0.10, 0.20]
GHB_H, GHB_C_PER_M = 99.0, {0: 0.9, 2: 0.6}   # conductance per metre of boundary length (m2/d per m)
RIV_X0, RIV_X1 = 2600.0, 2650.0
RIV_STAGE, RIV_RBOT, RIV_C_PER_M = 91.6, 90.0, 12.0   # m2/d per metre of river length
CHD_E = 91.0
ACRE = 4046.8564224


def load_inputs():
    pr = pd.read_csv(os.path.join(INP, "pumping_record.csv"))
    wells = pd.read_csv(os.path.join(INP, "wells.csv"))
    with open(os.path.join(INP, "source_area.geojson")) as f:
        gj = json.load(f)
    poly = np.array(gj["features"][0]["geometry"]["coordinates"][0])
    return pr, wells, poly


def point_in_poly(x, y, poly):
    from matplotlib.path import Path
    return Path(poly).contains_points(np.column_stack([x, y]))


def grid(refine):
    d = 50.0 / refine
    ncol, nrow = int(LX / d), int(LY / d)
    xc = (np.arange(ncol) + 0.5) * d
    yc = LY - (np.arange(nrow) + 0.5) * d
    top = np.tile(TOP_W + (TOP_E - TOP_W) * xc / LX, (nrow, 1))
    return d, nrow, ncol, xc, yc, top


def cell_of(x, y, d, nrow):
    return int((LY - y) // d), int(x // d)


def tdis_records(pr, nstp, ultimate):
    months = pd.to_datetime(pr["month"] + "-01")
    ends = months + pd.offsets.MonthBegin(1)
    days = (ends - months).dt.days.values.astype(float)
    rec = [(365.25, 1, 1.0)] + [(float(dd), nstp, 1.0) for dd in days]
    if ultimate:
        rec.append((1.0, 1, 1.0))
    return rec, days


def build_gwf(sim, pr, wells, opts):
    refine = opts["refine"]
    d, nrow, ncol, xc, yc, top = grid(refine)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, pname="ims", filename="gwf.ims", complexity="moderate",
                               outer_dvclose=1e-6, inner_dvclose=1e-8, outer_maximum=200)
    sim.register_solution_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=BOT,
                            length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=KH, k33=KV, save_specific_discharge=True,
                            save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=97.0)
    nper = len(sim.tdis.perioddata.array)
    steady = {0: True}
    trans = {1: True}
    appended = opts["ultimate"] and opts["final"] == "steady"
    if appended:
        steady[nper - 1] = True
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0], sy=[SY1, 0.0, 0.0], ss=SS, steady_state=steady,
                            transient=trans)
    # west GHB (layers 1 and 3)
    ghb = []
    for i in range(nrow):
        for k in (0, 2):
            ghb.append([(k, i, 0), GHB_H, GHB_C_PER_M[k] * d])
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, pname="GHB-W")
    # east CHD (all layers)
    chd = [[(k, i, ncol - 1), CHD_E] for k in range(3) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD-E")
    # river
    rivcols = [j for j in range(ncol) if RIV_X0 <= xc[j] <= RIV_X1]
    riv_face = opts["riv_face"]
    rivrec = []
    for i in range(nrow):
        for j in rivcols:
            # conductance per cell = conductance per metre of river length x cell length along the river,
            # shared equally among the cells spanning the river width
            r = [(0, i, j), RIV_STAGE, RIV_C_PER_M * d / len(rivcols), RIV_RBOT]
            if riv_face == "top":
                r.append(-1)
            rivrec.append(r)
    kw = dict(auxiliary=["IFLOWFACE"]) if riv_face == "top" else {}
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=rivrec, pname="RIV", **kw)
    # recharge (all layer-1 cells except river cells)
    rch_face = opts["rch_face"]
    rch = []
    for i in range(nrow):
        for j in range(ncol):
            if j in rivcols:
                continue
            r = [(0, i, j), RCH]
            if rch_face == "top":
                r.append(-1)
            elif rch_face == "IFACE6":
                r.append(6)
            rch.append(r)
    kw = {}
    if rch_face == "top":
        kw = dict(auxiliary=["IFLOWFACE"])
    elif rch_face == "IFACE6":
        kw = dict(auxiliary=["IFACE"])
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch, pname="RCH", **kw)
    # wells
    wcell = {}
    for _, w in wells.iterrows():
        i, j = cell_of(w.x_m, w.y_m, d, nrow)
        k = 2 if w.well == "PW-1" else 0
        wcell[w.well] = (k, i, j)
    spd = {0: [[wcell["PW-1"], -wells.set_index("well").loc["PW-1", "pumping_2014_avg_gpm"] * GPM],
               [wcell["PW-2"], -wells.set_index("well").loc["PW-2", "pumping_2014_avg_gpm"] * GPM]]}
    for p in range(len(pr)):
        spd[p + 1] = [[wcell["PW-1"], -pr.PW1_gpm.iloc[p] * GPM], [wcell["PW-2"], -pr.PW2_gpm.iloc[p] * GPM]]
    if appended:
        last = pr.iloc[-12:]
        spd[nper - 1] = [[wcell["PW-1"], -last.PW1_gpm.mean() * GPM], [wcell["PW-2"], -last.PW2_gpm.mean() * GPM]]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=spd, pname="WEL")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
                           printrecord=[("BUDGET", "LAST")])
    return gwf, wcell, rivcols


def build_prt(sim, opts, rel_xy, t_release, nper, gwf_ws_rel=None):
    refine = opts["refine"]
    d, nrow, ncol, xc, yc, top = grid(refine)
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdis(prt, nlay=3, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=BOT)
    flopy.mf6.ModflowPrtmip(prt, porosity=POR)
    pdat = []
    for n, (x, y) in enumerate(rel_xy):
        i, j = cell_of(x, y, d, nrow)
        pdat.append([n, (0, i, j), x, y, 1.0])
    kw = dict(local_z=True, stop_at_weak_sink=opts["weak_stop"], extend_tracking=opts["ultimate"],
              exit_solve_tolerance=1e-5)
    if opts["release"] == "times":
        kw.update(nreleasetimes=1, releasetimes=[[t_release]])
    elif opts["release"] == "period_first":
        kw.update(perioddata={1: ["FIRST"]})
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pdat), packagedata=pdat, pname="PRP", **kw)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv", track_release=True, track_terminate=True)
    if gwf_ws_rel is not None:
        flopy.mf6.ModflowPrtfmi(prt, packagedata=[("GWFHEAD", os.path.join(gwf_ws_rel, "gwf.hds")),
                                                  ("GWFBUDGET", os.path.join(gwf_ws_rel, "gwf.cbc"))])
    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename="prt.ems")
    sim.register_solution_package(ems, ["prt"])
    return prt


DEFAULTS = dict(rch_face="top", riv_face="top", weak_stop=True, release="times", ultimate=True,
                final="steady", tt_origin="trelease", nstp=1, refine=1, coupling="fmi")


def release_points(poly, refine_for_points=1):
    # release points = centres of the 50-m layer-1 cells inside the polygon (defined on the 50-m grid)
    d = 50.0
    xc = (np.arange(int(LX / d)) + 0.5) * d
    yc = LY - (np.arange(int(LY / d)) + 0.5) * d
    X, Y = np.meshgrid(xc, yc)
    inside = point_in_poly(X.ravel(), Y.ravel(), poly)
    return list(zip(X.ravel()[inside], Y.ravel()[inside]))


def run_case(ws, **opts):
    o = dict(DEFAULTS)
    o.update(opts)
    pr, wells, poly = load_inputs()
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    os.makedirs(ws)
    tdis, mdays = tdis_records(pr, o["nstp"], o["ultimate"] and o["final"] == "steady")
    t_release = 365.25
    t_end_record = 365.25 + mdays.sum()
    rel = release_points(poly)
    if o["coupling"] == "fmi":
        gws = os.path.join(ws, "gwf")
        sim = flopy.mf6.MFSimulation(sim_name="gwf", sim_ws=gws, exe_name=MF6)
        flopy.mf6.ModflowTdis(sim, nper=len(tdis), perioddata=tdis, time_units="days")
        gwf, wcell, rivcols = build_gwf(sim, pr, wells, o)
        sim.write_simulation(silent=True)
        ok, out = sim.run_simulation(silent=True)
        assert ok, "GWF failed"
        pws = os.path.join(ws, "prt")
        sp = flopy.mf6.MFSimulation(sim_name="prt", sim_ws=pws, exe_name=MF6)
        flopy.mf6.ModflowTdis(sp, nper=len(tdis), perioddata=tdis, time_units="days")
        build_prt(sp, o, rel, t_release, len(tdis), gwf_ws_rel=os.path.join("..", "gwf"))
        sp.write_simulation(silent=True)
        ok, out = sp.run_simulation(silent=True)
        assert ok, "PRT failed"
        trk = os.path.join(pws, "prt.trk.csv")
    else:
        sim = flopy.mf6.MFSimulation(sim_name="xps01", sim_ws=ws, exe_name=MF6)
        flopy.mf6.ModflowTdis(sim, nper=len(tdis), perioddata=tdis, time_units="days")
        gwf, wcell, rivcols = build_gwf(sim, pr, wells, o)
        build_prt(sim, o, rel, t_release, len(tdis))
        flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt", filename="gwf.gwfprt")
        sim.write_simulation(silent=True)
        ok, out = sim.run_simulation(silent=True)
        assert ok, "sim failed"
        trk = os.path.join(ws, "prt.trk.csv")
    return postprocess(trk, o, wcell, rivcols, t_release, t_end_record)


def postprocess(trk, o, wcell, rivcols, t_release, t_end_record):
    d, nrow, ncol, xc, yc, top = grid(o["refine"])
    df = pd.read_csv(trk)
    term = df[df.ireason == 3].copy()
    nrel = int((df.ireason == 0).sum())
    k, i, j = wcell["PW-1"]
    node_pw1 = k * nrow * ncol + i * ncol + j + 1
    if o["tt_origin"] == "trelease":
        term["tt"] = term.t - term.trelease
    else:
        term["tt"] = term.t
    cap1 = term[(term.icell == node_pw1)]
    j_of = (term.icell - 1) % ncol
    lay = term.ilay
    river = term[(term.istatus == 2) & (lay == 1) & j_of.isin(rivcols)] if o["riv_face"] == "top" else \
        term[(lay == 1) & j_of.isin(rivcols)]
    yr = 365.25
    within_record = cap1[cap1.t <= t_end_record + 1e-6]
    a10 = cap1[cap1.tt <= 10 * yr]
    ans = {
        "frac_pw1_by_end_2024": round(len(within_record) / nrel, 4),
        "frac_pw1_ultimate": round(len(cap1) / nrel, 4),
        "median_tt_pw1_yr": round(float(np.median(cap1.tt)) / yr, 3) if len(cap1) else None,
        "frac_river_ultimate": round(len(river) / nrel, 4),
        "area_10yr_pw1_acres": round(len(a10) * 2500.0 / ACRE, 2),
    }
    ans["_diag"] = {"n_released": nrel, "status_counts": {int(a): int(b) for a, b in term.istatus.value_counts().items()},
                    "n_pw1": int(len(cap1)), "n_river": int(len(river))}
    return ans


if __name__ == "__main__":
    ws = os.path.join(HERE, "work", "ref")
    ans = run_case(ws)
    diag = ans.pop("_diag")
    print(json.dumps(ans, indent=1), diag)
    out = dict(ans)
    out["verified"] = True
    out["issues"] = []
    with open(os.path.join(HERE, "answer.json"), "w") as f:
        json.dump(out, f, indent=1)

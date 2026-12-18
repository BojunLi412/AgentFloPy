"""HSS07 reference: age of the water pumped by supply well PW-3 (layered aquifer, nested DISV grid).

Three MF6 simulations, chained through the head and budget files of the first one:
  1. GWF  steady flow: nested vertex grid (100 m -> 50 m -> 25 m), 6 layers, recharge, river (constant head), well
  2. GWT  direct age: zero-order source of 1 day per day, marched in time until the age is steady
  3. PRT  6 144 particles from a 50 m lattice on the water table, tracked until they leave the system;
          a particle is captured when it first enters one of the three well cells

    solve(variant=None, ws=None) -> dict   (graded keys + diagnostics under names that start with "_")

`variant` changes one thing at a time (trap, refinement and alternative runs); DEFAULT is the reference.
Run as a script: writes ref/HSS07/answer.json and reference_state.json and prints the wall time.

How the text maps to MF6 input (every related input is set explicitly):
  Kh, Kv                       NPF K, K33;  layer 1 ICELLTYPE 1 (water table), layers 2-6 ICELLTYPE 0
  recharge through top face    RCH with auxiliary IFLOWFACE = -1 (PRT then treats it as a top-face flow)
  river                        CHD 30.0 m, layer 1, the 32 cells with x > 4700 m
  well                         WEL -360 m3/d in each of layers 4, 5, 6 (cell that contains x 1837.5, y 1412.5)
  age source                   MST ZERO_ORDER_DECAY, DECAY = -1 (production of 1 d per d per unit volume of water)
  dispersivities               DSP ALH = ALV = 5, ATH1 = 0.5, ATH2 = ATV = 0.05 (ATH2 is the vertical transverse
                               dispersivity of horizontal flow), DIFFC = 1e-4
  "follow until it leaves"     PRP EXTEND_TRACKING
  "captured at first entry"    MIP IZONE = 1 in the three well cells, PRP ISTOPZONE = 1
  "on the water table"         PRP LOCAL_Z with z = 1
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, REF, GRIDGEN, run_mf6, scratch  # noqa: E402

TID = "HSS07"
HERE = REF / TID
YEAR = 365.25  # days per year (stated in the text)

# ---------------------------------------------------------------- what the text states
LX, LY = 4800.0, 3200.0                       # model area, m (x east, y north, origin at the south-west corner)
D0 = 100.0                                    # base cell size, m
REF1 = (1200.0, 2400.0, 800.0, 2000.0)        # x0, x1, y0, y1: every base cell here is split into 2 x 2 (50 m)
REF2 = (1600.0, 2000.0, 1200.0, 1600.0)       # ... and here every 50 m cell again into 2 x 2 (25 m)
TOP = 45.0                                    # land surface, m
BOTM = [20.0, 10.0, 4.0, -4.0, -12.0, -20.0]  # layer bottoms, m
KH = [12.0, 12.0, 0.004, 30.0, 30.0, 30.0]    # m/d
KV = [1.2, 1.2, 0.004, 3.0, 3.0, 3.0]         # m/d
PORO = [0.30, 0.30, 0.40, 0.22, 0.22, 0.22]
WINDOW = (600.0, 1000.0, 1800.0, 2400.0)      # the silt (layer 3) is missing here: properties of the upper sand
RECH = 0.0003                                 # m/d
H_RIVER = 30.0                                # m, layer 1, cells whose centre has x > 4700 m
XW, YW = 1837.5, 1412.5                       # supply well PW-3
QW = 1080.0                                   # m3/d in total, 360 m3/d from each of the layers 4, 5 and 6
WELL_LAYERS = (3, 4, 5)                       # zero-based
AL, ATH, ATV, DIFFC = 5.0, 0.5, 0.05, 1.0e-4  # dispersivities (m) and effective diffusion coefficient (m2/d)
NPX, NPY, DP0, DPS = 96, 64, 12.5, 50.0       # release lattice: first point (12.5, 12.5), spacing 50 m
T_ZONE = 100.0                                # years: travel-time limit of the reported zone

DEFAULT = dict(
    # grid
    d0=D0,                 # base cell size (horizontal refinement test: 100/3 keeps the well and the lattice off cell edges)
    numbering="rowmajor",  # "rowmajor" | "shuffled" (the answers must not depend on the cell numbering)
    builder="own",         # "own" | "gridgen" | "dis25" (uniform structured 25 m grid, DIS; alternative formulation)
    hanging=True,          # hanging vertices listed in the coarse cells (False: MF6 leaves the refined block unconnected)
    ccw=False,             # vertices listed counter-clockwise (MF6 stops: area less than zero)
    nsub=1,                # vertical subdivision of every layer (refinement test)
    # flow
    icelltype1=1,          # layer 1 convertible; 0 = MF6 default (confined)   [trap]
    all_convertible=False, xt3d=False, newton=False, variablecv=False, flow_dvclose=1e-8,
    iflowface=-1,          # recharge through the top face; None = internal source (MF6 default)   [trap]
    structured_index=False,  # river and well cells by row-column arithmetic of the base grid   [trap]
    # age by transport
    scheme="UPSTREAM", t_end_yr=4000.0, nstp=200, tsmult=1.03,
    dsp_map="ath2",        # "ath2": ATH2 = ATV = 0.05 m (reference); "atv_only": ATH2 left to default to ATH1
    dsp=True, xt3d_off=False, gwt_dvclose=1e-3, gwt_outer=100,
    # particles
    extend=True,           # EXTEND_TRACKING; False = MF6 default: particles end with the simulation   [trap]
    prt_perlen=1.0,        # length of the (steady) stress period of the particle simulation, d
    release="localz1",     # "localz1" | "head" | "ztop" (three ways to start on the water table) | "mid"
    stop="zone",           # "zone" (IZONE + ISTOPZONE) | "weak" (STOP_AT_WEAK_SINK) | "none" (MF6 default)   [trap]
    lattice=DPS, track_all=False,
    run_gwt=True, run_prt=True,
)


# ---------------------------------------------------------------- grid
def nested_cells(d0):
    """Rectangles (x0, x1, y0, y1) of the nested grid, numbered row by row from the north-west; a refined base cell
    is replaced by its children (again from the north-west)."""
    nx, ny = int(round(LX / d0)), int(round(LY / d0))

    def inside(xc, yc, r):
        return r[0] < xc < r[1] and r[2] < yc < r[3]

    cells = []
    for j in range(ny):
        for i in range(nx):
            x0, y1 = i * d0, LY - j * d0
            if not inside(x0 + d0 / 2, y1 - d0 / 2, REF1):
                cells.append((x0, x0 + d0, y1 - d0, y1))
                continue
            h = d0 / 2
            for jj in range(2):
                for ii in range(2):
                    a0, b1 = x0 + ii * h, y1 - jj * h
                    if not inside(a0 + h / 2, b1 - h / 2, REF2):
                        cells.append((a0, a0 + h, b1 - h, b1))
                        continue
                    q = h / 2
                    for j3 in range(2):
                        for i3 in range(2):
                            cells.append((a0 + i3 * q, a0 + (i3 + 1) * q, b1 - (j3 + 1) * q, b1 - j3 * q))
    return cells


def disv_props(cells, hanging=True, ccw=False):
    """vertices and cell2d of the DISV package: vertices clockwise from the north-west corner; a hanging vertex (the
    mid-point of an edge shared with two smaller neighbours) is part of the vertex list of the larger cell, otherwise
    MF6 finds no shared edge and makes no connection."""
    key = lambda x, y: (int(round(x * 1000)), int(round(y * 1000)))
    vid, verts = {}, []
    for (x0, x1, y0, y1) in cells:
        for p in ((x0, y1), (x1, y1), (x1, y0), (x0, y0)):
            if key(*p) not in vid:
                vid[key(*p)] = len(verts)
                verts.append(p)
    cell2d = []
    for n, (x0, x1, y0, y1) in enumerate(cells):
        xm, ym = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        ring = [(x0, y1), (xm, y1), (x1, y1), (x1, ym), (x1, y0), (xm, y0), (x0, y0), (x0, ym)]
        iv = [vid[key(*p)] for m, p in enumerate(ring) if m % 2 == 0 or (hanging and key(*p) in vid)]
        if ccw:
            iv = iv[:1] + iv[1:][::-1]
        cell2d.append([n, xm, ym, len(iv)] + iv)
    vertices = [[i, x, y] for i, (x, y) in enumerate(verts)]
    return vertices, cell2d


def gridgen_props(d0, ws):
    """The same nested grid from GRIDGEN (quadtree refinement inside the two rectangles); used as a check."""
    from flopy.utils.gridgen import Gridgen
    nx, ny = int(round(LX / d0)), int(round(LY / d0))
    sim = flopy.mf6.MFSimulation(sim_name="base", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="base")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=ny, ncol=nx, delr=d0, delc=d0, top=TOP, botm=BOTM[-1])
    g = Gridgen(gwf.modelgrid, model_ws=str(ws), exe_name=str(GRIDGEN))
    e = 1.0  # shrink the rectangles a little so that only the cells inside are refined
    for lev, r in ((1, REF1), (2, REF2)):
        poly = [[[(r[0] + e, r[2] + e), (r[1] - e, r[2] + e), (r[1] - e, r[3] - e), (r[0] + e, r[3] - e), (r[0] + e, r[2] + e)]]]
        g.add_refinement_features(poly, "polygon", lev, [0])
    g.build(verbose=False)
    gp = g.get_gridprops_disv()
    return gp["vertices"], gp["cell2d"]


def locate(c, x, y):
    """Index of the cell that contains the point (points on cell edges are not allowed)."""
    hit = np.where((c[:, 0] < x) & (x < c[:, 1]) & (c[:, 2] < y) & (y < c[:, 3]))[0]
    assert len(hit) == 1, (x, y, hit)
    return int(hit[0])


def make_grid(v, ws):
    if v["builder"] == "dis25":
        d = 25.0
        nx, ny = int(LX / d), int(LY / d)
        cells = [(i * d, (i + 1) * d, LY - (j + 1) * d, LY - j * d) for j in range(ny) for i in range(nx)]
        vertices = cell2d = None
    elif v["builder"] == "gridgen":
        vertices, cell2d = gridgen_props(v["d0"], ws)
        vx = np.array([p[1] for p in vertices]); vy = np.array([p[2] for p in vertices])
        cells = [(vx[c[4:]].min(), vx[c[4:]].max(), vy[c[4:]].min(), vy[c[4:]].max()) for c in cell2d]
    else:
        cells = nested_cells(v["d0"])
        if v["numbering"] == "shuffled":
            rng = np.random.default_rng(7)
            cells = [cells[i] for i in rng.permutation(len(cells))]
        vertices, cell2d = disv_props(cells, hanging=v["hanging"], ccw=v["ccw"])
    c = np.asarray(cells, dtype=float)
    area = (c[:, 1] - c[:, 0]) * (c[:, 3] - c[:, 2])
    xc, yc = 0.5 * (c[:, 0] + c[:, 1]), 0.5 * (c[:, 2] + c[:, 3])
    return dict(c=c, vertices=vertices, cell2d=cell2d, area=area, xc=xc, yc=yc, ncpl=len(cells), dis=v["builder"] == "dis25")


def layering(v):
    """Layer bottoms after an optional vertical subdivision, and the stated layer (0-5) of every model layer."""
    ns = v["nsub"]
    tops = [TOP] + BOTM[:-1]
    botm, unit = [], []
    for u, (t, b) in enumerate(zip(tops, BOTM)):
        if u == 0 and ns > 1:
            # layer 1 holds the water table (30 to 34 m): keep it in the top sublayer (45 -> 28 m), split 28 -> 20 m
            edges = [28.0 - s * (28.0 - b) / (ns - 1) for s in range(ns)]
        else:
            edges = [t - (s + 1) * (t - b) / ns for s in range(ns)]
        botm += edges
        unit += [u] * ns
    assert abs(botm[-1] - BOTM[-1]) < 1e-9 and all(a > b for a, b in zip([TOP] + botm[:-1], botm))
    return botm, unit


def arrays(g, v):
    botm, unit = layering(v)
    nlay, ncpl = len(botm), g["ncpl"]
    kh = np.zeros((nlay, ncpl)); kv = np.zeros((nlay, ncpl)); por = np.zeros((nlay, ncpl))
    win = (g["xc"] > WINDOW[0]) & (g["xc"] < WINDOW[1]) & (g["yc"] > WINDOW[2]) & (g["yc"] < WINDOW[3])
    for k, u in enumerate(unit):
        kh[k], kv[k], por[k] = KH[u], KV[u], PORO[u]
        if u == 2:
            kh[k, win], kv[k, win], por[k, win] = KH[1], KV[1], PORO[1]
    return botm, unit, kh, kv, por, win


def add_dis(model, g, botm, cls_disv, cls_dis):
    """DISV package (reference) or, for the alternative formulation, a structured DIS package with 25 m cells."""
    if g["dis"]:
        d = 25.0
        nx, ny = int(LX / d), int(LY / d)
        cls_dis(model, length_units="METERS", nlay=len(botm), nrow=ny, ncol=nx, delr=d, delc=d, top=TOP, botm=botm)
    else:
        cls_disv(model, length_units="METERS", nlay=len(botm), ncpl=g["ncpl"], nvert=len(g["vertices"]), top=TOP,
                 botm=[np.full(g["ncpl"], b) for b in botm], vertices=g["vertices"], cell2d=g["cell2d"])


def cid(g, k, n):
    """cellid of plan-view cell n in layer k (both zero-based)."""
    if g["dis"]:
        nx = int(LX / 25.0)
        return (k, int(n) // nx, int(n) % nx)
    return (k, int(n))


def shape3(g, a, nlay):
    return a.reshape(nlay, int(LY / 25.0), int(LX / 25.0)) if g["dis"] else a


# ---------------------------------------------------------------- flow
def build_gwf(ws, g, v):
    botm, unit, kh, kv, por, win = arrays(g, v)
    nlay, ncpl = len(botm), g["ncpl"]
    sim = flopy.mf6.MFSimulation(sim_name="gwf", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    dv = float(v["flow_dvclose"])
    flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=dv, inner_dvclose=dv / 10, rcloserecord=[dv * 100, "STRICT"],
                         outer_maximum=200, inner_maximum=300, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON" if v["newton"] else None)
    add_dis(gwf, g, botm, flopy.mf6.ModflowGwfdisv, flopy.mf6.ModflowGwfdis)
    flopy.mf6.ModflowGwfic(gwf, strt=36.0)
    icell = [1 if v["all_convertible"] else (v["icelltype1"] if k == 0 else 0) for k in range(nlay)]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icell, k=shape3(g, kh, nlay), k33=shape3(g, kv, nlay),
                            save_specific_discharge=True, save_saturation=True,
                            xt3doptions="XT3D" if v["xt3d"] else None,
                            cvoptions="VARIABLECV" if v["variablecv"] else None)
    # recharge on every cell of layer 1; IFLOWFACE = -1 tells the particle model that it enters through the top face
    if v["iflowface"] is None:
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[[cid(g, 0, n), RECH] for n in range(ncpl)])
    else:
        flopy.mf6.ModflowGwfrch(gwf, auxiliary=["IFLOWFACE"],
                                stress_period_data=[[cid(g, 0, n), RECH, float(v["iflowface"])] for n in range(ncpl)])
    riv = np.where(g["xc"] > LX - D0)[0]          # the easternmost column of base cells
    wcell = locate(g["c"], XW, YW)
    if v["structured_index"]:
        # trap: cells addressed as in a structured grid (row-major index of the 100 m base grid)
        nx, ny = int(LX / D0), int(LY / D0)
        riv = np.array([j * nx + (nx - 1) for j in range(ny)])
        wcell = int((LY - YW) // D0) * nx + int(XW // D0)
    wl = [k for k, u in enumerate(unit) if u in WELL_LAYERS]
    thick = np.array([(([TOP] + botm)[k] - botm[k]) for k in wl])
    wq = QW * thick / thick.sum()
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[cid(g, 0, n), H_RIVER] for n in riv])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[cid(g, k, wcell), -q] for k, q in zip(wl, wq)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    info = dict(botm=botm, unit=unit, por=por, win=win, riv=riv, wcell=wcell, wl=wl, wq=wq, nlay=nlay, ncpl=ncpl)
    return sim, info


def flow_state(ws, g, info):
    """Heads, budget terms and sanity numbers of the flow run."""
    nlay, ncpl = info["nlay"], info["ncpl"]
    head = flopy.utils.HeadFile(str(ws / "gwf.hds")).get_data().reshape(nlay, ncpl)
    cbc = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
    chd, wel, rch = (cbc.get_data(text=t)[0] for t in ("CHD", "WEL", "RCH"))
    tops = [TOP] + info["botm"][:-1]
    out = dict(head=head, chd=chd, q_river=float(chd["q"].sum()), q_river_in=float(chd["q"][chd["q"] > 0].sum()),
               q_well=float(wel["q"].sum()), q_rch=float(rch["q"].sum()),
               h_min_l1=float(head[0].min()), h_max_l1=float(head[0].max()),
               # layer 1 must hold the water table, all deeper layers must stay full
               wt_above_l1_bottom=float((head[0] - info["botm"][0]).min()), wt_below_top=float((TOP - head[0]).min()),
               min_confining_head=float(min((head[k] - tops[k]).min() for k in range(1, nlay))))
    lst = (ws / "gwf.lst").read_text()
    i = lst.rfind("PERCENT DISCREPANCY")
    out["budget_error_pct"] = float(lst[i:i + 80].split("=")[1].split()[0])
    return out


# ---------------------------------------------------------------- age by transport
def build_gwt(ws, wsf, g, info, v):
    nlay = info["nlay"]
    sim = flopy.mf6.MFSimulation(sim_name="age", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1,
                          perioddata=[(v["t_end_yr"] * YEAR, int(v["nstp"]), float(v["tsmult"]))])
    # ages are in days (tens of thousands): closure 1e-3 d on the change of age
    flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=float(v["gwt_dvclose"]),
                         inner_dvclose=float(v["gwt_dvclose"]) / 100, rcloserecord=[1e-6, "STRICT"],
                         outer_maximum=int(v["gwt_outer"]), inner_maximum=300, linear_acceleration="BICGSTAB")
    gwt = flopy.mf6.ModflowGwt(sim, modelname="age", save_flows=True)
    add_dis(gwt, g, info["botm"], flopy.mf6.ModflowGwtdisv, flopy.mf6.ModflowGwtdis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme=v["scheme"])
    if v["dsp"]:
        kw = dict(alh=AL, ath1=ATH, diffc=DIFFC, xt3d_off=bool(v["xt3d_off"]))
        if v["dsp_map"] == "ath2":        # longitudinal 5 m, horizontal transverse 0.5 m, vertical transverse 0.05 m
            kw.update(alv=AL, ath2=ATV, atv=ATV)
        elif v["dsp_map"] == "atv_only":  # only ATV given: ATH2 then defaults to ATH1 (0.5 m)
            kw.update(atv=ATV)
        flopy.mf6.ModflowGwtdsp(gwt, **kw)
    flopy.mf6.ModflowGwtmst(gwt, porosity=shape3(g, info["por"], nlay), zero_order_decay=True, decay=-1.0)
    flopy.mf6.ModflowGwtssm(gwt)   # recharge enters with age 0 (no auxiliary concentration); sinks leave at cell age
    flopy.mf6.ModflowGwtfmi(gwt, packagedata=[("GWFHEAD", str(wsf / "gwf.hds")), ("GWFBUDGET", str(wsf / "gwf.cbc"))])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="age.ucn", saverecord=[("CONCENTRATION", "ALL")])
    return sim


def age_results(ws, info):
    """Time series of the flow-weighted mean age of the pumped water (years), and the final age field (days)."""
    nlay, ncpl = info["nlay"], info["ncpl"]
    cf = flopy.utils.HeadFile(str(ws / "age.ucn"), text="CONCENTRATION")
    times = np.array(cf.get_times())
    w = info["wq"] / info["wq"].sum()
    series = []
    for t in times:
        c = cf.get_data(totim=t).reshape(nlay, ncpl)
        cw = [float(c[k, info["wcell"]]) / YEAR for k in info["wl"]]
        series.append((t / YEAR, float(np.dot(w, cw)), min(cw), max(cw)))
    conc = cf.get_data(totim=times[-1]).reshape(nlay, ncpl)
    return np.array(series), conc


# ---------------------------------------------------------------- particles
def release_points(v):
    s = v["lattice"]
    n = int(round(DPS / s))                      # n = 2: a 25 m lattice (sampling test), still off all cell edges
    xs = DP0 / n + s * np.arange(NPX * n)
    ys = DP0 / n + s * np.arange(NPY * n)
    X, Y = np.meshgrid(xs, ys)
    return X.ravel(), Y.ravel()


def build_prt(ws, wsf, g, info, v, head):
    nlay, ncpl = info["nlay"], info["ncpl"]
    sim = flopy.mf6.MFSimulation(sim_name="prt", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(float(v["prt_perlen"]), 1, 1.0)])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    add_dis(prt, g, info["botm"], flopy.mf6.ModflowPrtdisv, flopy.mf6.ModflowPrtdis)
    izone = np.zeros((nlay, ncpl), dtype=int)
    izone[info["wl"], info["wcell"]] = 1          # the well cells
    flopy.mf6.ModflowPrtmip(prt, porosity=shape3(g, info["por"], nlay), izone=shape3(g, izone, nlay))
    px, py = release_points(v)
    pcell = np.array([locate(g["c"], x, y) for x, y in zip(px, py)])   # the lattice never falls on a cell edge
    kw = dict(local_z=False)
    if v["release"] == "localz1":        # on the water table: local z = 1 is the head in a convertible cell
        z = np.ones(len(px)); kw["local_z"] = True
    elif v["release"] == "head":         # the same point given as an elevation
        z = np.minimum(head[0, pcell], TOP)
    elif v["release"] == "ztop":         # above the water table: MF6 drops the particle to the water table (default DROP)
        z = np.full(len(px), TOP)
    elif v["release"] == "mid":          # middle of the saturated thickness of layer 1 (not what the text asks)
        z = np.full(len(px), 0.5); kw["local_z"] = True
    else:
        raise ValueError(v["release"])
    pdata = [(i, cid(g, 0, pcell[i]), float(px[i]), float(py[i]), float(z[i])) for i in range(len(px))]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pdata), packagedata=pdata, perioddata={0: ["FIRST"]},
                            extend_tracking=bool(v["extend"]), stop_at_weak_sink=(v["stop"] == "weak"),
                            istopzone=1 if v["stop"] == "zone" else None, exit_solve_tolerance=1e-5, **kw)
    if v["track_all"]:   # every cell exit (for the first-entry check in verify.py)
        flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv", track_release=True, track_terminate=True, track_exit=True)
    else:
        flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv", track_release=True, track_terminate=True)
    grb = "gwf.dis.grb" if g["dis"] else "gwf.disv.grb"
    flopy.mf6.ModflowPrtfmi(prt, packagedata=[("GWFHEAD", str(wsf / "gwf.hds")), ("GWFBUDGET", str(wsf / "gwf.cbc")),
                                              ("GWFGRID", str(wsf / grb))])
    flopy.mf6.ModflowEms(sim, pname="ems", filename="prt.ems")
    return sim, px, py


def particle_results(ws, info, npts):
    """Where and when every particle ended. In the track file `icell` is the node number over all layers (from 1) and
    `ilay` the layer (from 1); ireason 3 is the termination record."""
    import pandas as pd
    df = pd.read_csv(ws / "prt.trk.csv")
    ncpl = info["ncpl"]
    end = df[df.ireason == 3].set_index("irpt").sort_index()
    assert len(end) == npts and end.index.is_unique, (len(end), npts)
    tt = (end["t"] - end["trelease"]).to_numpy()
    icell2d = (end["icell"].to_numpy() - 1) % ncpl
    lay = end["ilay"].to_numpy() - 1
    assert np.array_equal((end["icell"].to_numpy() - 1) // ncpl, lay)
    in_well = (icell2d == info["wcell"]) & np.isin(lay, info["wl"])
    in_river = (lay == 0) & np.isin(icell2d, info["riv"])
    return dict(tt=tt, in_well=in_well, in_river=in_river, status=end["istatus"].to_numpy(), df=df)


# ---------------------------------------------------------------- the whole workflow
def solve(variant=None, ws=None, keep=False):
    v = dict(DEFAULT)
    v.update(variant or {})
    ws = Path(ws) if ws is not None else scratch(TID, "ref")
    out, t0 = {}, time.time()
    wsf = ws / "gwf"; wsf.mkdir(parents=True, exist_ok=True)
    g = make_grid(v, wsf)
    sim, info = build_gwf(wsf, g, v)
    sim.write_simulation(silent=True)
    out["_t_gwf"] = run_mf6(wsf)
    fs = flow_state(wsf, g, info)
    head, chd = fs.pop("head"), fs.pop("chd")
    out.update({"_" + k: val for k, val in fs.items()})
    out["_ncpl"], out["_nlay"] = info["ncpl"], info["nlay"]
    out["_head_well"] = [float(head[k, info["wcell"]]) for k in info["wl"]]
    if v["d0"] == D0 and v["builder"] in ("own", "gridgen") and not v["structured_index"]:
        # every count, length and area that the text states
        a = g["area"]
        assert info["ncpl"] == 2160 and len(info["riv"]) == 32 and int(info["win"].sum()) == 24
        assert [int(np.isclose(a, s * s).sum()) for s in (100.0, 50.0, 25.0)] == [1392, 512, 256]
        assert abs(a.sum() - LX * LY) < 1e-6 and np.allclose(a[info["riv"]], 1.0e4)
        c = g["c"][info["wcell"]]
        assert abs(0.5 * (c[0] + c[1]) - XW) < 1e-9 and abs(0.5 * (c[2] + c[3]) - YW) < 1e-9 and abs(c[1] - c[0] - 25.0) < 1e-9
        assert info["nlay"] != 6 or (info["wl"] == [3, 4, 5] and np.allclose(info["wq"], 360.0))
    if not v["structured_index"]:
        q_rch = RECH * (LX * LY - g["area"][info["riv"]].sum())   # MF6 applies no recharge to constant-head cells
        assert abs(out["_q_rch"] - q_rch) < 1e-6 * q_rch, (out["_q_rch"], q_rch)
        assert abs(out["_q_well"] + QW) < 1e-6 and out["_q_river_in"] == 0.0

    if v["run_gwt"]:
        wst = ws / "gwt"; wst.mkdir(parents=True, exist_ok=True)
        build_gwt(wst, wsf, g, info, v).write_simulation(silent=True)
        out["_t_gwt"] = run_mf6(wst)
        series, conc = age_results(wst, info)
        out["mean_age_pumped_water_yr"] = float(series[-1, 1])
        out["_age_well_cells_min_max_yr"] = [float(series[-1, 2]), float(series[-1, 3])]
        out["_age_series_yr"] = series[:: max(1, len(series) // 40), :2].round(4).tolist()
        i90 = np.searchsorted(series[:, 0], 0.9 * series[-1, 0])   # steady? change over the last 10 % of the run
        out["_age_change_last10pct"] = float(series[-1, 1] / series[i90, 1] - 1)
        out["_age_min_d"], out["_age_max_yr"] = float(conc.min()), float(conc.max() / YEAR)
        # balance of age at steady state: sum(outflow x age) = volume of water in the model (source of 1 d/d)
        tops = [TOP] + info["botm"][:-1]
        porevol = 0.0
        for k in range(info["nlay"]):
            th = (np.minimum(head[k], tops[k]) - info["botm"][k]) if (k == 0 and v["icelltype1"]) else (tops[k] - info["botm"][k])
            porevol += float((info["por"][k] * th * g["area"]).sum())
        age_out = float(-(chd["q"] * conc.ravel()[chd["node"] - 1]).sum() + (info["wq"] * conc[info["wl"], info["wcell"]]).sum())
        out["_pore_volume_m3"], out["_age_outflow_m3"] = porevol, age_out
        out["_system_mean_age_yr"] = porevol / (-fs["q_river"] + QW) / YEAR
    if v["run_prt"]:
        wsp = ws / "prt"; wsp.mkdir(parents=True, exist_ok=True)
        simp, px, py = build_prt(wsp, wsf, g, info, v, head)
        simp.write_simulation(silent=True)
        out["_t_prt"] = run_mf6(wsp)
        pr = particle_results(wsp, info, len(px))
        if v["lattice"] == DPS:
            assert len(px) == 6144 and abs(px.max() - 4762.5) < 1e-9 and abs(py.max() - 3162.5) < 1e-9
        tw = pr["tt"][pr["in_well"]] / YEAR
        cell_area = v["lattice"] ** 2                      # recharge area that one particle stands for, m2
        out["median_travel_time_yr"] = float(np.median(tw)) if len(tw) else None
        out["area_100yr_zone_ha"] = float((tw < T_ZONE).sum() * cell_area / 1.0e4)
        out["_n_points"], out["_n_well"], out["_n_river"] = len(px), int(pr["in_well"].sum()), int(pr["in_river"].sum())
        out["_status_counts"] = {int(s): int((pr["status"] == s).sum()) for s in np.unique(pr["status"])}
        out["_mean_travel_time_well_yr"] = float(tw.mean()) if len(tw) else None
        out["_tt_well_pct_yr"] = [float(x) for x in np.percentile(tw, [5, 25, 50, 75, 95, 100])] if len(tw) else None
        out["_capture_area_check"] = float(pr["in_well"].sum() * cell_area * RECH / QW)   # ~1: captured recharge = pumping
        out["_mean_tt_all_yr"] = float(pr["tt"].mean() / YEAR)
        if keep:
            out["_particles"] = dict(x=px, y=py, tt=pr["tt"] / YEAR, in_well=pr["in_well"], in_river=pr["in_river"],
                                     status=pr["status"], df=pr["df"], info=info)
    out["_wall_s"] = time.time() - t0
    return out


KEYS = ["mean_age_pumped_water_yr", "median_travel_time_yr", "area_100yr_zone_ha"]

if __name__ == "__main__":
    t0 = time.time()
    res = solve()
    ans = {k: res[k] for k in KEYS}
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    state = {k: val for k, val in res.items() if k.startswith("_")}
    state["_wall_s_script"] = time.time() - t0
    (HERE / "reference_state.json").write_text(json.dumps(state, indent=1, default=float))
    print(json.dumps(ans, indent=1))
    print({k: val for k, val in state.items() if k != "_age_series_yr"})
    print(f"wall time {time.time() - t0:.1f} s")

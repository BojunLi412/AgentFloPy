"""XSS12 reference: residence times and water budget of a small alluvial basin (Voronoi DISV grid, GWF + PRT).

Reads the solver's input files from tasks/coverage_94/inputs/XSS12/, corrects the one data problem (well W-4: x and y
interchanged), builds a two-layer Voronoi model (Triangle + flopy VoronoiGrid), runs steady flow and tracks the 1 538
release points of release_points.csv from the water table until they leave the groundwater system.

    solve(variant=None, ws=None) -> dict   (graded keys + diagnostics under names that start with "_")

`variant` changes one thing at a time (meshes, trap runs, alternatives); DEFAULT is the reference.
Run as a script: writes ref/XSS12/answer.json and reference_state.json and prints the wall time.

How the request maps to MF6 input (every related input is set explicitly):
  K in m/s, anisotropy          NPF K = kh_max, K22 = kh_min, ANGLE1 = 90 - azimuth (counter-clockwise from +x), K33 = kv,
                                all x 86 400 s/d; XT3D (the two-point conductance cannot represent anisotropy that is
                                not aligned with the cell connections of a Voronoi grid)
  layer 1 unconfined            ICELLTYPE 1 (layer 2: 0)
  recharge 240 mm/yr            RCH 0.24 / 365.25 m/d on every cell, auxiliary IFLOWFACE = -1 (top face)
  river                         RIV in layer 1 in every cell the line crosses: stage linear along the river (61.0 m at
                                the inflow, 53.0 m at the mouth, read at the mid-point of the piece in the cell),
                                conductance = bed K x width x length in the cell / bed thickness, bottom = stage - 1.5 m,
                                auxiliary IFLOWFACE = -1 (the river bed is the top face of the cell)
  lake                          GHB 53.0 m in the layer-1 cells that have an edge on the shore line, conductance =
                                1.0 m2/d per metre of shore x length of shore on the cell edge
  wells in m3/h                 WEL in layer 2 (the screens, 30 to 8 m, lie in layer 2: 35 to 5 m), rate x 24
  "followed until it leaves"    PRP EXTEND_TRACKING
  "leaves at a well / the lake" MIP IZONE = 1 in the well cells and the lake cells, PRP ISTOPZONE = 1
  "leaves at the river bed"     termination at the top face of a gaining river cell (istatus 2), through IFLOWFACE of RIV
  "released on the water table" PRP LOCAL_Z, z = 1
"""
from __future__ import annotations

import csv
import json
import sys
import time
from pathlib import Path

import numpy as np
import flopy
from shapely.geometry import LineString, Point, Polygon, box
from shapely.strtree import STRtree

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, REF, INPUTS, TRIANGLE, run_mf6, scratch  # noqa: E402

TID = "XSS12"
HERE = REF / TID
INP = INPUTS / TID
YEAR = 365.25          # days per year (stated in the request)
DAY = 86400.0          # seconds per day

# ---------------------------------------------------------------- what the request states (not in the files)
TOP = 75.0             # land surface, m
RECH_MM_YR = 240.0
KMAX_AZIMUTH = 70.0    # direction of kh_max in layer 1: N 70 deg E
STAGE_UP, STAGE_DOWN = 61.0, 53.0      # river stage where it enters the basin and at its mouth, m
RIV_WIDTH, RIV_BED_THICK, RIV_BED_K, RIV_DEPTH = 14.0, 0.5, 2.0e-6, 1.5   # m, m, m/s, m (bed below stage)
LAKE_LEVEL = 53.0
LAKE_COND_PER_M = 1.0  # lake-bed conductance per metre of shore line, m2/d per m
T_OLD = 50.0           # years
WELL_STEP = (240.0, 70.0)              # the well line: 250 m from well to well

DEFAULT = dict(
    # mesh (the request asks for Voronoi cells of at most about 3 000 m2 on average; the reference is finer)
    grid="voronoi",       # "voronoi" | "dis" (structured square cells, alternative formulation)
    max_area=500.0,       # largest triangle of the Delaunay mesh behind the Voronoi cells, m2 (25 245 cells per layer)
    angle=30.0,           # smallest triangle angle
    extra_nodes=0, seed=0,   # random extra mesh nodes ("seeds")
    refine_band=None,     # largest triangle in a band around the river reach next to the wells, m2
    dis_cell=40.0,
    # data
    w4="swap",            # "swap" (the correction) | "drop" | "nearest" (as given, snapped to the nearest cell)   [trap]
    # flow
    xt3d=True,            # False = MF6 default   [trap]
    newton=False,
    icelltype1=1,         # 0 = MF6 default (confined)   [trap]
    angle1=None,          # None: 90 - azimuth; 70.0 = the bearing used as ANGLE1   [trap]
    rate_factor=24.0,     # m3/h -> m3/d; 1.0 = rates read as m3/d   [trap]
    riv_length=True,      # conductance from the length of river in each cell; False: the same value in every river cell
    iflow_rch=-1,         # None = MF6 default (recharge is an internal source for PRT)   [trap]
    iflow_riv=-1,         # None = MF6 default (river is an internal sink for PRT)   [trap]
    # particles
    extend=True, prt_perlen=1.0,
    stop="zone",          # "zone" (IZONE + ISTOPZONE) | "weak" (STOP_AT_WEAK_SINK) | "none"
    release="localz1",    # "localz1" | "mid"
    prt_time_limit=None,  # seconds; a PRT run without stop option may never end
    run_prt=True,
)


# ---------------------------------------------------------------- input files
def read_inputs():
    gj = lambda n: json.loads((INP / n).read_text())["features"][0]["geometry"]["coordinates"]
    outline = [tuple(p) for p in gj("basin_outline.geojson")[0]]
    river = [tuple(p) for p in gj("river.geojson")]
    shore = [tuple(p) for p in gj("lake_shore.geojson")]
    rd = lambda n: list(csv.DictReader(open(INP / n)))
    wells = [dict(id=r["well_id"], x=float(r["x_m"]), y=float(r["y_m"]), top=float(r["screen_top_m"]),
                  bot=float(r["screen_bottom_m"]), q=float(r["rate_m3_per_h"])) for r in rd("wells.csv")]
    layers = [dict(bot=float(r["bottom_m"]), kmax=float(r["kh_max_m_per_s"]), kmin=float(r["kh_min_m_per_s"]),
                   kv=float(r["kv_m_per_s"]), por=float(r["porosity"])) for r in rd("layers.csv")]
    pts = np.array([(float(r["x_m"]), float(r["y_m"])) for r in rd("release_points.csv")])
    return dict(outline=outline, river=river, shore=shore, wells=wells, layers=layers, pts=pts)


# ---------------------------------------------------------------- mesh
def make_mesh(d, v, ws):
    poly = Polygon(d["outline"])
    if v["grid"] == "dis":
        # structured alternative: square cells, active where the cell centre lies in the basin
        s = float(v["dis_cell"])
        x1, y1 = poly.bounds[2], poly.bounds[3]
        x0 = y0 = 0.0     # grid origin at (0, 0): PRT release points are given in model coordinates
        ncol, nrow = int(np.ceil((x1 - x0) / s)), int(np.ceil((y1 - y0) / s))
        y1 = y0 + nrow * s
        polys, rc = [], []
        for i in range(nrow):
            for j in range(ncol):
                if poly.contains(Point(x0 + (j + 0.5) * s, y1 - (i + 0.5) * s)):
                    polys.append(box(x0 + j * s, y1 - (i + 1) * s, x0 + (j + 1) * s, y1 - i * s))
                    rc.append((i, j))
        xc = np.array([p.centroid.x for p in polys]); yc = np.array([p.centroid.y for p in polys])
        return dict(dis=dict(nrow=nrow, ncol=ncol, delr=s, delc=s), rc=rc, polys=polys,
                    area=np.full(len(polys), s * s), xc=xc, yc=yc, ncpl=len(polys), tree=STRtree(polys), poly=poly)
    from flopy.utils.triangle import Triangle
    from flopy.utils.voronoi import VoronoiGrid
    nodes = None
    if v["extra_nodes"]:
        rng = np.random.default_rng(v["seed"])
        inner = poly.buffer(-60.0)
        xy = []
        while len(xy) < v["extra_nodes"]:
            p = rng.uniform((poly.bounds[0], poly.bounds[1]), (poly.bounds[2], poly.bounds[3]))
            if inner.contains(Point(*p)):
                xy.append(p)
        nodes = np.array(xy)
    tri = Triangle(maximum_area=v["max_area"], angle=v["angle"], model_ws=str(ws), exe_name=str(TRIANGLE), nodes=nodes)
    tri.add_polygon(list(d["outline"][:-1]))
    if v["refine_band"]:
        # finer triangles in a band around the river reach next to the wells (kept inside the basin)
        band = LineString(d["river"][2:4]).buffer(450.0, cap_style=2).intersection(poly.buffer(-100.0))
        tri.add_polygon(list(band.exterior.coords)[:-1])
        tri.add_region((500.0, 1800.0), 0, maximum_area=v["max_area"])
        c = band.representative_point()
        tri.add_region((c.x, c.y), 1, maximum_area=float(v["refine_band"]))
    tri.build(verbose=False)
    gp = VoronoiGrid(tri).get_disv_gridprops()
    verts = np.array([(x, y) for _, x, y in gp["vertices"]])
    polys = [Polygon(verts[c[4:]]) for c in gp["cell2d"]]
    area = np.array([p.area for p in polys])
    xc = np.array([c[1] for c in gp["cell2d"]]); yc = np.array([c[2] for c in gp["cell2d"]])
    return dict(gp=gp, dis=None, polys=polys, area=area, xc=xc, yc=yc, ncpl=gp["ncpl"], tree=STRtree(polys), poly=poly)


def locate(g, x, y):
    """Cell that contains the point; None if the point is outside the grid."""
    p = Point(x, y)
    hit = [int(i) for i in g["tree"].query(p) if g["polys"][int(i)].covers(p)]
    return hit[0] if hit else None


def river_cells(g, d):
    """Cells crossed by the river line: (cell, length in the cell, distance of the mid-point along the river)."""
    line = LineString(d["river"])
    out = []
    for i in g["tree"].query(line):
        seg = g["polys"][int(i)].intersection(line)
        if seg.length > 1e-6:
            parts = list(seg.geoms) if hasattr(seg, "geoms") else [seg]
            smid = sum(line.project(p.interpolate(0.5, normalized=True)) * p.length for p in parts) / seg.length
            out.append((int(i), float(seg.length), float(smid)))
    return sorted(out, key=lambda r: r[2]), line.length


def shore_cells(g, d):
    """Layer-1 cells on the lake shore with the length of shore line on their edge: (cell, length).
    Structured alternative: the active cells crossed by the shore line, lengths scaled to the full shore length."""
    line = LineString(d["shore"])
    out = [(int(i), float(g["polys"][int(i)].intersection(line).length)) for i in g["tree"].query(line)]
    out = sorted((n, s) for n, s in out if s > 1e-6)
    if g["dis"] is not None:
        f = line.length / sum(s for _, s in out)
        out = [(n, s * f) for n, s in out]
    return out, line.length


# ---------------------------------------------------------------- the whole workflow
def solve(variant=None, ws=None, keep=False):
    v = dict(DEFAULT)
    v.update(variant or {})
    ws = Path(ws) if ws is not None else scratch(TID, "ref")
    out, t0 = {}, time.time()
    d = read_inputs()
    wsf = ws / "gwf"; wsf.mkdir(parents=True, exist_ok=True)
    g = make_mesh(d, v, wsf)
    ncpl, nlay = g["ncpl"], 2
    out["_ncpl"] = ncpl
    out["_cell_area_mean_max"] = [float(g["area"].mean()), float(g["area"].max())]
    if g["dis"] is None:
        assert abs(g["area"].sum() - g["poly"].area) < 1e-6 * g["poly"].area, (g["area"].sum(), g["poly"].area)
    L = d["layers"]
    botm = [L[0]["bot"], L[1]["bot"]]
    assert len(L) == 2 and len(d["pts"]) == 1538 and len(d["wells"]) == 5
    assert abs(g["poly"].area - 15.7325e6) < 1.0 and abs(LineString(d["river"]).length - 6927.96) < 0.01

    # cellid helpers (DISV: (layer, cell); structured alternative: (layer, row, column))
    if g["dis"] is None:
        cid = lambda k, n: (k, int(n))
        unflat = lambda a: a.reshape(nlay, ncpl)
    else:
        nrow, ncol = g["dis"]["nrow"], g["dis"]["ncol"]
        cid = lambda k, n: (k, g["rc"][int(n)][0], g["rc"][int(n)][1])
        flat = np.array([i * ncol + j for i, j in g["rc"]])
        unflat = lambda a: a.reshape(nlay, nrow * ncol)[:, flat]

    # ---- the data problem: W-4 lies outside the basin; its x and y are interchanged
    wells = [dict(w) for w in d["wells"]]
    outside = [w["id"] for w in wells if not g["poly"].contains(Point(w["x"], w["y"]))]
    assert outside == ["W-4"], outside
    for w in wells:
        if w["id"] == "W-4":
            if v["w4"] == "swap":
                w["x"], w["y"] = w["y"], w["x"]
            elif v["w4"] == "nearest":
                k = int(np.argmin((g["xc"] - w["x"]) ** 2 + (g["yc"] - w["y"]) ** 2))
                w["x"], w["y"] = float(g["xc"][k]), float(g["yc"][k])
    if v["w4"] == "drop":
        wells = [w for w in wells if w["id"] != "W-4"]
    if v["w4"] == "swap":
        xy = np.array([(w["x"], w["y"]) for w in wells])
        assert np.allclose(np.diff(xy, axis=0), WELL_STEP)        # a straight line, 250 m from well to well
        riv_line = LineString(d["river"])
        assert all(abs(riv_line.distance(Point(*p)) - 260.44) < 0.01 for p in xy)   # about 260 m from the river
        assert abs(sum(w["q"] for w in wells) - 200.0) < 1e-9
    for w in wells:
        w["cell"] = locate(g, w["x"], w["y"])
        assert w["cell"] is not None
        assert botm[0] >= w["top"] > w["bot"] >= botm[1]          # the screens lie in layer 2
    wcells = [w["cell"] for w in wells]
    assert len(set(wcells)) == len(wcells)

    # ---- flow model
    sim = flopy.mf6.MFSimulation(sim_name="gwf", sim_ws=str(wsf), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=[1e-6, "STRICT"],
                         outer_maximum=300, inner_maximum=400, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON" if v["newton"] else None)
    if g["dis"] is None:
        gp = g["gp"]
        disargs = dict(nlay=nlay, ncpl=ncpl, nvert=gp["nvert"], top=TOP, botm=[np.full(ncpl, b) for b in botm],
                       vertices=gp["vertices"], cell2d=gp["cell2d"])
        flopy.mf6.ModflowGwfdisv(gwf, length_units="METERS", **disargs)
        grb = "gwf.disv.grb"
    else:
        idomain = np.zeros((nlay, nrow, ncol), dtype=int)
        for i, j in g["rc"]:
            idomain[:, i, j] = 1
        disargs = dict(nlay=nlay, top=TOP, botm=botm, idomain=idomain, **g["dis"])
        flopy.mf6.ModflowGwfdis(gwf, length_units="METERS", **disargs)
        grb = "gwf.dis.grb"
    flopy.mf6.ModflowGwfic(gwf, strt=62.0)
    angle1 = (90.0 - KMAX_AZIMUTH) if v["angle1"] is None else float(v["angle1"])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[v["icelltype1"], 0], k=[L[0]["kmax"] * DAY, L[1]["kmax"] * DAY],
                            k22=[L[0]["kmin"] * DAY, L[1]["kmin"] * DAY], angle1=[angle1, 0.0],
                            k33=[L[0]["kv"] * DAY, L[1]["kv"] * DAY], save_specific_discharge=True, save_saturation=True,
                            xt3doptions="XT3D" if v["xt3d"] else None)
    rech = RECH_MM_YR / 1000.0 / YEAR

    def with_aux(rows, val):
        return rows if val is None else [r + [float(val)] for r in rows]

    aux = lambda val: None if val is None else ["IFLOWFACE"]
    flopy.mf6.ModflowGwfrch(gwf, auxiliary=aux(v["iflow_rch"]),
                            stress_period_data=with_aux([[cid(0, n), rech] for n in range(ncpl)], v["iflow_rch"]))
    rc, rlen = river_cells(g, d)
    if g["dis"] is None:
        assert abs(sum(r[1] for r in rc) - rlen) < 1e-3, (sum(r[1] for r in rc), rlen)   # every metre of river is in a cell
    cond_per_m = RIV_BED_K * DAY * RIV_WIDTH / RIV_BED_THICK
    rows, rstage = [], {}
    for n, length, s in rc:
        stage = STAGE_UP + (STAGE_DOWN - STAGE_UP) * s / rlen
        length_used = length if v["riv_length"] else rlen / len(rc)
        rows.append([cid(0, n), stage, cond_per_m * length_used, stage - RIV_DEPTH])
        rstage[n] = stage
    flopy.mf6.ModflowGwfriv(gwf, auxiliary=aux(v["iflow_riv"]), stress_period_data=with_aux(rows, v["iflow_riv"]))
    scl, slen = shore_cells(g, d)
    assert abs(sum(s for _, s in scl) - slen) < 1e-3 and abs(slen - 2121.06) < 0.01   # every metre of shore is on a cell edge
    sc = [n for n, _ in scl]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[cid(0, n), LAKE_LEVEL, LAKE_COND_PER_M * s] for n, s in scl])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[cid(1, w["cell"]), -w["q"] * v["rate_factor"]] for w in wells])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    out["_t_gwf"] = run_mf6(wsf)

    head = unflat(flopy.utils.HeadFile(str(wsf / "gwf.hds")).get_data())
    cbc = flopy.utils.CellBudgetFile(str(wsf / "gwf.cbc"), precision="double")
    riv, ghb, wel, rch = (cbc.get_data(text=t)[0] for t in ("RIV", "GHB", "WEL", "RCH"))
    gain = float(-riv["q"][riv["q"] < 0].sum())        # groundwater discharge to the river, m3/d
    loss = float(riv["q"][riv["q"] > 0].sum())         # river water entering the aquifer, m3/d
    out["river_net_gain_m3_per_d"] = gain - loss
    out["_river_gross_gain_m3_per_d"], out["_river_loss_m3_per_d"] = gain, loss
    out["_q_lake"], out["_q_well"], out["_q_rch"] = float(ghb["q"].sum()), float(wel["q"].sum()), float(rch["q"].sum())
    out["_q_lake_in"] = float(ghb["q"][ghb["q"] > 0].sum())
    out["_head_shore_max"] = float(head[0, sc].max())
    out["_n_river_cells"], out["_n_shore_cells"] = len(rc), len(sc)
    out["_head_l1_min_max"] = [float(head[0].min()), float(head[0].max())]
    out["_sat_thickness_l1_min"] = float((head[0] - botm[0]).min())
    out["_head_wells_l2"] = [float(head[1, c]) for c in wcells]
    out["_l2_min_head_above_its_top"] = float((head[1] - botm[0]).min())
    out["_river_cells_head_below_bed"] = int(sum(head[0, n] < st - RIV_DEPTH for n, st in rstage.items()))
    lst = (wsf / "gwf.lst").read_text()
    i = lst.rfind("PERCENT DISCREPANCY")
    out["_budget_error_pct"] = float(lst[i:i + 80].split("=")[1].split()[0])

    if v["run_prt"]:
        wsp = ws / "prt"; wsp.mkdir(parents=True, exist_ok=True)
        simp = flopy.mf6.MFSimulation(sim_name="prt", sim_ws=str(wsp), exe_name=str(MF6))
        flopy.mf6.ModflowTdis(simp, time_units="DAYS", nper=1, perioddata=[(float(v["prt_perlen"]), 1, 1.0)])
        prt = flopy.mf6.ModflowPrt(simp, modelname="prt")
        izone = np.zeros((nlay, ncpl), dtype=int)
        izone[1, wcells] = 1          # the wells
        izone[0, sc] = 1              # the lake shore
        if g["dis"] is None:
            flopy.mf6.ModflowPrtdisv(prt, length_units="METERS", **disargs)
            zone_in = izone
        else:
            flopy.mf6.ModflowPrtdis(prt, length_units="METERS", **disargs)
            zone_in = np.zeros((nlay, nrow * ncol), dtype=int)
            zone_in[:, flat] = izone
            zone_in = zone_in.reshape(nlay, nrow, ncol)
        flopy.mf6.ModflowPrtmip(prt, porosity=[L[0]["por"], L[1]["por"]], izone=zone_in)
        pts = d["pts"]
        pcell = [locate(g, x, y) for x, y in pts]
        keep_pt = np.array([c is not None for c in pcell])
        assert keep_pt.all() or g["dis"] is not None      # (structured alternative: a few points fall in inactive cells)
        z = 1.0 if v["release"] == "localz1" else 0.5
        ids = np.where(keep_pt)[0]
        pdata = [(m, cid(0, pcell[i]), float(pts[i, 0]), float(pts[i, 1]), z) for m, i in enumerate(ids)]
        flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pdata), packagedata=pdata, perioddata={0: ["FIRST"]}, local_z=True,
                                extend_tracking=bool(v["extend"]), stop_at_weak_sink=(v["stop"] == "weak"),
                                istopzone=1 if v["stop"] == "zone" else None, exit_solve_tolerance=1e-5)
        flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.trk.csv", track_release=True, track_terminate=True)
        flopy.mf6.ModflowPrtfmi(prt, packagedata=[("GWFHEAD", str(wsf / "gwf.hds")), ("GWFBUDGET", str(wsf / "gwf.cbc")),
                                                  ("GWFGRID", str(wsf / grb))])
        flopy.mf6.ModflowEms(simp, pname="ems", filename="prt.ems")
        simp.write_simulation(silent=True)
        if v["prt_time_limit"]:
            import subprocess
            t1 = time.time()
            try:
                p = subprocess.run([str(MF6)], cwd=str(wsp), capture_output=True, text=True, timeout=float(v["prt_time_limit"]))
            except subprocess.TimeoutExpired:
                out["_prt_not_finished_after_s"] = float(v["prt_time_limit"])
                out["_wall_s"] = time.time() - t0
                return out
            assert "Normal termination" in p.stdout
            out["_t_prt"] = time.time() - t1
        else:
            out["_t_prt"] = run_mf6(wsp)
        import pandas as pd
        df = pd.read_csv(wsp / "prt.trk.csv")
        end = df[df.ireason == 3].set_index("irpt").sort_index()      # one termination record per particle
        assert len(end) == len(pdata) and end.index.is_unique, (len(end), len(pdata))
        tt = (end["t"] - end["trelease"]).to_numpy() / YEAR
        ncell_layer = ncpl if g["dis"] is None else nrow * ncol
        node = (end["icell"].to_numpy() - 1) % ncell_layer            # icell: node number over all layers, from 1
        if g["dis"] is not None:
            lookup = -np.ones(nrow * ncol, dtype=int); lookup[flat] = np.arange(ncpl)
            node = lookup[node]
        lay = end["ilay"].to_numpy() - 1
        status = end["istatus"].to_numpy()
        in_well = (lay == 1) & np.isin(node, wcells)
        in_lake = (lay == 0) & np.isin(node, sc)
        in_river = (lay == 0) & np.isin(node, [r[0] for r in rc]) & ~in_lake
        other = ~(in_well | in_lake | in_river)
        out["median_travel_time_yr"] = float(np.median(tt))
        out["fraction_older_50yr"] = float((tt > T_OLD).mean())
        out["wellfield_capture_fraction"] = float(in_well.mean())
        out["_n_points"] = len(pdata)
        out["_n_well_river_lake_other"] = [int(in_well.sum()), int(in_river.sum()), int(in_lake.sum()), int(other.sum())]
        out["_status_counts"] = {int(s): int((status == s).sum()) for s in np.unique(status)}
        out["_status_river"] = {int(s): int((status[in_river] == s).sum()) for s in np.unique(status[in_river])}
        out["_tt_pct_yr"] = [float(x) for x in np.percentile(tt, [5, 25, 50, 75, 95, 100])]
        out["_mean_tt_yr"] = float(tt.mean())
        out["_median_tt_well_yr"] = float(np.median(tt[in_well])) if in_well.any() else None
        out["_fraction_younger_10yr"] = float((tt < 10.0).mean())
        if keep:
            out["_particles"] = dict(tt=tt, in_well=in_well, in_river=in_river, in_lake=in_lake, status=status, ids=ids)
    out["_wall_s"] = time.time() - t0
    return out


KEYS = ["median_travel_time_yr", "fraction_older_50yr", "wellfield_capture_fraction", "river_net_gain_m3_per_d"]

if __name__ == "__main__":
    t0 = time.time()
    res = solve()
    ans = {k: res[k] for k in KEYS}
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    state = {k: val for k, val in res.items() if k.startswith("_")}
    state["_wall_s_script"] = time.time() - t0
    (HERE / "reference_state.json").write_text(json.dumps(state, indent=1, default=float))
    print(json.dumps(ans, indent=1))
    print(state)
    print(f"wall time {time.time() - t0:.1f} s")

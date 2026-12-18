"""Minimal evidence models for the two MF6 6.8.1 behaviours behind the mf6_behavior traps of XSS12. Writes mf6_evidence.txt.

A. Anisotropy on a Voronoi grid needs XT3D (strip below, and A0: a uniform gradient across a square, for which the
   exact head and the exact boundary flows are known everywhere).
   Strip 2000 m x 200 m, one confined layer of 10 m, K11 = 40 m/d, K22 = 10 m/d, ANGLE1 = 30 degrees, heads 10 m and 0 m
   at the two short ends, no flow across the long sides. Away from the ends the flow is forced along the strip, so the
   exact flow is Q = K1 K2 / (K1 sin^2 + K2 cos^2) x gradient x width x thickness = 22.857 x 0.005 x 200 x 10 = 228.6 m3/d.
   (for an infinitely long strip; the fixed heads at the ends of this one add about 2 %).
     A1  XT3D                    -> 234.2 m3/d on a coarse and on a four times finer mesh
     A2  no XT3D (MF6 default)   -> the conductance of every connection uses only the conductivity in the direction of
                                    that connection: 205 to 207 m3/d, 12 % below the XT3D value on both meshes (the
                                    error does not shrink with the cell size)
B. A river is an internal sink for PRT unless RIV carries IFLOWFACE.
   Strip 1000 m x 200 m, two confined layers of 10 m, K 10 m/d, heads 12 m (west end) and 10 m (east end) in both layers,
   a river across the strip at x = 500 m in layer 1 (stage 10.6 m). Two particles start at x = 100 m, one near the
   top of layer 1 and one in the middle of layer 2.
     B1  RIV with IFLOWFACE = -1 -> the shallow particle leaves at the river bed (top face, istatus 2), the deep one
                                    passes below the river and ends at the east boundary
     B2  no IFLOWFACE, default   -> the river cells are weak sinks; both particles are passed through them and end at
                                    the east boundary (in the basin model of the task such a run does not end at all:
                                    see traps/trap4_river_internal_sink.json)
     B3  no IFLOWFACE, STOP_AT_WEAK_SINK -> a particle stops in the first river cell it enters, wherever it is in the cell
"""
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import flopy
from shapely.geometry import LineString, Point, Polygon
from flopy.utils.triangle import Triangle
from flopy.utils.voronoi import VoronoiGrid

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import MF6, TRIANGLE, run_mf6, scratch, clean_binaries, DRAFT  # noqa: E402

HERE = Path(__file__).resolve().parent
LINES = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LINES.append(s)


def voronoi(ws, lx, ly, max_area):
    tri = Triangle(maximum_area=max_area, angle=30.0, model_ws=str(ws), exe_name=str(TRIANGLE))
    tri.add_polygon([(0.0, 0.0), (lx, 0.0), (lx, ly), (0.0, ly)])
    tri.build(verbose=False)
    gp = VoronoiGrid(tri).get_disv_gridprops()
    verts = np.array([(x, y) for _, x, y in gp["vertices"]])
    polys = [Polygon(verts[c[4:]]) for c in gp["cell2d"]]
    return gp, polys


def edge_cells(polys, line):
    return [i for i, p in enumerate(polys) if p.intersection(line).length > 1e-6]


# ------------------------------------------------------------------ A: anisotropy and XT3D
K1, K2, ANG, LX, LY, B = 40.0, 10.0, 30.0, 2000.0, 200.0, 10.0
s, c = np.sin(np.radians(ANG)), np.cos(np.radians(ANG))
q_exact = K1 * K2 / (K1 * s * s + K2 * c * c) * (10.0 / LX) * LY * B
say("A. anisotropic strip on a Voronoi grid: exact flow of an infinitely long strip %.1f m3/d" % q_exact)
for max_area in (400.0, 100.0):
    for xt3d in (True, False):
        ws = scratch("XSS12", "ev_A")
        gp, polys = voronoi(ws, LX, LY, max_area)
        sim = flopy.mf6.MFSimulation(sim_name="a", sim_ws=str(ws), exe_name=str(MF6))
        flopy.mf6.ModflowTdis(sim)
        flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=[1e-8, "STRICT"], linear_acceleration="BICGSTAB",
                             outer_maximum=100, inner_maximum=500)
        gwf = flopy.mf6.ModflowGwf(sim, modelname="a", save_flows=True)
        flopy.mf6.ModflowGwfdisv(gwf, nlay=1, ncpl=gp["ncpl"], nvert=gp["nvert"], top=B, botm=0.0, vertices=gp["vertices"], cell2d=gp["cell2d"])
        flopy.mf6.ModflowGwfic(gwf, strt=5.0)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K1, k22=K2, angle1=ANG, xt3doptions="XT3D" if xt3d else None)
        west = edge_cells(polys, LineString([(0, 0), (0, LY)])); east = edge_cells(polys, LineString([(LX, 0), (LX, LY)]))
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, n), 10.0] for n in west] + [[(0, n), 0.0] for n in east])
        flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="a.cbc", saverecord=[("BUDGET", "ALL")])
        sim.write_simulation(silent=True)
        run_mf6(ws)
        chd = flopy.utils.CellBudgetFile(str(ws / "a.cbc"), precision="double").get_data(text="CHD")[0]
        q = float(chd["q"][chd["q"] > 0].sum())
        if xt3d:
            q_xt3d = q
        say("   %5d cells, %-8s flow %7.1f m3/d  (%+.1f %% against the infinite strip%s)"
            % (gp["ncpl"], "XT3D" if xt3d else "no XT3D", q, 100 * (q / q_exact - 1),
               "" if xt3d else ", %+.1f %% against XT3D on the same mesh" % (100 * (q / q_xt3d - 1))))

# ------------------------------------------------------------------ A0: uniform gradient, exact solution known everywhere
# Square 1000 m x 1000 m, same K tensor, the exact linear head h = 10 - 0.005 x fixed in every boundary cell. The exact
# solution inside is the same plane; the exact boundary flows are Kxx 0.005 x 1000 x 10 through the west and east sides
# and Kxy 0.005 x 1000 x 10 through the south and north sides (Kxx = K1 cos^2 + K2 sin^2, Kxy = (K1 - K2) sin cos).
L0 = 1000.0
kxx, kxy = K1 * c * c + K2 * s * s, (K1 - K2) * s * c
say("A0. uniform gradient across an anisotropic square (Voronoi grid): exact inflow through the west side %.1f m3/d, "
    "exact flow through the south side %.1f m3/d (the listed flows are those of the fixed-head cells of each side without "
    "the corner cells and without what passes between neighbouring fixed-head cells, so they stay a little below these totals)"
    % (kxx * 0.005 * L0 * B, kxy * 0.005 * L0 * B))
for xt3d in (True, False):
    ws = scratch("XSS12", "ev_A")
    gp, polys = voronoi(ws, L0, L0, 800.0)
    sim = flopy.mf6.MFSimulation(sim_name="a", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-10, inner_dvclose=1e-11, rcloserecord=[1e-9, "STRICT"], linear_acceleration="BICGSTAB",
                         outer_maximum=100, inner_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="a", save_flows=True)
    flopy.mf6.ModflowGwfdisv(gwf, nlay=1, ncpl=gp["ncpl"], nvert=gp["nvert"], top=B, botm=0.0, vertices=gp["vertices"], cell2d=gp["cell2d"])
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K1, k22=K2, angle1=ANG, xt3doptions="XT3D" if xt3d else None)
    xc = np.array([r[1] for r in gp["cell2d"]]); yc = np.array([r[2] for r in gp["cell2d"]])
    sides = {"west": LineString([(0, 0), (0, L0)]), "east": LineString([(L0, 0), (L0, L0)]),
             "south": LineString([(0, 0), (L0, 0)]), "north": LineString([(0, L0), (L0, L0)])}
    bc = sorted(set(n for ln in sides.values() for n in edge_cells(polys, ln)))
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, n), 10.0 - 0.005 * xc[n]] for n in bc])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="a.hds", budget_filerecord="a.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    run_mf6(ws)
    head = flopy.utils.HeadFile(str(ws / "a.hds")).get_data().ravel()
    chd = flopy.utils.CellBudgetFile(str(ws / "a.cbc"), precision="double").get_data(text="CHD")[0]
    q = dict(zip(chd["node"] - 1, chd["q"]))
    corner = lambda n: (xc[n] in (0.0, L0)) and (yc[n] in (0.0, L0))
    flows = {k: sum(q[n] for n in edge_cells(polys, ln) if not corner(n)) for k, ln in sides.items()}
    say("   %-8s largest head error inside %.4f m; flow in through the west side %7.1f, out through the east %7.1f, south %+7.1f, north %+7.1f m3/d"
        % ("XT3D" if xt3d else "no XT3D", float(np.abs(head - (10.0 - 0.005 * xc)).max()), flows["west"], -flows["east"], flows["south"], flows["north"]))

# ------------------------------------------------------------------ B: river as internal sink
LX, LY, B = 1000.0, 200.0, 10.0
ws = scratch("XSS12", "ev_B_flow")
gp, polys = voronoi(ws, LX, LY, 600.0)
ncpl = gp["ncpl"]
west = edge_cells(polys, LineString([(0, 0), (0, LY)])); east = edge_cells(polys, LineString([(LX, 0), (LX, LY)]))
rivline = LineString([(500.0, 0.0), (500.0, LY)])
rivc = [(i, polys[i].intersection(rivline).length) for i in range(ncpl) if polys[i].intersection(rivline).length > 1e-6]


def cell_of(x, y):
    return [i for i, p in enumerate(polys) if p.covers(Point(x, y))][0]


def flow(iflowface):
    sim = flopy.mf6.MFSimulation(sim_name="b", sim_ws=str(ws), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=[1e-8, "STRICT"], linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="b", save_flows=True)
    disv = dict(nlay=2, ncpl=ncpl, nvert=gp["nvert"], top=2 * B, botm=[B, 0.0], vertices=gp["vertices"], cell2d=gp["cell2d"])
    flopy.mf6.ModflowGwfdisv(gwf, **disv)
    flopy.mf6.ModflowGwfic(gwf, strt=22.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, k33=1.0, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(k, n), 22.0] for k in (0, 1) for n in west] + [[(k, n), 20.0] for k in (0, 1) for n in east])
    rows = [[(0, n), 20.6, 2.0 * length, 19.0] for n, length in rivc]
    if iflowface is None:
        flopy.mf6.ModflowGwfriv(gwf, stress_period_data=rows)
    else:
        flopy.mf6.ModflowGwfriv(gwf, auxiliary=["IFLOWFACE"], stress_period_data=[r + [float(iflowface)] for r in rows])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="b.hds", budget_filerecord="b.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    run_mf6(ws)
    cbc = flopy.utils.CellBudgetFile(str(ws / "b.cbc"), precision="double")
    return disv, float(-cbc.get_data(text="RIV")[0]["q"].sum()), float(cbc.get_data(text="CHD")[0]["q"].clip(min=0).sum())


def track(disv, limit=60, **prp):
    wsp = scratch("XSS12", "ev_B_prt")
    sim = flopy.mf6.MFSimulation(sim_name="p", sim_ws=str(wsp), exe_name=str(MF6))
    flopy.mf6.ModflowTdis(sim)
    prt = flopy.mf6.ModflowPrt(sim, modelname="p")
    flopy.mf6.ModflowPrtdisv(prt, **disv)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.25)
    c0 = cell_of(100.0, 100.0)
    pts = [(0, (0, c0), 100.0, 100.0, 0.9), (1, (1, c0), 100.0, 100.0, 0.5)]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=2, packagedata=pts, perioddata={0: ["FIRST"]}, local_z=True, extend_tracking=True, **prp)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="p.trk.csv", track_release=True, track_terminate=True)
    flopy.mf6.ModflowPrtfmi(prt, packagedata=[("GWFHEAD", str(ws / "b.hds")), ("GWFBUDGET", str(ws / "b.cbc")), ("GWFGRID", str(ws / "b.disv.grb"))])
    flopy.mf6.ModflowEms(sim)
    sim.write_simulation(silent=True)
    t0 = time.time()
    try:
        p = subprocess.run([str(MF6)], cwd=str(wsp), capture_output=True, text=True, timeout=limit)
    except subprocess.TimeoutExpired:
        return "PRT run not finished after %d s" % limit
    assert "Normal termination" in p.stdout, p.stdout[-800:]
    df = pd.read_csv(wsp / "p.trk.csv")
    e = df[df.ireason == 3].set_index("irpt").sort_index()
    return "; ".join("%s particle: x = %6.1f m, z = %5.2f m, layer %d, t = %7.1f d, istatus %d" % (nm, r.x, r.z, r.ilay, r.t, r.istatus)
                     for nm, r in zip(("shallow", "deep"), e.itertuples())) + "  (%.1f s)" % (time.time() - t0)


say("B. river across a two-layer strip (Voronoi grid, %d cells per layer, %d river cells)" % (ncpl, len(rivc)))
disv, qriv, qin = flow(-1)
say("   inflow at the west end %.1f m3/d, of which the river takes %.1f m3/d" % (qin, qriv))
say("   B1 RIV IFLOWFACE = -1:            ", track(disv))
disv, qriv, qin = flow(None)
say("   B2 no IFLOWFACE, default:         ", track(disv))
say("   B3 no IFLOWFACE, STOP_AT_WEAK_SINK:", track(disv, stop_at_weak_sink=True))
(HERE / "mf6_evidence.txt").write_text("\n".join(LINES) + "\n")
for n in ("ev_A", "ev_B_flow", "ev_B_prt"):
    clean_binaries(DRAFT / "scratch" / "XSS12" / n)

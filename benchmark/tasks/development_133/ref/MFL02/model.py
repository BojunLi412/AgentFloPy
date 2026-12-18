"""MFL02 reference: steady capture of river water by a well in an unconfined valley aquifer (DISV Voronoi).

run(ws, maxarea=..., ...) -> dict
Trap switches: riv_as_ghb, capture_from_total, reach_len ('intersect' | 'cellsize'), confined
"""
import json, os
import flopy
import numpy as np
from flopy.utils.triangle import Triangle
from flopy.utils.voronoi import VoronoiGrid
from flopy.utils.gridintersect import GridIntersect
from shapely.geometry import LineString, Point

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
TRI = "/opt/agentflopy/envs/flopy/bin/triangle"
LX, LY = 2400.0, 1600.0
RIVER = [(0.0, 1300.0), (800.0, 1150.0), (1600.0, 1250.0), (2400.0, 1050.0)]
STAGE0, STAGE1 = 32.0, 29.0
WR, BR, KR = 12.0, 1.0, 0.05      # river width (m), bed thickness (m), bed K (m/d)
DEPTH = 0.5                       # water depth (m); rbot = stage - depth - bed thickness
K = 1.0e-4 * 86400.0
RCH = 0.250 / 365.0
WELL = (1300.0, 1000.0)
QW = 40.0 * 86.4                  # L/s -> m3/d
TOP, BOT = 40.0, 0.0
HW, HE = 31.0, 26.0


def build_grid(ws, maxarea, maxarea_fine):
    tri = Triangle(maximum_area=maxarea, angle=30, model_ws=os.path.join(ws, "tri"), exe_name=TRI)
    os.makedirs(os.path.join(ws, "tri"), exist_ok=True)
    tri.add_polygon([(0, 0), (LX, 0), (LX, LY), (0, LY)])
    # refinement zones: band around the river and a disc around the well
    from shapely.geometry import box
    band = LineString(RIVER).buffer(150.0).intersection(box(0, 0, LX, LY)).simplify(1.0)
    tri.add_polygon(list(band.exterior.coords)[:-1])
    tri.add_region((RIVER[1][0], RIVER[1][1] + 1.0), 1, maximum_area=maxarea_fine)
    disc = Point(WELL).buffer(200.0, quad_segs=16)
    tri.add_polygon(list(disc.exterior.coords)[:-1])
    tri.add_region((WELL[0] - 20.0, WELL[1] - 20.0), 2, maximum_area=maxarea_fine)
    # small triangle with a vertex at the well so that a Voronoi cell is centred exactly on it
    tri.add_polygon([WELL, (WELL[0] + 6.0, WELL[1]), (WELL[0], WELL[1] + 6.0)])
    tri.add_region((50.0, 50.0), 0, maximum_area=maxarea)
    tri.add_region((50.0, LY - 20.0), 3, maximum_area=maxarea)
    tri.build(verbose=False)
    vor = VoronoiGrid(tri)
    return vor.get_gridprops_vertexgrid()


def run(ws, maxarea=1000.0, maxarea_fine=80.0, riv_as_ghb=False, capture_from_total=False,
        reach_len="intersect", confined=False, pumping=True, _base=None):
    os.makedirs(ws, exist_ok=True)
    gp = build_grid(ws, maxarea, maxarea_fine)
    ncpl = gp["ncpl"]
    xc = np.array([c[1] for c in gp["cell2d"]])
    yc = np.array([c[2] for c in gp["cell2d"]])

    def solve(q, sub):
        w = os.path.join(ws, sub)
        sim = flopy.mf6.MFSimulation(sim_name="mfl02", sim_ws=w, exe_name=MF6)
        flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
        flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9,
                             linear_acceleration="bicgstab", outer_maximum=300, inner_maximum=300)
        gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="newton")
        dis = flopy.mf6.ModflowGwfdisv(gwf, nlay=1, ncpl=ncpl, nvert=len(gp["vertices"]), vertices=gp["vertices"],
                                       cell2d=gp["cell2d"], top=TOP, botm=BOT)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0 if confined else 1, k=K)
        flopy.mf6.ModflowGwfic(gwf, strt=30.0)
        flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH)
        # valley-fill underflow boundaries: fixed heads on the cells centred on the west and east edges
        chd = [[(0, int(i)), HW] for i in np.where(xc < 1e-6)[0]] + [[(0, int(i)), HE] for i in np.where(xc > LX - 1e-6)[0]]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
        # river reaches
        ix = GridIntersect(gwf.modelgrid)
        line = LineString(RIVER)
        res = ix.intersect(line, geo_dataframe=False)
        spd = []
        for r in res:
            cid = int(r["cellids"]) if np.ndim(r["cellids"]) == 0 else int(r["cellids"][0])
            geom = r["ixshapes"]
            ln = geom.length
            if ln <= 0:
                continue
            mid = geom.interpolate(0.5, normalized=True)
            s = line.project(mid) / line.length
            stage = STAGE0 + (STAGE1 - STAGE0) * s
            if reach_len == "cellsize":
                ln = np.sqrt(gwf.modelgrid.geo_dataframe.geometry.iloc[cid].area) if False else None
            spd.append([cid, ln, stage])
        if reach_len == "equal":
            ltot = sum(r[1] for r in spd)
            spd = [[c, ltot / len(spd), st] for c, _, st in spd]
        if reach_len == "cellsize":
            from shapely.geometry import Polygon
            verts = {v[0]: (v[1], v[2]) for v in gp["vertices"]}
            area = {}
            for c in gp["cell2d"]:
                area[c[0]] = Polygon([verts[v] for v in c[4:]]).area
            spd = [[c, np.sqrt(area[c]), st] for c, _, st in spd]
        # merge duplicate cells
        agg = {}
        for c, ln, st in spd:
            if c in agg:
                l0, s0 = agg[c]
                agg[c] = (l0 + ln, (s0 * l0 + st * ln) / (l0 + ln))
            else:
                agg[c] = (ln, st)
        rspd = []
        for c, (ln, st) in agg.items():
            cond = KR * WR * ln / BR
            if riv_as_ghb:
                rspd.append([(0, c), st, cond])
            else:
                rspd.append([(0, c), st, cond, st - DEPTH - BR])
        if riv_as_ghb:
            flopy.mf6.ModflowGwfghb(gwf, stress_period_data=rspd, pname="RIV")
        else:
            flopy.mf6.ModflowGwfriv(gwf, stress_period_data=rspd, pname="RIV")
        # well cell
        wc = int(np.argmin(np.hypot(xc - WELL[0], yc - WELL[1])))
        if q > 0:
            flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, wc), -q]])
        flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                               saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
        sim.write_simulation(silent=True)
        ok, _ = sim.run_simulation(silent=True)
        assert ok
        cbc = gwf.output.budget()
        txt = "GHB" if riv_as_ghb else "RIV"
        b = cbc.get_data(text=txt)[0]
        h = gwf.output.head().get_data().ravel()
        rnodes = [c for c in agg]
        hriv = h[rnodes]
        rb = np.array([agg[c][1] - DEPTH - BR for c in rnodes])
        ndisc = int((hriv < rb).sum())
        return float(b["q"].sum()), h, ndisc, len(rnodes)

    q0, h0, nd0, nr = solve(0.0, "nopump")
    q1, h1, nd1, _ = solve(QW, "pump")
    if capture_from_total:
        cf = -q1 / QW if q1 < 0 else q1 / QW
    else:
        cf = (q1 - q0) / QW
    wc = int(np.argmin(np.hypot(xc - WELL[0], yc - WELL[1])))
    return {"capture_fraction": float(cf), "river_net_to_aquifer_pumping_m3_per_d": float(q1),
            "_river_net_nopump": q0, "_ndisconnected": nd1, "_nreach": nr, "_ncpl": int(ncpl),
            "_dd_wellcell": float(h0[wc] - h1[wc])}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    print(ans)
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=2)

"""HFL08 reference: transient stream depletion by a well near a meandering river (DISV Voronoi).
Answers: time for depletion to reach 40% of the pumping rate, and the depletion fraction at day 180.

run(ws, maxarea, maxfine, nstp, ...) -> dict
Traps: iconvert0, single_run (depletion from the pumped run alone, relative to its start),
       reach_len='cellsize', coarse time steps
"""
import json, os
import flopy
import numpy as np
from flopy.utils.triangle import Triangle
from flopy.utils.voronoi import VoronoiGrid
from flopy.utils.gridintersect import GridIntersect
from shapely.geometry import LineString, Point, Polygon, box

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
TRI = "/opt/agentflopy/envs/flopy/bin/triangle"
LX, LY = 3000.0, 2000.0
RIVER = [(0.0, 1400.0), (600.0, 1250.0), (1100.0, 1450.0), (1600.0, 1200.0), (2200.0, 1350.0), (3000.0, 1150.0)]
STAGE0, STAGE1 = 21.0, 19.0
WR, BR, KR = 8.0, 0.5, 0.2          # channel width (m), bed thickness (m), bed K (m/d)
DEPTH = 1.0
K = 1.2e-4 * 86400.0
SY, SS = 0.18, 1.0e-5
TOP, BOT = 30.0, -10.0
RCH = 0.150 / 365.0
H_SOUTH = 23.0
WELL = (1500.0, 650.0)
Q = 30.0 * 86.4
T_END = 365.0


def grid(ws, maxarea, maxfine):
    os.makedirs(os.path.join(ws, "tri"), exist_ok=True)
    tri = Triangle(maximum_area=maxarea, angle=30, model_ws=os.path.join(ws, "tri"), exe_name=TRI)
    tri.add_polygon([(0, 0), (LX, 0), (LX, LY), (0, LY)])
    band = LineString(RIVER).buffer(120.0).intersection(box(0, 0, LX, LY)).simplify(1.0)
    tri.add_polygon(list(band.exterior.coords)[:-1])
    tri.add_region((RIVER[2][0], RIVER[2][1] + 1.0), 1, maximum_area=maxfine)
    disc = Point(WELL).buffer(150.0, quad_segs=16)
    tri.add_polygon(list(disc.exterior.coords)[:-1])
    tri.add_region((WELL[0] - 20.0, WELL[1] - 20.0), 2, maximum_area=maxfine)
    # small triangle with a vertex at the well so that a Voronoi cell is centred exactly on it
    tri.add_polygon([WELL, (WELL[0] + 6.0, WELL[1]), (WELL[0], WELL[1] + 6.0)])
    tri.add_region((20.0, 20.0), 0, maximum_area=maxarea)
    tri.add_region((20.0, LY - 20.0), 3, maximum_area=maxarea)
    tri.build(verbose=False)
    return VoronoiGrid(tri).get_gridprops_vertexgrid()


def run(ws, maxarea=3000.0, maxfine=100.0, nstp=365, tsmult=1.0, sp1_transient=False, iconvert0=False,
        single_run=False, reach_len="intersect"):
    gp = grid(ws, maxarea, maxfine)
    ncpl = gp["ncpl"]
    xc = np.array([c[1] for c in gp["cell2d"]]); yc = np.array([c[2] for c in gp["cell2d"]])
    verts = {v[0]: (v[1], v[2]) for v in gp["vertices"]}
    area = np.array([Polygon([verts[v] for v in c[4:]]).area for c in gp["cell2d"]])
    res = {}
    for tag, q in (("base", 0.0), ("pump", Q)):
        w = os.path.join(ws, tag)
        sim = flopy.mf6.MFSimulation(sim_name="hfl08", sim_ws=w, exe_name=MF6)
        flopy.mf6.ModflowTdis(sim, nper=2, time_units="days", perioddata=[(1.0, 1, 1.0), (T_END, nstp, tsmult)])
        flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-7, inner_dvclose=1e-8,
                             linear_acceleration="bicgstab", outer_maximum=200, inner_maximum=300)
        gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="newton")
        flopy.mf6.ModflowGwfdisv(gwf, nlay=1, ncpl=ncpl, nvert=len(gp["vertices"]), vertices=gp["vertices"],
                                 cell2d=gp["cell2d"], top=TOP, botm=BOT)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=K)
        sto_kw = dict(transient={0: True}) if sp1_transient else dict(steady_state={0: True}, transient={1: True})
        flopy.mf6.ModflowGwfsto(gwf, iconvert=0 if iconvert0 else 1, sy=SY, ss=SS, **sto_kw)
        flopy.mf6.ModflowGwfic(gwf, strt=21.0)
        flopy.mf6.ModflowGwfrcha(gwf, recharge={0: RCH, 1: 0.0})     # dry season: no recharge after t = 0
        south = np.where(yc < 1e-6)[0]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, int(i)), H_SOUTH] for i in south])
        ix = GridIntersect(gwf.modelgrid)
        line = LineString(RIVER)
        agg = {}
        for r in ix.intersect(line, geo_dataframe=False):
            cid = int(r["cellids"]) if np.ndim(r["cellids"]) == 0 else int(r["cellids"][0])
            g = r["ixshapes"]
            if g.length <= 0:
                continue
            s = line.project(g.interpolate(0.5, normalized=True)) / line.length
            st = STAGE0 + (STAGE1 - STAGE0) * s
            if cid in agg:
                l0, s0 = agg[cid]; agg[cid] = (l0 + g.length, (s0 * l0 + st * g.length) / (l0 + g.length))
            else:
                agg[cid] = (g.length, st)
        rspd = []
        for c, (ln, st) in agg.items():
            L = np.sqrt(area[c]) if reach_len == "cellsize" else ln
            rspd.append([(0, c), st, KR * WR * L / BR, st - DEPTH - BR])
        flopy.mf6.ModflowGwfriv(gwf, stress_period_data=rspd)
        wc = int(np.argmin(np.hypot(xc - WELL[0], yc - WELL[1])))
        if q > 0:
            flopy.mf6.ModflowGwfwel(gwf, stress_period_data={1: [[(0, wc), -q]]})
        flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")])
        sim.write_simulation(silent=True)
        ok, _ = sim.run_simulation(silent=True)
        assert ok, tag
        cbc = gwf.output.budget()
        times = np.array(cbc.get_times())
        qr = np.array([cbc.get_data(text="RIV", totim=t)[0]["q"].sum() for t in times])   # >0 = river -> aquifer
        res[tag] = (times, qr)
    t, q1 = res["pump"]
    _, q0 = res["base"]
    if single_run:
        dep = (q1[1:] - q1[0]) / Q          # change from the pre-pumping value of the pumped run only
    else:
        dep = (q1[1:] - q0[1:]) / Q
    tt = t[1:] - 1.0
    k = int(np.argmax(dep >= 0.4))
    if dep[k] < 0.4:
        t40 = float("nan")
    else:
        tp, dp = (0.0, 0.0) if k == 0 else (tt[k - 1], dep[k - 1])
        t40 = float(tp + (0.4 - dp) / (dep[k] - dp) * (tt[k] - tp))
    return {"t40_days": t40, "depletion_fraction_180d": float(np.interp(180.0, tt, dep)),
            "_ncpl": int(ncpl), "_nriv": len(agg), "_q0_start": float(q0[0])}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    print(ans)
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=2)

"""EPT03 reference: radial travel time to a pumping well on a Voronoi DISV grid (GWF-PRT, one simulation).

24 particles released 100 m from the well at 15-degree spacing; answer = mean arrival time at the well cell.
"""
import json, os
import numpy as np, pandas as pd, flopy
from flopy.utils.triangle import Triangle
from flopy.utils.voronoi import VoronoiGrid
from shapely.geometry import Point, Polygon

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
TRI = "/opt/agentflopy/envs/flopy/bin/triangle"
HERE = os.path.dirname(os.path.abspath(__file__))
R = 300.0


def make_grid(ws, a_in=1.0, a_mid=20.0, a_out=300.0):
    os.makedirs(ws, exist_ok=True)
    def circle(r, n):
        th = np.linspace(0, 2 * np.pi, n + 1)[:-1]
        return [(r * np.cos(t), r * np.sin(t)) for t in th]
    tri = Triangle(angle=30, model_ws=ws, exe_name=TRI)
    tri.add_polygon(circle(R, 180))
    tri.add_polygon(circle(10.0, 40))
    tri.add_polygon(circle(60.0, 120))
    tri.add_region((0.0, 0.0), 1, maximum_area=a_in)
    tri.add_region((30.0, 0.0), 2, maximum_area=a_mid)
    tri.add_region((150.0, 0.0), 3, maximum_area=a_out)
    tri.build(verbose=False)
    return VoronoiGrid(tri)


def build_run(ws, q_m3d=-12.0 * 86.4, por=0.25, a_in=1.0, a_mid=20.0, a_out=300.0, nrel=24):
    vor = make_grid(os.path.join(ws, "grid"), a_in, a_mid, a_out)
    gp = vor.get_disv_gridprops()
    ncpl = gp["ncpl"]
    verts = np.array([v[1:3] for v in gp["vertices"]])
    polys = [Polygon(verts[c[4:]]) for c in gp["cell2d"]]
    sim = flopy.mf6.MFSimulation(sim_name="ept03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    dis = dict(nlay=1, top=15.0, botm=0.0, **gp)
    flopy.mf6.ModflowGwfdisv(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=20.0, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    outer = [i for i, p in enumerate(polys) if np.hypot(*np.array(p.exterior.coords).T).max() > R - 0.5]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, i), 50.0) for i in outer])
    iw = [i for i, p in enumerate(polys) if p.contains(Point(0.0, 0.0))][0]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, iw), q_m3d)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    ims = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-9, inner_dvclose=1e-10)
    sim.register_solution_package(ims, ["gwf"])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    flopy.mf6.ModflowPrtdisv(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=por)
    pts = []
    for k, a in enumerate(np.arange(nrel) * 360.0 / nrel):
        x0, y0 = 100.0 * np.cos(np.deg2rad(a)), 100.0 * np.sin(np.deg2rad(a))
        ic = [i for i, p in enumerate(polys) if p.contains(Point(x0, y0))][0]
        pts.append((k, (0, ic), x0, y0, 7.5))
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, perioddata={0: ["FIRST"]},
                            exit_solve_tolerance=1e-6, extend_tracking=True)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv")
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "prt.csv"))
    term = df[df.ireason == 3]
    assert (term.icell == iw + 1).all()
    tt = term.t - term.trelease
    info = {"ncpl": ncpl, "well_cell_area": polys[iw].area, "min": tt.min(), "max": tt.max()}
    return {"mean_travel_time_d": float(tt.mean())}, info


if __name__ == "__main__":
    ans, info = build_run(os.path.join(HERE, "ws"))
    print(ans, info)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)

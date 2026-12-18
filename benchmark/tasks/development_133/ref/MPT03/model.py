"""MPT03 reference: landfill leachate particles discharging to a creek, quadtree DISV grid (gridgen),
creek cells as stop zone, supply well across the creek (GWF-PRT in one simulation).
grid="dis" runs the alternative uniform 12.5 m DIS grid."""
import json, os, warnings
import numpy as np, pandas as pd, flopy
from flopy.utils.gridgen import Gridgen
from shapely.geometry import Point, Polygon, LineString

warnings.filterwarnings("ignore")
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
GG = "/opt/agentflopy/envs/flopy/bin/gridgen"
HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25
GPM = 0.003785411784 * 1440.0
Lx, Ly = 1500.0, 1000.0
XCR = 806.25  # creek centreline x (m)
P = dict(k=18.0, por=0.30, rch_in=4.0, hw=34.0, he=27.5, st_n=28.5, st_s=30.0, bed_k=0.3, bed_w=6.0, bed_t=0.5,
         q_gpm=400.0, xw=906.25, yw=506.25, y_spring=500.0)


def make_grid(ws, grid, base=50.0, level=2):
    if grid == "dis":
        d = base / 2 ** level
        sg = flopy.discretization.StructuredGrid(delr=np.full(int(Lx / d), d), delc=np.full(int(Ly / d), d),
                                                 top=np.full((int(Ly / d), int(Lx / d)), 20.0),
                                                 botm=np.zeros((1, int(Ly / d), int(Lx / d))))
        gp = None
        verts = []
        return sg, None
    os.makedirs(ws, exist_ok=True)
    ms = flopy.modflow.Modflow(model_ws=ws)
    flopy.modflow.ModflowDis(ms, nlay=1, nrow=int(Ly / base), ncol=int(Lx / base), delr=base, delc=base,
                             top=20.0, botm=0.0)
    g = Gridgen(ms.modelgrid, model_ws=ws, exe_name=GG)
    g.add_refinement_features([[[(700, 0), (1100, 0), (1100, Ly), (700, Ly), (700, 0)]]], "polygon", level, [0])
    g.build(verbose=False)
    return g, g.get_gridprops_disv()


def build_run(ws, grid="disv", stopzone=True, stop_weak=False, inch=0.0254, stage_mode="linear",
              width_mode="bed", level=2, bc="drn", nlat=(8, 24), **kw):
    p = dict(P, **kw)
    sim = flopy.mf6.MFSimulation(sim_name="mpt03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    if grid == "disv":
        g, gp = make_grid(os.path.join(ws, "gridgen"), grid, level=level)
        verts = np.array([v[1:3] for v in gp["vertices"]])
        polys = [Polygon(verts[c[4:]]) for c in gp["cell2d"]]
        ncell = gp["ncpl"]
        gp = {k: v for k, v in gp.items() if k in ("ncpl", "nvert", "vertices", "cell2d")}
        dis = dict(nlay=1, top=20.0, botm=0.0, **gp)
        flopy.mf6.ModflowGwfdisv(gwf, **dis)
        cid = lambda i: (0, i)
    else:
        d = 50.0 / 2 ** level
        ncol, nrow = int(Lx / d), int(Ly / d)
        polys = []
        for i in range(nrow):
            for j in range(ncol):
                x0, y1 = j * d, Ly - i * d
                polys.append(Polygon([(x0, y1), (x0 + d, y1), (x0 + d, y1 - d), (x0, y1 - d)]))
        ncell = nrow * ncol
        dis = dict(nlay=1, nrow=nrow, ncol=ncol, delr=d, delc=d, top=20.0, botm=0.0)
        flopy.mf6.ModflowGwfdis(gwf, **dis)
        cid = lambda n: (0, n // ncol, n % ncol)
    bnds = np.array([pl.bounds for pl in polys])  # xmin, ymin, xmax, ymax
    find = lambda x, y: [i for i in range(ncell) if bnds[i, 0] <= x < bnds[i, 2] and bnds[i, 1] <= y < bnds[i, 3]][0]
    flopy.mf6.ModflowGwfnpf(gwf, k=p["k"], icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=30.0)
    west = [i for i in range(ncell) if bnds[i, 0] < 1e-6]
    east = [i for i in range(ncell) if bnds[i, 2] > Lx - 1e-6]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[(cid(i), p["hw"]) for i in west] + [(cid(i), p["he"]) for i in east])
    creek = [i for i in range(ncell) if bnds[i, 0] <= XCR < bnds[i, 2] and bnds[i, 3] > p["y_spring"] + 1e-6]
    rspd = []
    for i in creek:
        yc = 0.5 * (bnds[i, 1] + bnds[i, 3])
        L = bnds[i, 3] - bnds[i, 1]
        if stage_mode == "linear":
            st = p["st_s"] + (p["st_n"] - p["st_s"]) * (yc - p["y_spring"]) / (Ly - p["y_spring"])
        else:
            st = 0.5 * (p["st_n"] + p["st_s"])
        w = p["bed_w"] if width_mode == "bed" else (bnds[i, 2] - bnds[i, 0])
        L = min(bnds[i, 3], Ly) - max(bnds[i, 1], p["y_spring"])
        c = p["bed_k"] * w * L / p["bed_t"]
        rspd.append((cid(i), st, c, st - 1.0) if bc == "riv" else (cid(i), st, c))
    (flopy.mf6.ModflowGwfriv if bc == "riv" else flopy.mf6.ModflowGwfdrn)(gwf, stress_period_data=rspd)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=p["rch_in"] * inch / YR) if grid == "dis" else \
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[(cid(i), p["rch_in"] * inch / YR) for i in range(ncell)])
    iw = find(p["xw"], p["yw"])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(cid(iw), -p["q_gpm"] * GPM)])
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-8, inner_dvclose=1e-9,
                               linear_acceleration="BICGSTAB")
    sim.register_solution_package(ims, ["gwf"])
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    (flopy.mf6.ModflowPrtdisv if grid == "disv" else flopy.mf6.ModflowPrtdis)(prt, **dis)
    iz = np.zeros(ncell, dtype=int)
    iz[creek] = 1
    flopy.mf6.ModflowPrtmip(prt, porosity=p["por"], izone=iz if grid == "disv" else iz.reshape(1, dis["nrow"], dis["ncol"]))
    nx, ny = nlat
    xs = 250.0 + 200.0 / nx * (np.arange(nx) + 0.5)
    ys = 350.0 + 300.0 / ny * (np.arange(ny) + 0.5)
    pts = [(n, cid(find(x, y)), x, y, 10.0) for n, (y, x) in enumerate((y, x) for y in ys for x in xs)]
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, perioddata={0: ["FIRST"]},
                            exit_solve_tolerance=1e-6, extend_tracking=True,
                            istopzone=1 if stopzone else 0, stop_at_weak_sink=stop_weak)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv")
    flopy.mf6.ModflowPrtfmi(prt)
    flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt")
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, ["prt"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    df = pd.read_csv(os.path.join(ws, "prt.csv"))
    term = df[df.ireason == 3].drop_duplicates("irpt", keep="last").set_index("irpt")
    creek1 = set(np.array(creek) + 1)
    tocreek = term.icell.isin(creek1)
    tt = (term.t - term.trelease)[tocreek] / YR
    ans = {"frac_to_creek": float(tocreek.mean()), "median_travel_time_creek_yr": float(np.median(tt))}
    info = {"ncell": ncell, "status": {int(a): int(b) for a, b in term.istatus.value_counts().items()},
            "frac_well": float((term.icell == iw + 1).mean()), "n": len(term)}
    return ans, info


if __name__ == "__main__":
    ans, info = build_run(os.path.join(HERE, "ws"))
    print(ans, info)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)

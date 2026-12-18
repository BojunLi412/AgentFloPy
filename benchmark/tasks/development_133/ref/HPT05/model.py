"""HPT05 reference: riverbank-filtration well on a 2-layer quadtree DISV grid.
(a) fraction of pumped water that is river water: steady GWT run (river water C=1 via RIV auxiliary + SSM,
    land-side boundary C=0), GWF-GWT in one simulation; flow-weighted concentration of the well.
(b) fastest river-to-well travel time: PRT (FMI from the flow run) with one particle on the riverbed (top face of
    each river cell, RIV flow assigned to IFLOWFACE -1) per river cell; minimum arrival time at the well cell."""
import json, os, warnings
import numpy as np, pandas as pd, flopy
from flopy.utils.gridgen import Gridgen
from shapely.geometry import Polygon

warnings.filterwarnings("ignore")
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
GG = "/opt/agentflopy/envs/flopy/bin/gridgen"
HERE = os.path.dirname(os.path.abspath(__file__))
FT = 0.3048
Lx, Ly = 1200.0, 800.0
TOP, BOTM = 18.5, [8.0, 0.0]
P = dict(k=[35.0, 70.0], kv=[3.5, 7.0], por=[0.28, 0.25], h_south=21.0, stage=20.0, rbot=18.5,
         bed_k_ftd=1.0, bed_t=0.6, river_y=740.0, q=4000.0, xw=605.0, yw=605.0, wlay=1)


def grid(ws, kind="disv", level=2):
    if kind == "dis":
        d = 40.0 / 2 ** level
        ncol, nrow = int(Lx / d), int(Ly / d)
        polys = [Polygon([(j * d, Ly - i * d), ((j + 1) * d, Ly - i * d), ((j + 1) * d, Ly - (i + 1) * d), (j * d, Ly - (i + 1) * d)])
                 for i in range(nrow) for j in range(ncol)]
        return dict(nrow=nrow, ncol=ncol, delr=d, delc=d), polys
    os.makedirs(ws, exist_ok=True)
    ms = flopy.modflow.Modflow(model_ws=ws)
    flopy.modflow.ModflowDis(ms, nlay=2, nrow=int(Ly / 40), ncol=int(Lx / 40), delr=40.0, delc=40.0, top=TOP, botm=BOTM)
    g = Gridgen(ms.modelgrid, model_ws=ws, exe_name=GG)
    g.add_refinement_features([[[(0, 680), (Lx, 680), (Lx, Ly), (0, Ly), (0, 680)]]], "polygon", level, [0, 1])
    g.add_refinement_features([[[(450, 450), (750, 450), (750, 760), (450, 760), (450, 450)]]], "polygon", level, [0, 1])
    g.build(verbose=False)
    gp = g.get_gridprops_disv()
    gp = {k: v for k, v in gp.items() if k in ("ncpl", "nvert", "vertices", "cell2d")}
    verts = np.array([v[1:3] for v in gp["vertices"]])
    polys = [Polygon(verts[c[4:]]) for c in gp["cell2d"]]
    return gp, polys


def build_run(ws, kind="disv", level=2, ssm=True, ft=FT, iflowface=True, wlay=None, por_scale=1.0,
              gwt_perlen=1.0e5, gwt_nstp=1, **kw):
    p = dict(P, **kw)
    wlay = p["wlay"] if wlay is None else wlay
    gp, polys = grid(os.path.join(ws, "gridgen"), kind, level)
    n2 = len(polys)
    b = np.array([pl.bounds for pl in polys])
    cid = (lambda l, n: (l, n)) if kind == "disv" else (lambda l, n: (l, n // gp["ncol"], n % gp["ncol"]))
    find = lambda x, y: [i for i in range(n2) if b[i, 0] <= x < b[i, 2] and b[i, 1] <= y < b[i, 3]][0]
    dis = dict(nlay=2, top=TOP, botm=BOTM, **gp)
    DIS = flopy.mf6.ModflowGwfdisv if kind == "disv" else flopy.mf6.ModflowGwfdis
    river = [i for i in range(n2) if b[i, 3] > p["river_y"] + 1e-6]
    south = [i for i in range(n2) if b[i, 1] < 1e-6]
    iw = find(p["xw"], p["yw"])
    # ---------------- flow + transport (one simulation) ----------------
    fws = os.path.join(ws, "flow")
    sim = flopy.mf6.MFSimulation(sim_name="flow", sim_ws=fws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(gwt_perlen, gwt_nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    DIS(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=p["k"], k33=p["kv"], icelltype=0, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=21.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[(cid(l, i), p["h_south"], 0.0) for l in range(2) for i in south],
                            auxiliary=["CONCENTRATION"], pname="chd")
    rspd = []
    for i in river:
        area = polys[i].intersection(Polygon([(0, p["river_y"]), (Lx, p["river_y"]), (Lx, Ly), (0, Ly)])).area
        cond = p["bed_k_ftd"] * ft * area / p["bed_t"]
        rspd.append((cid(0, i), p["stage"], cond, p["rbot"], 1.0) + ((-1,) if iflowface else ()))
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=rspd, pname="riv",
                            auxiliary=["CONCENTRATION"] + (["IFLOWFACE"] if iflowface else []))
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(cid(wlay, iw), -p["q"], 0.0)], auxiliary=["CONCENTRATION"], pname="wel")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    ims = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-9, inner_dvclose=1e-10,
                               linear_acceleration="BICGSTAB", filename="flow.ims")
    sim.register_solution_package(ims, ["gwf"])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    (flopy.mf6.ModflowGwtdisv if kind == "disv" else flopy.mf6.ModflowGwtdis)(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="UPSTREAM")
    flopy.mf6.ModflowGwtmst(gwt, porosity=p["por"])
    srcs = [("riv", "AUX", "CONCENTRATION"), ("chd", "AUX", "CONCENTRATION")] if ssm else [("chd", "AUX", "CONCENTRATION")]
    flopy.mf6.ModflowGwtssm(gwt, sources=srcs)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")])
    imst = flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-10, inner_dvclose=1e-11,
                                linear_acceleration="BICGSTAB", filename="gwt.ims")
    sim.register_solution_package(imst, ["gwt"])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    conc = flopy.utils.HeadFile(os.path.join(fws, "gwt.ucn"), text="CONCENTRATION").get_alldata()[-1].ravel()
    cw = float(conc[wlay * n2 + iw])  # steady state, the well extracts at the cell concentration
    # ---------------- PRT via FMI ----------------
    pws = os.path.join(ws, "track")
    s2 = flopy.mf6.MFSimulation(sim_name="track", sim_ws=pws, exe_name=MF6)
    flopy.mf6.ModflowTdis(s2, nper=1, perioddata=[(gwt_perlen, gwt_nstp, 1.0)])
    prt = flopy.mf6.ModflowPrt(s2, modelname="prt")
    (flopy.mf6.ModflowPrtdisv if kind == "disv" else flopy.mf6.ModflowPrtdis)(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=[x * por_scale for x in p["por"]])
    pts = []
    for i in river:
        c = polys[i].intersection(Polygon([(0, p["river_y"]), (Lx, p["river_y"]), (Lx, Ly), (0, Ly)])).centroid
        pts.append((len(pts), cid(0, i), c.x, c.y, TOP))
    flopy.mf6.ModflowPrtprp(prt, nreleasepts=len(pts), packagedata=pts, perioddata={0: ["FIRST"]},
                            exit_solve_tolerance=1e-6, extend_tracking=True, stop_at_weak_sink=True)
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord="prt.csv", track_release=False, track_exit=True, track_terminate=True)
    flopy.mf6.ModflowPrtfmi(prt, packagedata=[("GWFHEAD", "../flow/gwf.hds"), ("GWFBUDGET", "../flow/gwf.cbc")])
    ems = flopy.mf6.ModflowEms(s2)
    s2.register_solution_package(ems, ["prt"])
    s2.write_simulation(silent=True)
    assert s2.run_simulation(silent=True)[0]
    df = pd.read_csv(os.path.join(pws, "prt.csv"))
    wnode = wlay * n2 + iw + 1
    arr = df[df.icell == wnode].groupby("irpt").t.min()
    ans = {"river_fraction": cw, "min_travel_time_d": float(arr.min())}
    info = {"ncpl": n2, "nriver": len(river), "n_captured": int(len(arr)),
            "median_capt_d": float(arr.median())}
    return ans, info


if __name__ == "__main__":
    ans, info = build_run(os.path.join(HERE, "ws"))
    print(ans, info)
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)

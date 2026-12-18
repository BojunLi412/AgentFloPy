"""MFL08 reference: 3-layer DISV model, clay aquitard with an erosional window (IDOMAIN = -1 pass-through).

run(ws, maxarea=..., window="passthrough"|"inactive"|"fill_upper"|"fill_lower", kv_trap=None)
  window="inactive" : trap - window cells of the clay layer given IDOMAIN = 0 (blocks vertical flow)
  kv_trap="1/c"     : trap - clay Kv = 1/c instead of b/c
Outputs: steady drawdown at the wetland (layer 1) and the downward flow through the window with pumping.
"""
import json, os
import flopy
import numpy as np
from flopy.utils.triangle import Triangle
from flopy.utils.voronoi import VoronoiGrid
from shapely.geometry import Point
from scipy.interpolate import LinearNDInterpolator

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
TRI = "/opt/agentflopy/envs/flopy/bin/triangle"
LX, LY = 3000.0, 2000.0
WIN_C, WIN_R = (1800.0, 1200.0), 200.0
WELL = (2000.0, 800.0)
WET = (1500.0, 1300.0)
Q = 1500.0
RCH = 0.200 / 365.0
TOPS = [40.0, 20.0, 15.0, -25.0]
KH = [10.0, 0.05, 25.0]
C_CLAY = 20000.0                  # hydraulic resistance (d)
H_LAKE = 25.0


def grid(ws, maxarea, maxfine):
    os.makedirs(os.path.join(ws, "tri"), exist_ok=True)
    tri = Triangle(maximum_area=maxarea, angle=30, model_ws=os.path.join(ws, "tri"), exe_name=TRI)
    tri.add_polygon([(0, 0), (LX, 0), (LX, LY), (0, LY)])
    win = Point(WIN_C).buffer(WIN_R, quad_segs=32)
    tri.add_polygon(list(win.exterior.coords)[:-1])
    tri.add_region(WIN_C, 1, maximum_area=maxfine)
    # refinement band around the window and well
    big = Point(((WIN_C[0] + WELL[0]) / 2, (WIN_C[1] + WELL[1]) / 2)).buffer(450.0, quad_segs=32)
    ring = big.difference(win)
    tri.add_polygon(list(big.exterior.coords)[:-1])
    tri.add_region((WELL[0] - 20.0, WELL[1] - 20.0), 2, maximum_area=maxfine)
    # small triangle with a vertex at the well so that a Voronoi cell is centred exactly on it
    tri.add_polygon([WELL, (WELL[0] + 6.0, WELL[1]), (WELL[0], WELL[1] + 6.0)])
    tri.add_region((10.0, 10.0), 0, maximum_area=maxarea)
    tri.build(verbose=False)
    return VoronoiGrid(tri).get_gridprops_vertexgrid()


def run(ws, maxarea=5000.0, maxfine=300.0, window="passthrough", kv_trap=None, pumping=True):
    gp = grid(ws, maxarea, maxfine)
    ncpl = gp["ncpl"]
    xc = np.array([c[1] for c in gp["cell2d"]]); yc = np.array([c[2] for c in gp["cell2d"]])
    inwin = np.hypot(xc - WIN_C[0], yc - WIN_C[1]) < WIN_R
    idom = np.ones((3, ncpl), dtype=int)
    idom[1, inwin] = {"passthrough": -1, "inactive": 0}.get(window, 1)
    b_clay = TOPS[1] - TOPS[2]
    kv_clay = b_clay / C_CLAY if kv_trap is None else 1.0 / C_CLAY
    res = {}
    for tag, q in (("nopump", 0.0), ("pump", Q)):
        w = os.path.join(ws, tag)
        sim = flopy.mf6.MFSimulation(sim_name="mfl08", sim_ws=w, exe_name=MF6)
        flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
        flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9,
                             linear_acceleration="bicgstab", outer_maximum=300, inner_maximum=500)
        gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="newton")
        flopy.mf6.ModflowGwfdisv(gwf, nlay=3, ncpl=ncpl, nvert=len(gp["vertices"]), vertices=gp["vertices"],
                                 cell2d=gp["cell2d"], top=TOPS[0], botm=TOPS[1:], idomain=idom)
        kh = np.array([np.full(ncpl, KH[0]), np.full(ncpl, KH[1]), np.full(ncpl, KH[2])])
        kv = np.array([np.full(ncpl, 1.0), np.full(ncpl, kv_clay), np.full(ncpl, 2.5)])
        if window == "fill_upper":            # window cells of layer 2 active, filled with upper sand
            kh[1, inwin], kv[1, inwin] = KH[0], 1.0
        elif window == "fill_lower":
            kh[1, inwin], kv[1, inwin] = KH[2], 2.5
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=kh, k33=kv, save_flows=True)
        flopy.mf6.ModflowGwfic(gwf, strt=30.0)
        west = np.where(xc < 1e-6)[0]
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(k, int(i)), H_LAKE] for k in (0, 2) for i in west])
        flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH)
        wc = int(np.argmin(np.hypot(xc - WELL[0], yc - WELL[1])))
        if q > 0:
            flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(2, wc), -q]])
        flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                               saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
        sim.write_simulation(silent=True)
        ok, _ = sim.run_simulation(silent=True)
        assert ok, tag
        h = gwf.output.head().get_data()
        # downward flow layer1 -> layer3 through window cells (pass-through connection 1 <-> 3)
        fja = gwf.output.budget().get_data(text="FLOW-JA-FACE")[0][0, 0, :]
        grb = flopy.mf6.utils.MfGrdFile(os.path.join(w, "gwf.disv.grb"))
        ia, ja = grb.ia, grb.ja
        down = 0.0
        for c in np.where(inwin)[0]:
            n = c                       # layer-1 node (0-based)
            for p in range(ia[n] + 1, ia[n + 1]):
                m = ja[p]
                if m >= ncpl and m % ncpl == c:      # vertical neighbour below (layer 2, or layer 3 via pass-through)
                    down += -fja[p]                  # flow-ja-face > 0 = into n
        res[tag] = (h, down)
    f0 = LinearNDInterpolator(np.c_[xc, yc], res["nopump"][0][0].ravel())
    f1 = LinearNDInterpolator(np.c_[xc, yc], res["pump"][0][0].ravel())
    return {"dd_wetland_m": float(f0(*WET) - f1(*WET)), "window_down_flow_m3_per_d": float(res["pump"][1]),
            "_window_down_nopump": float(res["nopump"][1]), "_ncpl": int(ncpl), "_nwin": int(inwin.sum())}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    print(ans)
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=2)

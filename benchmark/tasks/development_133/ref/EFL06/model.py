"""EFL06 reference: freshwater mound on a circular island, unconfined, DISV Voronoi grid.

run(ws, maxarea=400.0, nseg=128, confined=False)
"""
import json, os, shutil
import flopy
import numpy as np
from flopy.utils.triangle import Triangle
from flopy.utils.voronoi import VoronoiGrid
from scipy.interpolate import LinearNDInterpolator

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
TRI = "/opt/agentflopy/envs/flopy/bin/triangle"
R0 = 1200.0
K = 1.736e-4 * 86400.0          # m/s -> m/d (15.0 m/d)
RCH = 10.0 * 0.0254 / 365.0     # in/yr -> m/d
BOT = -10.0


def run(ws, maxarea=400.0, nseg=128, confined=False):
    os.makedirs(ws, exist_ok=True)
    th = np.linspace(0, 2 * np.pi, nseg, endpoint=False)
    poly = [(R0 * np.cos(t), R0 * np.sin(t)) for t in th]
    tri = Triangle(maximum_area=maxarea, angle=30, model_ws=os.path.join(ws, "tri"), exe_name=TRI)
    os.makedirs(os.path.join(ws, "tri"), exist_ok=True)
    tri.add_polygon(poly)
    tri.build(verbose=False)
    vor = VoronoiGrid(tri)
    gp = vor.get_gridprops_vertexgrid()
    ncpl = gp["ncpl"]
    xc = np.array([c[1] for c in gp["cell2d"]])
    yc = np.array([c[2] for c in gp["cell2d"]])
    rc = np.hypot(xc, yc)
    sim = flopy.mf6.MFSimulation(sim_name="efl06", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-9, inner_dvclose=1e-10,
                         linear_acceleration="bicgstab", outer_maximum=200)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="newton")
    flopy.mf6.ModflowGwfdisv(gwf, nlay=1, ncpl=ncpl, nvert=len(gp["vertices"]), vertices=gp["vertices"],
                             cell2d=gp["cell2d"], top=20.0, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0 if confined else 1, k=K)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    coast = np.where(rc > R0 - 1e-3 * R0)[0]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, int(i)), 0.0] for i in coast])
    flopy.mf6.ModflowGwfrcha(gwf, recharge=RCH)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    h = gwf.output.head().get_data().ravel()
    f = LinearNDInterpolator(np.c_[xc, yc], h)
    return {"h_center_m": float(f(0.0, 0.0)), "h_r600_m": float(np.mean([f(600 * np.cos(a), 600 * np.sin(a)) for a in np.linspace(0, 2*np.pi, 8, endpoint=False)])),
            "ncpl": int(ncpl)}


def analytic(r):
    return float(np.sqrt(BOT**2 + RCH / (2 * K) * (R0**2 - r**2)) + BOT)


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    ans.pop("ncpl")
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans, analytic(0), analytic(600))

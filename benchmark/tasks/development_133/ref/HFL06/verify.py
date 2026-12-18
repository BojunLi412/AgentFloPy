"""HFL06 verification:
(a) alternative formulation: the same rotated grid written as DISV with vertices in map coordinates,
    K tensor rotated in map space (ANGLE1 = 35 deg ccw from map east, XT3D), HFB and wells located by
    point-in-cell tests in map space. Must reproduce the DIS (local-coordinate) reference.
(b) mass balance: flow across the full section x_model = 1800 m (barrier + gap) equals the upstream sources."""
import json, os
import numpy as np
import flopy
import model as M
here = os.path.dirname(os.path.abspath(__file__))
out = {}
# (a) DISV in map coordinates
ang = M.ANG_TRUE
verts, vid = [], {}
for i in range(M.NROW + 1):
    for j in range(M.NCOL + 1):
        X, Y = M.model_to_map(j * M.D, (M.NROW - i) * M.D, ang)
        vid[(i, j)] = len(verts); verts.append([len(verts), X, Y])
cell2d = []
for i in range(M.NROW):
    for j in range(M.NCOL):
        cx, cy = M.model_to_map((j + 0.5) * M.D, (M.NROW - i - 0.5) * M.D, ang)
        cell2d.append([i * M.NCOL + j, cx, cy, 4, vid[(i, j)], vid[(i, j + 1)], vid[(i + 1, j + 1)], vid[(i + 1, j)]])
ws = os.path.join(here, "ws_v_disv")
sim = flopy.mf6.MFSimulation(sim_name="v", sim_ws=ws, exe_name=M.MF6)
flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-9, inner_dvclose=1e-10, linear_acceleration="bicgstab", inner_maximum=500)
g = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
flopy.mf6.ModflowGwfdisv(g, nlay=1, ncpl=len(cell2d), nvert=len(verts), vertices=verts, cell2d=cell2d, top=M.TOP, botm=M.BOT)
flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=M.K_ALONG, k22=M.K_ACROSS, angle1=ang, xt3doptions="xt3d")
flopy.mf6.ModflowGwfic(g, strt=55.0)
flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, i * M.NCOL), M.H_UP] for i in range(M.NROW)] +
                        [[(0, i * M.NCOL + M.NCOL - 1), M.H_DOWN] for i in range(M.NROW)])
flopy.mf6.ModflowGwfrcha(g, recharge=M.RCH)
mg = g.modelgrid
def icpl(X, Y):
    return int(mg.intersect(X, Y))
flopy.mf6.ModflowGwfwel(g, stress_period_data=[[(0, icpl(X, Y)), q * 86.4] for (X, Y), q in M.WELLS])
# barrier faces: shared edges lying on the fault segment (map space)
from shapely.geometry import LineString
fault = LineString(M.FAULT).buffer(0.5)
pairs = []
for i in range(M.NROW):
    for j in range(M.NCOL - 1):
        a, b = vid[(i, j + 1)], vid[(i + 1, j + 1)]
        e = LineString([verts[a][1:], verts[b][1:]])
        if fault.contains(e.interpolate(0.5, normalized=True)):
            pairs.append(((0, i * M.NCOL + j), (0, i * M.NCOL + j + 1)))
flopy.mf6.ModflowGwfhfb(g, stress_period_data=[[a, b, M.KF / M.WF] for a, b in pairs])
flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc", saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
sim.write_simulation(silent=True); ok, _ = sim.run_simulation(silent=True); assert ok
h = g.output.head().get_data().ravel()
fja = g.output.budget().get_data(text="FLOW-JA-FACE")[0].ravel()
grb = flopy.mf6.utils.MfGrdFile(os.path.join(ws, "gwf.disv.grb")); ia, ja = grb.ia, grb.ja
qf = 0.0
for (_, n), (_, m) in pairs:
    for p in range(ia[n] + 1, ia[n + 1]):
        if ja[p] == m:
            qf += -fja[p]
out["DISV in map coordinates, ANGLE1=35 + XT3D"] = {"h_obs_m": float(h[icpl(*M.OBS)]), "q_fault_m3_per_d": float(qf), "nbarrier": len(pairs)}
# (b) mass balance on the reference run
r = M.run(os.path.join(here, "ws_v"))
ws = os.path.join(here, "ws_v")
sim = flopy.mf6.MFSimulation.load(sim_ws=ws, verbosity_level=0); g = sim.get_model("gwf")
fja = g.output.budget().get_data(text="FLOW-JA-FACE")[0].ravel()
grb = flopy.mf6.utils.MfGrdFile(os.path.join(ws, "gwf.dis.grb")); ia, ja = grb.ia, grb.ja
sec = 0.0
for i in range(M.NROW):
    n, m = i * M.NCOL + 71, i * M.NCOL + 72
    for p in range(ia[n] + 1, ia[n + 1]):
        if ja[p] == m:
            sec += -fja[p]
chd = g.output.budget().get_data(text="CHD")[0]
up = chd["q"][(chd["node"] - 1) % M.NCOL == 0].sum()
wel = g.output.budget().get_data(text="WEL")[0]
xc = (np.arange(M.NCOL) + 0.5) * M.D
wel_up = sum(q for nd, q in zip(wel["node"], wel["q"]) if xc[(nd - 1) % M.NCOL] < 1800)
rch_up = M.RCH * (1800.0 - M.D) * M.NROW * M.D     # recharge on the CHD column is taken by the CHD
out["reference rerun"] = {k: r[k] for k in ("h_obs_m", "q_fault_m3_per_d")}
out["section x=1800 total flow (barrier + gap)"] = float(sec)
out["upstream CHD inflow + upstream wells + upstream recharge"] = float(up + wel_up + rch_up)
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(json.dumps(out, indent=1))

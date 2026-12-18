"""MFL04 verification: the same nested grid built as DISV (parent cells carry the hanging child vertices),
so MF6 computes CL12/HWVA/vertical areas itself; same GNC entries mapped to (layer, icpl)."""
import json, os, warnings
warnings.filterwarnings("ignore")
import flopy
import numpy as np
import model as M

here = os.path.dirname(os.path.abspath(__file__))


def run_disv(ws, gnc=True):
    cells, idx = M.build_cells()
    X = np.array(cells)
    nc = len(cells)
    # vertex set: all corners of all cells
    vid = {}
    def v(x, y):
        key = (round(x, 6), round(y, 6))
        if key not in vid:
            vid[key] = len(vid)
        return vid[key]
    corners = []
    for x, y, dx, dy in cells:
        corners.append([(x - dx / 2, y + dy / 2), (x + dx / 2, y + dy / 2), (x + dx / 2, y - dy / 2), (x - dx / 2, y - dy / 2)])
    allpts = set()
    for cs in corners:
        for p in cs:
            allpts.add((round(p[0], 6), round(p[1], 6)))
    cell2d = []
    for c, (x, y, dx, dy) in enumerate(cells):
        x0, x1, y0, y1 = x - dx / 2, x + dx / 2, y - dy / 2, y + dy / 2
        ring = []
        # clockwise: top edge (W->E), right edge (N->S), bottom edge (E->W), left edge (S->N), including hanging nodes
        top = sorted([p for p in allpts if abs(p[1] - y1) < 1e-6 and x0 - 1e-6 <= p[0] <= x1 + 1e-6], key=lambda p: p[0])
        right = sorted([p for p in allpts if abs(p[0] - x1) < 1e-6 and y0 - 1e-6 <= p[1] <= y1 + 1e-6], key=lambda p: -p[1])
        bot = sorted([p for p in allpts if abs(p[1] - y0) < 1e-6 and x0 - 1e-6 <= p[0] <= x1 + 1e-6], key=lambda p: -p[0])
        left = sorted([p for p in allpts if abs(p[0] - x0) < 1e-6 and y0 - 1e-6 <= p[1] <= y1 + 1e-6], key=lambda p: p[1])
        for seg in (top, right[1:], bot[1:], left[1:-1]):
            ring += [v(*p) for p in seg]
        cell2d.append([c, x, y, len(ring)] + ring)
    verts = [[i, k[0], k[1]] for k, i in sorted(vid.items(), key=lambda t: t[1])]
    sim = flopy.mf6.MFSimulation(sim_name="v", sim_ws=ws, exe_name=M.MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-9, inner_dvclose=1e-10,
                         linear_acceleration="bicgstab", outer_maximum=200, inner_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdisv(gwf, nlay=2, ncpl=nc, nvert=len(verts), vertices=verts, cell2d=cell2d,
                             top=M.TOPS[0], botm=M.TOPS[1:])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=M.KH, k33=M.KV)
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    chd = []
    for k in range(2):
        for i in range(M.NP):
            chd.append([(k, idx[("p", i, 0)]), M.HW]); chd.append([(k, idx[("p", i, M.NP - 1)]), M.HE])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=M.RCH)
    wc = idx[("c", M.WCH[0], M.WCH[1])]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(1, wc), -M.QW]])
    if gnc:
        rows = []
        for k in range(2):
            for a, b, cla, clb, w, d in M.horizontal_connections(cells):
                if not (X[a, 2] > X[b, 2]):
                    continue
                off = (X[b, 1] - X[a, 1]) if d == "x" else (X[b, 0] - X[a, 0])
                if abs(off) < 1e-6:
                    continue
                step = (0.0, np.sign(off) * M.DP) if d == "x" else (np.sign(off) * M.DP, 0.0)
                tx, ty = X[a, 0] + step[0], X[a, 1] + step[1]
                j = np.where((np.abs(X[:, 0] - tx) < 1e-6) & (np.abs(X[:, 1] - ty) < 1e-6) & (X[:, 2] == M.DP))[0]
                if j.size == 0:
                    continue
                rows.append([(k, a), (k, b), (k, int(j[0])), abs(off) / M.DP])
        flopy.mf6.ModflowGwfgnc(gwf, numgnc=len(rows), numalphaj=1, gncdata=rows)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    h = gwf.output.head().get_data()
    obs = idx[("c", 0, 7)]
    return {"h_well_cell_m": float(h[1, 0, wc]), "h_obs_layer1_m": float(h[0, 0, obs])}


out = {"DISV with hanging vertices + same GNC": run_disv(os.path.join(here, "ws_v_disv")),
       "DISV with hanging vertices, no GNC": run_disv(os.path.join(here, "ws_v_disv_nognc"), gnc=False)}
r = M.run(os.path.join(here, "ws_v_nognc"), gnc=False)
out["DISU reference, no GNC"] = {k: r[k] for k in ("h_well_cell_m", "h_obs_layer1_m")}
json.dump(out, open(os.path.join(here, "verify.json"), "w"), indent=2); print(out)

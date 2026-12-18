"""MFL04 reference: two-layer DISU model with a 3:1 nested refinement around a remediation well, with GNC.

run(ws, gnc=True, cl_trap=False, hw_trap=False, vert_trap=False, gnc_swap=False, gnc_alpha_trap=False)
  gnc=False      : no ghost-node correction
  cl_trap=True   : parent-child CL12/CL21 both set to half the parent width
  hw_trap=True   : parent-child HWVA set to the parent width (80 m) instead of the shared face width
  vert_trap=True : vertical-connection HWVA given as cell width instead of plan area
  gnc_swap=True  : GNC cellidn/cellidm swapped (ghost node put in the fine cell)
"""
import json, os
import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NP, DP = 25, 80.0              # parent grid 25 x 25, 80 m
R0, R1, C0, C1 = 10, 15, 8, 13  # refined parent block rows 10-14, cols 8-12 (0-based, end exclusive)
NR = 3                          # refinement ratio
DC = DP / NR
TOPS = [30.0, 10.0, -20.0]
KH = [2.0, 25.0]
KV = [0.1, 2.5]
HW, HE = 52.0, 47.0
RCH = 0.120 / 365.0
QW = 864.0                      # 10 L/s
WCH = (0, 0)                    # well in the NW-corner child cell of the refined block


def build_cells():
    """Return list of cells (x, y, dx, dy) for one layer and a lookup from (kind, i, j) -> index."""
    cells, idx = [], {}
    for i in range(NP):
        for j in range(NP):
            if R0 <= i < R1 and C0 <= j < C1:
                continue
            idx[("p", i, j)] = len(cells)
            cells.append(((j + 0.5) * DP, (NP - i - 0.5) * DP, DP, DP))
    for ii in range((R1 - R0) * NR):
        for jj in range((C1 - C0) * NR):
            idx[("c", ii, jj)] = len(cells)
            x = C0 * DP + (jj + 0.5) * DC
            y = (NP - R0) * DP - (ii + 0.5) * DC
            cells.append((x, y, DC, DC))
    return cells, idx


def horizontal_connections(cells):
    """Brute-force face sharing for axis-aligned rectangles: returns list of (n, m, cl_n, cl_m, width, ihc)."""
    conn = []
    n = len(cells)
    X = np.array(cells)
    for a in range(n):
        xa, ya, dxa, dya = X[a]
        for b in range(n):
            if a == b:
                continue
            xb, yb, dxb, dyb = X[b]
            # shared vertical face
            if abs(abs(xa - xb) - (dxa + dxb) / 2) < 1e-6:
                ov = min(ya + dya / 2, yb + dyb / 2) - max(ya - dya / 2, yb - dyb / 2)
                if ov > 1e-6:
                    conn.append((a, b, dxa / 2, dxb / 2, ov, "x"))
            elif abs(abs(ya - yb) - (dya + dyb) / 2) < 1e-6:
                ov = min(xa + dxa / 2, xb + dxb / 2) - max(xa - dxa / 2, xb - dxb / 2)
                if ov > 1e-6:
                    conn.append((a, b, dya / 2, dyb / 2, ov, "y"))
    return conn


def run(ws, gnc=True, cl_trap=False, hw_trap=False, vert_trap=False, gnc_swap=False, gnc_alpha_trap=False):
    cells, idx = build_cells()
    nc = len(cells)
    X = np.array(cells)
    hconn = horizontal_connections(cells)
    nlay = 2
    nodes = nlay * nc
    # assemble connectivity per node
    nbrs = {n: [] for n in range(nodes)}
    for k in range(nlay):
        for a, b, cla, clb, w, d in hconn:
            pc = (X[a, 2] != X[b, 2])
            if cl_trap and pc:
                cla = clb = DP / 2
            if hw_trap and pc:
                w = DP
            nbrs[k * nc + a].append((k * nc + b, 1, cla, clb, w))
    for a in range(nc):
        area = X[a, 2] * X[a, 3]
        hwv = X[a, 2] if vert_trap else area
        t0 = (TOPS[0] - TOPS[1]) / 2
        t1 = (TOPS[1] - TOPS[2]) / 2
        nbrs[a].append((nc + a, 0, t0, t1, hwv))
        nbrs[nc + a].append((a, 0, t1, t0, hwv))
    iac, ja, ihc, cl12, hwva = [], [], [], [], []
    for n in range(nodes):
        lst = sorted(nbrs[n], key=lambda r: r[0])
        iac.append(len(lst) + 1)
        ja.append(n); ihc.append(1); cl12.append(0.0); hwva.append(0.0)
        for m, ih, cln, clm, w in lst:
            ja.append(m); ihc.append(ih); cl12.append(cln); hwva.append(w)
    top = np.concatenate([np.full(nc, TOPS[0]), np.full(nc, TOPS[1])])
    bot = np.concatenate([np.full(nc, TOPS[1]), np.full(nc, TOPS[2])])
    area = np.concatenate([X[:, 2] * X[:, 3]] * 2)
    sim = flopy.mf6.MFSimulation(sim_name="mfl04", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-9, inner_dvclose=1e-10,
                         linear_acceleration="bicgstab", outer_maximum=200, inner_maximum=500)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdisu(gwf, nodes=nodes, nja=len(ja), top=top, bot=bot, area=area,
                             iac=iac, ja=ja, ihc=ihc, cl12=cl12, hwva=hwva)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=np.repeat(KH, nc), k33=np.repeat(KV, nc))
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    chd = []
    for k in range(nlay):
        for i in range(NP):
            chd.append([(k * nc + idx[("p", i, 0)],), HW])
            chd.append([(k * nc + idx[("p", i, NP - 1)],), HE])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[[(n,), RCH] for n in range(nc)])
    # well: child cell centred at parent (12, 10) centre -> child (ii, jj) = ((12-R0)*3+1, (10-C0)*3+1)
    wc = idx[("c", WCH[0], WCH[1])]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(nc + wc,), -QW]])
    if gnc:
        rows = []
        for k in range(nlay):
            for a, b, cla, clb, w, d in hconn:
                if not (X[a, 2] > X[b, 2]):       # a = parent (ghost node location), b = child
                    continue
                # ghost node in parent a, in line with child b's centre along the face
                if d == "x":
                    off = X[b, 1] - X[a, 1]
                    step = (0.0, np.sign(off) * DP)
                else:
                    off = X[b, 0] - X[a, 0]
                    step = (np.sign(off) * DP, 0.0)
                if abs(off) < 1e-6:
                    continue
                tx, ty = X[a, 0] + step[0], X[a, 1] + step[1]
                j = np.where((np.abs(X[:, 0] - tx) < 1e-6) & (np.abs(X[:, 1] - ty) < 1e-6) & (X[:, 2] == DP))[0]
                if j.size == 0:
                    continue
                alpha = abs(off) / DP
                if gnc_alpha_trap:
                    alpha = 1.0 - alpha
                if gnc_swap:
                    rows.append([(k * nc + b,), (k * nc + a,), (k * nc + int(j[0]),), alpha])
                else:
                    rows.append([(k * nc + a,), (k * nc + b,), (k * nc + int(j[0]),), alpha])
        flopy.mf6.ModflowGwfgnc(gwf, numgnc=len(rows), numalphaj=1, gncdata=rows)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    h = gwf.output.head().get_data().ravel()
    obs = idx[("c", 0, 7)]          # child at the north edge of the refined block
    out = {"h_well_cell_m": float(h[nc + wc]), "h_obs_layer2_m": float(h[nc + obs]),
           "h_obs_layer1_m": float(h[obs])}
    c = gwf.output.budget().get_data(text="CHD")[0]
    out["inflow_west_m3_per_d"] = float(c["q"][c["q"] > 0].sum())
    out["_xy_well"] = (float(X[wc, 0]), float(X[wc, 1]))
    out["_xy_obs"] = (float(X[obs, 0]), float(X[obs, 1]))
    out["_nodes"] = nodes
    return out


KEYS = ("h_well_cell_m", "h_obs_layer1_m")


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    print(ans)
    json.dump({k: ans[k] for k in KEYS}, open(os.path.join(here, "answer.json"), "w"), indent=2)

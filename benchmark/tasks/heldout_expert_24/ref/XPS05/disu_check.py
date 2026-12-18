"""Alternative formulation for XPS05 flow: both fault blocks in ONE DISU model.  Internal connections of each
block are rebuilt explicitly (structured neighbours) and the fault connections are added with IHC = 2 and the
same CL1/CL2/HWVA as the GWF-GWF exchange.  Returns the cross-fault flow and the fraction entering the east
lower sand, to compare with the two-model exchange solution."""
import os
import shutil
import sys

import numpy as np
import pandas as pd
import flopy

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model as M  # noqa: E402


def build(ws):
    hs = pd.read_csv(os.path.join(M.INP, "hydrostratigraphy.csv"))
    ft = pd.read_csv(os.path.join(M.INP, "site_features.csv")).set_index("feature")
    d = 25.0
    nrow, ncb = int(M.LY / d), int(M.XF / d)
    blocks = {}
    for blk in ("west", "east"):
        u, tops, bots, units = M.layering(hs, blk)
        blocks[blk] = dict(u=u, tops=tops, bots=bots, units=units, nlay=len(tops))
    # node numbering: west block nodes first (k, i, j), then east
    nodes = []
    for b, blk in enumerate(("west", "east")):
        B = blocks[blk]
        for k in range(B["nlay"]):
            for i in range(nrow):
                for j in range(ncb):
                    nodes.append((b, k, i, j))
    index = {nd: n for n, nd in enumerate(nodes)}
    nn = len(nodes)
    top = np.zeros(nn)
    bot = np.zeros(nn)
    kh = np.zeros(nn)
    kv = np.zeros(nn)
    icell = np.zeros(nn, dtype=int)
    for n, (b, k, i, j) in enumerate(nodes):
        B = blocks[("west", "east")[b]]
        top[n], bot[n] = B["tops"][k], B["bots"][k]
        kh[n] = B["u"].loc[B["units"][k], "kh_m_per_d"]
        kv[n] = B["u"].loc[B["units"][k], "kv_m_per_d"]
        if b == 1 and j < int(round(M.GOUGE_W / d)):      # fault gouge in the first east column(s)
            kh[n] = M.DEFAULTS["gouge_k"]
            kv[n] = M.DEFAULTS["gouge_k"] if M.DEFAULTS.get("gouge_kv") is None else M.DEFAULTS["gouge_kv"]
        icell[n] = 1 if k == 0 else 0
    nbr = [[] for _ in range(nn)]   # (m, ihc, cl1, cl2, hwva, angle)
    for n, (b, k, i, j) in enumerate(nodes):
        B = blocks[("west", "east")[b]]
        for dk, di, dj in ((-1, 0, 0), (1, 0, 0), (0, -1, 0), (0, 1, 0), (0, 0, -1), (0, 0, 1)):
            kk, ii, jj = k + dk, i + di, j + dj
            if not (0 <= kk < B["nlay"] and 0 <= ii < nrow and 0 <= jj < ncb):
                continue
            m = index[(b, kk, ii, jj)]
            if dk != 0:
                cl1 = 0.5 * (top[n] - bot[n])
                cl2 = 0.5 * (top[m] - bot[m])
                nbr[n].append((m, 0, cl1, cl2, d * d, 0.0))
            else:
                ang = 0.0 if dj == 1 else 180.0 if dj == -1 else 90.0 if di == -1 else 270.0
                nbr[n].append((m, 1, d / 2, d / 2, d, ang))
    # fault connections (west column ncb-1 <-> east column 0, same row, overlapping layers)
    W, E = blocks["west"], blocks["east"]
    fault = []
    for i in range(nrow):
        for kw in range(W["nlay"]):
            for ke in range(E["nlay"]):
                ov = min(W["tops"][kw], E["tops"][ke]) - max(W["bots"][kw], E["bots"][ke])
                if ov > 1e-9:
                    n = index[(0, kw, i, ncb - 1)]
                    m = index[(1, ke, i, 0)]
                    nbr[n].append((m, 2, d / 2, d / 2, d, 0.0))
                    nbr[m].append((n, 2, d / 2, d / 2, d, 180.0))
                    fault.append((n, m, ke))
    iac, ja, ihc, cl12, hwva, angl = [], [], [], [], [], []
    for n in range(nn):
        lst = sorted(nbr[n], key=lambda t: t[0])
        iac.append(len(lst) + 1)
        ja += [n] + [t[0] for t in lst]
        ihc += [1] + [t[1] for t in lst]
        cl12 += [0.0] + [t[2] for t in lst]
        hwva += [0.0] + [t[4] for t in lst]
        angl += [0.0] + [t[5] for t in lst]
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="disu", sim_ws=ws, exe_name=M.MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="g", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, pname="ims", complexity="complex", outer_dvclose=1e-8, inner_dvclose=1e-10,
                               linear_acceleration="bicgstab")
    sim.register_solution_package(ims, ["g"])
    area = np.full(nn, d * d)
    flopy.mf6.ModflowGwfdisu(gwf, nodes=nn, nja=len(ja), top=top, bot=bot, area=area, iac=iac, ja=ja, ihc=ihc,
                             cl12=cl12, hwva=hwva, angldegx=angl)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icell, k=kh, k33=kv)
    flopy.mf6.ModflowGwfic(gwf, strt=42.0)
    toplayer = [n for n, (b, k, i, j) in enumerate(nodes) if k == 0]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[[(n,), M.RCH] for n in toplayer])
    chd = []
    for n, (b, k, i, j) in enumerate(nodes):
        B = blocks[("west", "east")[b]]
        if B["units"][k] not in ("A", "C"):
            continue
        if b == 0 and j == 0:
            chd.append([(n,), M.H_W])
        if b == 1 and j == ncb - 1:
            chd.append([(n,), M.H_E])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    w = ft.loc["supply_well_SW1"]
    i = int((M.LY - w.y_min_m) // d)
    j = int((w.x_min_m - M.XF) // d)
    kc = [k for k in range(E["nlay"]) if E["units"][k] == "C"]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(index[(1, k, i, j)],), -w.value / len(kc)] for k in kc])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="g.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, out = sim.run_simulation(silent=True)
    assert ok, out[-10:]
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "g.cbc"))
    fja = cbc.get_data(text="FLOW-JA-FACE")[0].ravel()
    ia = np.concatenate([[0], np.cumsum(iac)])
    ja = np.array(ja)
    ec = [k for k in range(E["nlay"]) if E["units"][k] == "C"]
    qtot = 0.0
    qc = 0.0
    for n, m, ke in fault:
        pos = ia[m] + np.where(ja[ia[m]:ia[m + 1]] == n)[0][0]
        q = fja[pos]                     # flow into node m (east) from node n (west)
        qtot += q
        if ke in ec:
            qc += q
    return qtot, qc / qtot


if __name__ == "__main__":
    q, f = build(os.path.join(HERE, "work", "disu_check"))
    print({"crossfault_flow_m3d": round(q, 3), "frac_crossfault_into_lower_sand": round(f, 5)})

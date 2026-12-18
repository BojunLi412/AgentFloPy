"""Verification for MSP03: the same nested grid built as ONE DISU model (parent cells outside the child + child cells,
identical connection geometry). Results must agree with the two-model GWF-GWF solution to solver precision."""
import json, os, sys
import numpy as np
import flopy
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import model as m


def run_disu(ws):
    nodes = {}
    xy = []
    area = []
    for i in range(m.NR):
        for j in range(m.NC):
            if m.CR0 <= i < m.CR0 + 10 and m.CC0 <= j < m.CC0 + 10:
                continue
            nodes[("p", i, j)] = len(xy)
            xy.append(((j + 0.5) * m.D, 3000.0 - (i + 0.5) * m.D)); area.append(m.D * m.D)
    for i in range(m.NCH):
        for j in range(m.NCH):
            nodes[("c", i, j)] = len(xy)
            xy.append((m.CC0 * m.D + (j + 0.5) * m.DC, 2000.0 - (i + 0.5) * m.DC)); area.append(m.DC * m.DC)
    n = len(xy)
    conn = {k: [] for k in range(n)}
    def add(a, b, cla, clb, w):
        conn[a].append((b, cla, w)); conn[b].append((a, clb, w))
    for (g, i, j), a in nodes.items():
        dd = m.D if g == "p" else m.DC
        for di, dj in ((0, 1), (1, 0)):
            b = nodes.get((g, i + di, j + dj))
            if b is not None:
                add(a, b, dd / 2, dd / 2, dd)
    for pc, cc, ihc, cl1, cl2, hw in m.exchange_list():
        add(nodes[("p", pc[1], pc[2])], nodes[("c", cc[1], cc[2])], cl1, cl2, hw)
    iac, ja, ihc, cl12, hwva = [], [], [], [], []
    for a in range(n):
        lst = sorted(conn[a])
        iac.append(len(lst) + 1)
        ja += [a] + [b for b, _, _ in lst]
        ihc += [1] * (len(lst) + 1)
        cl12 += [0.0] + [c for _, c, _ in lst]
        hwva += [0.0] + [w for _, _, w in lst]
    xy = np.array(xy)
    sim = flopy.mf6.MFSimulation(sim_name="disu", sim_ws=ws, exe_name=m.MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-8, inner_dvclose=1e-10, linear_acceleration="bicgstab")
    g = flopy.mf6.ModflowGwf(sim, modelname="g", save_flows=True)
    flopy.mf6.ModflowGwfdisu(g, nodes=n, nja=len(ja), top=m.TOP, bot=m.BOT, area=area, iac=iac, ja=ja, ihc=ihc,
                             cl12=cl12, hwva=hwva)
    flopy.mf6.ModflowGwfnpf(g, k=m.kfield(xy[:, 0]), icelltype=0)
    flopy.mf6.ModflowGwfic(g, strt=22.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(nodes[("p", i, 0)],), m.H_RIVER] for i in range(m.NR)])
    flopy.mf6.ModflowGwfghb(g, stress_period_data=[[(nodes[("p", i, m.NC - 1)],), m.H_LAKE, m.C_LAKE] for i in range(m.NR)])
    flopy.mf6.ModflowGwfrch(g, stress_period_data=[[(k,), m.RCH] for k in range(n)])
    wel = []
    for name, (x, y, q) in m.WELLS.items():
        r, c = m.child_rc(x, y)
        wel.append([(nodes[("c", r, c)],), -q * 86.4])
    flopy.mf6.ModflowGwfwel(g, stress_period_data=wel)
    flopy.mf6.ModflowGwfoc(g, head_filerecord="g.hds", budget_filerecord="g.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    h = g.output.head().get_data().ravel()
    r, c = m.child_rc(*m.MW1)
    ghb = g.output.budget().get_data(text="GHB")[0]
    return {"head_MW1_m": float(h[nodes[("c", r, c)]]), "lake_seepage_m3_per_d": float(ghb["q"].sum())}


if __name__ == "__main__":
    res = {"disu_single_model": run_disu(os.path.join(here, "verify_runs", "disu")),
           "reference": json.load(open(os.path.join(here, "answer.json")))}
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))

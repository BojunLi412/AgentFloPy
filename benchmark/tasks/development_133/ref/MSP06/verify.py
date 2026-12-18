"""Verification for MSP06: the stacked two-model system rebuilt as ONE DISU model (shallow 50 m cells on top of the
100 m aquitard/aquifer cells, vertical connections with the overlap area). Must match the GWF-GWF result."""
import json, os, sys
import numpy as np
import flopy
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import model as m


def run_disu(ws):
    nodes, top, bot, area, kh, kv = {}, [], [], [], [], []
    for i in range(m.NS):
        for j in range(m.NS):
            nodes[("s", i, j)] = len(top); top.append(20.0); bot.append(10.0); area.append(m.DS ** 2)
            kh.append(m.KS); kv.append(m.KS_V)
    for k, (t, b, h, v) in enumerate([(10.0, 4.0, 0.02, m.KAQT_V), (4.0, -30.0, m.KAQ, m.KAQ / 10.0)]):
        for i in range(m.ND):
            for j in range(m.ND):
                nodes[(k, i, j)] = len(top); top.append(t); bot.append(b); area.append(m.DD ** 2)
                kh.append(h); kv.append(v)
    n = len(top)
    conn = {a: [] for a in range(n)}
    def add(a, b, ihc, cla, clb, w):
        conn[a].append((b, ihc, cla, w)); conn[b].append((a, ihc, clb, w))
    for key, a in nodes.items():
        g, i, j = key
        d = m.DS if g == "s" else m.DD
        for di, dj in ((0, 1), (1, 0)):
            b = nodes.get((g, i + di, j + dj))
            if b is not None:
                add(a, b, 1, d / 2, d / 2, d)
    for i in range(m.ND):
        for j in range(m.ND):
            add(nodes[(0, i, j)], nodes[(1, i, j)], 0, 3.0, 17.0, m.DD ** 2)
    for i in range(m.NS):
        for j in range(m.NS):
            add(nodes[("s", i, j)], nodes[(0, i // 2, j // 2)], 0, 5.0, 3.0, m.DS ** 2)
    iac, ja, ihc, cl12, hwva = [], [], [], [], []
    for a in range(n):
        lst = sorted(conn[a])
        iac.append(len(lst) + 1); ja += [a] + [b for b, *_ in lst]
        ihc += [1] + [x[1] for x in lst]; cl12 += [0.0] + [x[2] for x in lst]; hwva += [0.0] + [x[3] for x in lst]
    sim = flopy.mf6.MFSimulation(sim_name="disu", sim_ws=ws, exe_name=m.MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-8, inner_dvclose=1e-10,
                         linear_acceleration="bicgstab", outer_maximum=300)
    g = flopy.mf6.ModflowGwf(sim, modelname="g", save_flows=True, newtonoptions="")
    flopy.mf6.ModflowGwfdisu(g, nodes=n, nja=len(ja), top=top, bot=bot, area=area, iac=iac, ja=ja, ihc=ihc,
                             cl12=cl12, hwva=hwva)
    flopy.mf6.ModflowGwfnpf(g, k=kh, k33=kv, icelltype=[1 if x == 20.0 else 0 for x in top])
    flopy.mf6.ModflowGwfic(g, strt=[18.0 if x == 20.0 else 17.0 for x in top])
    flopy.mf6.ModflowGwfrch(g, stress_period_data=[[(nodes[("s", i, j)],), m.RCH] for i in range(m.NS) for j in range(m.NS)])
    flopy.mf6.ModflowGwfdrn(g, stress_period_data=[[(nodes[("s", i, j)],), m.DRN_Z, m.DRN_LEAK * m.DS ** 2]
                                                   for i in range(m.NS) for j in range(m.NS)])
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(nodes[(1, i, j)],), m.H_EDGE] for i in range(m.ND) for j in range(m.ND)
                                                   if i in (0, m.ND - 1) or j in (0, m.ND - 1)])
    wi, wj = int((2000.0 - m.WELL[1]) // m.DD), int(m.WELL[0] // m.DD)
    flopy.mf6.ModflowGwfwel(g, stress_period_data=[[(nodes[(1, wi, wj)],), -m.WELL_Q * 86.4]])
    flopy.mf6.ModflowGwfoc(g, head_filerecord="g.hds", budget_filerecord="g.cbc", saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    h = g.output.head().get_data().ravel()
    drn = g.output.budget().get_data(text="DRN")[0]
    oi, oj = int((2000.0 - m.OBS[1]) // m.DD), int(m.OBS[0] // m.DD)
    return {"tile_drain_outflow_m3_per_d": float(-drn["q"].sum()), "head_deep_obs_m": float(h[nodes[(1, oi, oj)]])}


if __name__ == "__main__":
    res = {"disu_single_model": run_disu(os.path.join(here, "verify_runs", "disu")),
           "reference": json.load(open(os.path.join(here, "answer.json")))}
    json.dump(res, open(os.path.join(here, "verify.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))

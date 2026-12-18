"""Tests of tools_hfb.py (MF6 6.8.1 / flopy 3.11.0). Builds small models, compares with exact numbers.

  python test_tools_hfb.py [--exe PATH_TO_MF6] [--root DIR]
Exit code 1 if any test fails.
"""
from __future__ import annotations

import argparse
import shutil
import sys
import tempfile
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from tools_hfb import (Grid, barrier_chains, barriers_along_line, hfb_flows, hydchr_of, pairs_along_line,  # noqa: E402
                       read_hfb, staircase_factor)

RES = []


def ok(name, cond, info=""):
    RES.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name} {info}")


def row_model(ws, exe, hfb, icelltype=0, top=10.0, newton=False, nper=1, nrow=1, ncol=101, spd=None):
    """1 row x 101 columns (10 m), CHD 20 | 10 m, K 10 m/d."""
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, 1, 1.0)] * nper)
    flopy.mf6.ModflowIms(sim, complexity="MODERATE" if newton else "SIMPLE", outer_dvclose=1e-10,
                         inner_dvclose=1e-11, outer_maximum=300, inner_maximum=300, linear_acceleration="BICGSTAB")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON" if newton else None)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=10.0, delc=10.0, top=top, botm=[0.0])
    flopy.mf6.ModflowGwfic(gwf, strt=15.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icelltype, k=10.0, k33=10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, i, 0), 20.0] for i in range(nrow)] +
                            [[(0, i, ncol - 1), 10.0] for i in range(nrow)])
    data = spd if spd is not None else {0: hfb}
    flopy.mf6.ModflowGwfhfb(gwf, maxhfb=max(len(v) for v in data.values()) or 1, stress_period_data=data)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    r, buf = sim.run_simulation(silent=True, report=True)
    assert r, "\n".join(buf[-20:])
    return sim


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(HERE.parents[1] / ".bin" / "mf6"))
    ap.add_argument("--root", default=None)
    a = ap.parse_args()
    root = Path(a.root) if a.root else Path(tempfile.mkdtemp(prefix="tools_hfb_"))
    bar = [((0, 0, 50), (0, 0, 51), 2e-3)]

    # 1. confined series: q = 10 / (1000/10 + 1/0.002) * 100 m2 = 1.666667 m3/d, wall drop 8.3333 m
    ws = root / "series"
    row_model(ws, a.exe, bar)
    b = hfb_flows(ws)[0]
    ok("hfb_flows q (confined series)", abs(b["q"] - 1.666667) < 1e-5, f"{b['q']:.6f}")
    ok("hfb_flows hydchr_eff", abs(b["hydchr_eff"] / 2e-3 - 1) < 1e-6, f"{b['hydchr_eff']:.6g}")
    ok("hfb_flows wall_drop = q b/K_wall", abs(b["wall_drop"] - 8.33333) < 1e-4, f"{b['wall_drop']:.5f}")
    # swapped order: same flow, opposite sign
    ws = root / "swap"
    row_model(ws, a.exe, [((0, 0, 51), (0, 0, 50), 2e-3)])
    b = hfb_flows(ws)[0]
    ok("cellid order: q sign follows cellid1 -> cellid2", abs(b["q"] + 1.666667) < 1e-5, f"{b['q']:.6f}")
    # negative = multiplier
    ws = root / "neg"
    row_model(ws, a.exe, [((0, 0, 50), (0, 0, 51), -0.1)])
    b = hfb_flows(ws)[0]
    ok("negative hydchr reported as multiplier", abs(b["hydchr_eff"] + 0.1) < 1e-6, f"{b['hydchr_eff']:.6g}")
    # duplicate face: each entry reports half the hydchr
    ws = root / "dup"
    row_model(ws, a.exe, bar + [((0, 0, 51), (0, 0, 50), 2e-3)])
    f = hfb_flows(ws)
    ok("duplicate face: applied hydchr halves", all(abs(x["hydchr_eff"] / 1e-3 - 1) < 1e-6 for x in f),
       f"{[round(x['hydchr_eff'], 7) for x in f]}")
    # 2. unconfined, Picard (mean saturated thickness) and Newton (upstream)
    for newton, q_ref in ((False, 2.49968), (True, 3.01423)):
        ws = root / f"unconf_{newton}"
        row_model(ws, a.exe, bar, icelltype=1, top=25.0, newton=newton)
        b = hfb_flows(ws)[0]
        ok(f"unconfined newton={newton}: q and hydchr_eff", abs(b["q"] - q_ref) < 1e-4 and
           abs(b["hydchr_eff"] / 2e-3 - 1) < 0.01, f"q={b['q']:.5f} eff={b['hydchr_eff']:.6g} thk={b['thk']:.4f}")
    # 3. periods: {1: ...} starts in period 2; [] later removes the barriers
    ws = root / "periods"
    row_model(ws, a.exe, None, nper=3, spd={1: bar, 2: []})
    ok("read_hfb kper=1 empty (key 1 = period 2)", read_hfb(ws, kper=1) == [])
    ok("read_hfb kper=2 one barrier", len(read_hfb(ws, kper=2)) == 1)
    ok("read_hfb kper=3 removed by empty block", read_hfb(ws, kper=3) == [])
    # 4. pairs_along_line on DIS: full staircase for a 45 deg line, factor 0.707
    ws = root / "diag"
    row_model(ws, a.exe, [((0, 0, 9), (0, 0, 10), 2e-3)], nrow=20, ncol=20)
    g = Grid(ws / "gwf.dis.grb")
    line = [(0.0, 200.0 - 1e-3), (200.0, 0.0 - 1e-3)]
    pairs = pairs_along_line(g, line)
    fac = staircase_factor(g, pairs)
    ok("pairs_along_line: 45 deg line -> complete staircase", len(pairs) == 38, f"{len(pairs)} faces")
    ok("staircase_factor ~ 1/sqrt(2)", abs(fac - 2 ** -0.5) < 0.005, f"{fac:.4f}")
    bars = [dict(node1=g.node(p[0]), node2=g.node(p[1])) for p in pairs]
    ch = barrier_chains(g, bars)
    ok("barrier_chains: one piece, x and y faces", len(ch) == 1 and ch[0]["directions"] == "xy",
       f"{len(ch)} piece(s)")
    xonly = [bb for bb, p in zip(bars, pairs) if p[0][1] == p[1][1]]            # same row -> x faces only
    ok("barrier_chains: x faces only -> separate pieces", len(barrier_chains(g, xonly)) == len(xonly),
       f"{len(xonly)} faces")
    # 5. barriers_along_line: per-face hydchr (P5); numerical truths in test_staircase.py
    rows = barriers_along_line(g, line, 2e-3)
    ok("barriers_along_line 45 deg: same 38 faces, every hydchr 2e-3 x 0.7071",
       len(rows) == 38 and all(abs(h - 2e-3 * 2 ** -0.5) < 1e-12 for *_, h in rows), f"{len(rows)} rows")
    t30 = [(0.0, 50.3), (200.0, 50.3 + 200.0 * np.tan(np.radians(30)))]
    r30 = barriers_along_line(g, t30, 1.0)
    xs = [h for a, b, h in r30 if a[1] == b[1]]                                   # x-faces (same row)
    ys = [h for a, b, h in r30 if a[1] != b[1]]
    ok("barriers_along_line 30 deg: x-faces x sin 30, y-faces x cos 30",
       np.allclose(xs, 0.5) and np.allclose(ys, np.cos(np.radians(30))), f"{len(xs)} x-faces, {len(ys)} y-faces")
    rc = barriers_along_line(g, [(0.0, 0.0), (200.0, 200.0)], 2e-3)               # through the diagonal centres
    ok("barriers_along_line through cell centres: one closed staircase",
       len(barrier_chains(g, [dict(node1=g.node(a), node2=g.node(b)) for a, b, _ in rc])) == 1, f"{len(rc)} faces")
    ring = [(100 + 60 * np.cos(u), 100 + 60 * np.sin(u)) for u in np.linspace(0, 2 * np.pi, 121)]
    rr, info = barriers_along_line(g, ring, 1.0, report=True)
    ok("barriers_along_line closed circle: weighted length = circumference (+-1 %)",
       info[0]["closed"] and abs(info[0]["effective_length"] / (2 * np.pi * 60) - 1) < 0.01,
       f"{info[0]['effective_length']:.1f} vs {2 * np.pi * 60:.1f} m, faces {info[0]['face_length']:.0f} m")
    ok("pairs_along_line = barriers_along_line faces", sorted((a, b) for a, b, _ in pairs_along_line(g, t30)) ==
       sorted((a, b) for a, b, _ in r30))
    ok("hydchr_of m/s", abs(hydchr_of(1e-9, 0.6, "m/s") - 1.44e-4) < 1e-10, f"{hydchr_of(1e-9, 0.6, 'm/s'):.4g}")
    ok("hydchr_of ft/d over ft = m/d over m", abs(hydchr_of(1e-3 / 0.3048, 0.5 / 0.3048, "m/d") - 2e-3) < 1e-12)
    if not a.root:
        shutil.rmtree(root, ignore_errors=True)
    n = len(RES) - sum(RES)
    print(f"{len(RES)} tests, {n} failed")
    return 1 if n else 0


if __name__ == "__main__":
    sys.exit(main())

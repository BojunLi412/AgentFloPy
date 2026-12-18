"""Tests of the diagonal / curved fault placement (tools_hfb.barriers_along_line, details.md P5) against
analytic or aligned-grid truths, plus the staircase checks of scripts/check_hfb.py. MF6 6.8.1 / flopy 3.11.

Truths (confined layer, K 10 m/d, b 20 m, fault hydchr c = K_fault / b_fault):
  straight   uniform flow normal to a straight fault, CHD = analytic head outside a circle: exact piecewise
             linear solution (head jump q_n / c); the per-face weights reproduce it to round-off
  well       a well 105 m from a straight fault: truth = the same model with the fault on row faces (aligned)
  centres    traces through cell centres (0 deg along a row of centres, 45 deg through the diagonal, 30 deg
             through one centre): one closed staircase, no hole, analytic heads
  quarter    radial flow in a quadrant (no-flow axes) through a quarter-circle fault: analytic (1D radial)
  closed     a circular fault in uniform flow: analytic inside gradient A = 2 c a G / (K + 2 c a)
  s-curve    a sine-shaped fault (one wave) in uniform flow: truth = per-face weights on a 4x finer grid
             (validated by the straight, quarter and closed cases)
  two        two parallel faults (different hydchr) in one call: analytic; two crossing faults: one row per face
  layers     layer-limited barriers, an inactive block in layer 1, per-trace layer lists
  check      check_hfb.py: per-face weights PASS, unscaled WARN (30 and 3 deg), a missing face family FAIL,
             NaN FAIL, a hole WARN
  world_disv world=True on a rotated DIS; the template's DISV mesh with the wall on edges (weights 1)

  python test_staircase.py [--exe MF6] [--root DIR] [--only straight,well,...]      (exit code 1 on a failure)
  pytest skills_v2/hfb-builder/test_staircase.py          (MF6 from $MF6_EXE or <repo>/.bin/mf6)
"""
from __future__ import annotations

import argparse
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
import flopy  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from tools_hfb import (Grid, barrier_chains, barriers_along_line, pairs_along_line,  # noqa: E402
                       staircase_factor)

K, TOP, BOT = 10.0, 20.0, 0.0
B = TOP - BOT
RES: list[tuple[str, bool, str]] = []


def ok(name, cond, info=""):
    RES.append((name, bool(cond), info))
    print(f"[{'PASS' if cond else 'FAIL'}] {name} {info}".rstrip(), flush=True)
    return bool(cond)


# ---------------------------------------------------------------------------------------------- model
def run_dis(ws, exe, n, dx, chd, rows=None, nlay=1, idomain=None, wel=None, strt=0.0):
    """Square DIS n x n (dx), nlay confined layers of 20 m, CHD list [((k,i,j), h)], HFB rows."""
    ws = Path(ws)
    if ws.exists():
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE", linear_acceleration="CG", outer_dvclose=1e-9, outer_maximum=50,
                         inner_maximum=5000, inner_dvclose=1e-10, rcloserecord=[1e-8, "STRICT"])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    botm = [TOP - B * (k + 1) for k in range(nlay)]
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=n, ncol=n, delr=dx, delc=dx, top=TOP, botm=botm,
                            idomain=1 if idomain is None else idomain)
    if isinstance(strt, np.ndarray) and strt.ndim == 2:
        strt = np.broadcast_to(strt, (nlay,) + strt.shape).copy()
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=K)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: chd}, maxbound=len(chd))
    if wel:
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: wel}, maxbound=len(wel))
    if rows:
        flopy.mf6.ModflowGwfhfb(gwf, stress_period_data={0: rows}, maxhfb=len(rows))
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    p = subprocess.run([exe], cwd=ws, capture_output=True, text=True)
    if "Normal termination" not in (ws / "mfsim.lst").read_text(errors="replace"):
        raise RuntimeError(f"MF6 failed in {ws}: {p.stdout[-1500:]}")
    return ws


def heads(ws):
    return flopy.utils.HeadFile(str(Path(ws) / "gwf.hds"), precision="double").get_data()


def face_flows(ws, rows):
    """Flow through each row's face, + = cellid1 -> cellid2 (FLOW-JA-FACE is flow INTO n from m)."""
    g = flopy.mf6.utils.MfGrdFile(str(Path(ws) / "gwf.dis.grb"), verbose=False)
    ia, ja = np.asarray(g.ia), np.asarray(g.ja)
    shape = (g.nlay, g.nrow, g.ncol)
    fja = flopy.utils.CellBudgetFile(str(Path(ws) / "gwf.cbc"), precision="double").get_data(
        text="FLOW-JA-FACE")[0].ravel()
    q = np.empty(len(rows))
    for i, (a, b, *_) in enumerate(rows):
        n1, n2 = np.ravel_multi_index(a, shape), np.ravel_multi_index(b, shape)
        r = ja[ia[n1] + 1:ia[n1 + 1]]
        q[i] = -fja[ia[n1] + 1 + int(np.searchsorted(r, n2))]
    return q


def centres(n, dx):
    x = (np.arange(n) + 0.5) * dx
    return np.meshgrid(x, n * dx - x)


def grb_of(exe, root, n, dx, nlay=1, idomain=None):
    ws = Path(root) / f"grb_{n}_{dx:g}_{nlay}"
    if not (ws / "gwf.dis.grb").exists():
        run_dis(ws, exe, n, dx, [((0, 0, 0), 0.0)], nlay=nlay, idomain=idomain)
    return Grid(ws / "gwf.dis.grb")


def old_rows(g, xy, c):
    """The superseded way: the staircase with one uniform factor (staircase_factor) on every face."""
    pairs = pairs_along_line(g, xy)
    f = staircase_factor(g, pairs)
    return [(a, b, c * f) for a, b, _ in pairs], f


def unscaled(rows, c):
    return [(a, b, c) for a, b, _ in rows]


def window_flow(g, rows, q, p0, t, W):
    """Flow through the barrier faces whose midpoints lie within |s| <= W/2 along the trace, and the
    along-trace extent of that sub-chain (between its two end vertices)."""
    deg, mids, sel = {}, [], []
    for i, (a, b, *_) in enumerate(rows):
        s0, s1 = g.face_segment(g.node(a), g.node(b))
        m = 0.5 * (np.asarray(s0) + np.asarray(s1))
        if abs((m - p0) @ t) <= W / 2:
            sel.append(i)
            for p in (s0, s1):
                key = (round(p[0], 6), round(p[1], 6))
                deg[key] = deg.get(key, 0) + 1
    ends = [np.array(k) for k, d in deg.items() if d == 1]
    lw = abs(((ends[0] - p0) @ t) - ((ends[1] - p0) @ t)) if len(ends) == 2 else np.nan
    return float(q[sel].sum()), lw


# ---------------------------------------------------------------------------------------------- straight
QN = 0.02                       # normal flux of the uniform-flow cases (m/d)


def analytic_uniform(X, Y, p0, th, cs, offsets=(0.0,)):
    """h = 50 + (q_n/K) n + sum_k (q_n/c_k) [n > n_k], n = distance along the left normal m = (-sin, cos)."""
    m = np.array([-math.sin(th), math.cos(th)])
    nn = (X - p0[0]) * m[0] + (Y - p0[1]) * m[1]
    h = 50.0 + QN / K * nn
    for c, o in zip(cs, offsets):
        h = h + QN / c * (nn > o)
    return h, nn


def case_uniform(exe, root, tag, n, dx, traces, cs, p0, th, offsets=(0.0,), R=None):
    """Run new (per-face), old (uniform factor) and unscaled staircases for straight parallel faults in uniform
    normal flow; -> dict of (max head error away from the faults, window flow error %, c_eff/c) per method."""
    g = grb_of(exe, root, n, dx)
    X, Y = centres(n, dx)
    hA, nn = analytic_uniform(X, Y, p0, th, cs, offsets)
    cx = n * dx / 2
    R = R or 0.45 * n * dx
    out = (X - cx) ** 2 + (Y - cx) ** 2 > R ** 2
    chd = [((0, i, j), float(hA[i, j])) for i, j in zip(*np.nonzero(out))]
    away = ~out & np.all([np.abs(nn - o) > dx for o in offsets], axis=0)
    new = barriers_along_line(g, traces, cs if len(cs) > 1 else cs[0])
    variants = {"new": new}
    if len(cs) == 1:
        variants["unscaled"] = unscaled(new, cs[0])
        variants["old"] = old_rows(g, traces, cs[0])[0]
    t = np.array([math.cos(th), math.sin(th)])
    res = {}
    for name, rows in variants.items():
        ws = run_dis(Path(root) / f"{tag}_{name}", exe, n, dx, chd, rows, strt=hA)
        h = heads(ws)[0]
        err = float(np.abs(h - hA)[away].max())
        r = dict(maxerr=err)
        if len(cs) == 1:
            q = face_flows(ws, rows)
            qw, lw = window_flow(g, rows, q, np.asarray(p0), t, R)
            r["qerr"] = 100 * (qw / (QN * B * lw) - 1)
            # c_eff from the head jump: heads 3 dx .. 0.4 R on each side, extrapolated to the trace
            fits = []
            for sgn in (1, -1):
                msk = ~out & (sgn * nn > 3 * dx) & (sgn * nn < 0.4 * R) & (np.abs((X - p0[0]) * t[0] + (Y - p0[1]) * t[1]) < R / 2)
                fits.append(np.polyfit(nn[msk], h[msk], 1)[1])
            r["ceff"] = (qw / (B * lw)) / (fits[0] - fits[1]) / cs[0]
        res[name] = r
        shutil.rmtree(ws)
    return res


def case_straight(exe, root):
    """Straight faults at 0-60 deg; investigation (R 1000 m, dx 10/5 m): unscaled c_eff/c = |cos|+|sin| at any dx,
    uniform factor within 0.35 %, ModelMuse per-face weights exact."""
    n, dx, c = 61, 10.0, 0.005
    cx = n * dx / 2
    for deg in (0, 10, 22.5, 30, 45, 60):
        th = math.radians(deg)
        p0 = (cx, cx + 0.5 * dx) if deg == 0 else (cx + 0.37, cx + 0.21)
        t = np.array([math.cos(th), math.sin(th)])
        tr = [tuple(np.asarray(p0) - 2000 * t), tuple(np.asarray(p0) + 2000 * t)]
        r = case_uniform(exe, root, f"straight{deg}", n, dx, tr, [c], p0, th)
        ideal = abs(math.cos(th)) + abs(math.sin(th))
        ok(f"straight {deg} deg: per-face weights exact (heads, window flow)",
           r["new"]["maxerr"] < 1e-5 and abs(r["new"]["qerr"]) < 0.01,
           f"max head error {r['new']['maxerr']:.1e} m (jump 4 m), flow {r['new']['qerr']:+.4f} %, "
           f"c_eff/c {r['new']['ceff']:.4f}")
        ok(f"straight {deg} deg: unscaled c_eff/c = |cos|+|sin| = {ideal:.3f} (+-2.5 %)", abs(r["unscaled"]["ceff"] / ideal - 1) < 0.025,
           f"c_eff/c {r['unscaled']['ceff']:.4f}, flow {r['unscaled']['qerr']:+.2f} %")
        # the uniform factor is the chain average: over a 275 m window the local staircase ratio differs by up
        # to a face (investigation, 1000 m window: <= 0.35 %)
        ok(f"straight {deg} deg: old uniform factor within 1.5 %", abs(r["old"]["qerr"]) < 1.5,
           f"flow {r['old']['qerr']:+.3f} %, c_eff/c {r['old']['ceff']:.4f}")


def case_well(exe, root):
    """Well 2000 m3/d, fault (c 0.005) 105 m away, CHD 0 outside R 1000 m, dx 10 m; truth = the aligned run at
    the same dx (as the investigation: per-face / ModelMuse 0.16-0.56 % vs aligned dx 10, unscaled +9.7 .. +23 %)."""
    dx, R, d = 10.0, 1000.0, 105.0
    n = int(round(2 * R / dx)) + 5
    n += (n + 1) % 2
    g = grb_of(exe, root, n, dx)
    X, Y = centres(n, dx)
    cx = n * dx / 2
    out = (X - cx) ** 2 + (Y - cx) ** 2 > R ** 2
    chd = [((0, i, j), 0.0) for i, j in zip(*np.nonzero(out))]
    wel = [((0, n // 2, n // 2), -2000.0)]
    q0 = None
    for deg in (0, 10, 22.5, 30, 45, 60):
        th = math.radians(deg)
        t, m = np.array([math.cos(th), math.sin(th)]), np.array([-math.sin(th), math.cos(th)])
        p0 = np.array([cx, cx]) + d * m
        tr = [tuple(p0 - 2000 * t), tuple(p0 + 2000 * t)]
        new = barriers_along_line(g, tr, 0.005)
        res = {}
        for name, rows in (("new", new), ("unscaled", unscaled(new, 0.005))):
            if deg == 0 and name == "unscaled":
                continue
            ws = run_dis(Path(root) / f"well{deg}_{name}", exe, n, dx, chd, rows, wel=wel)
            both = np.array([out[a[1], a[2]] and out[b[1], b[2]] for a, b, _ in rows])
            res[name] = float(face_flows(ws, rows)[~both].sum())
            shutil.rmtree(ws)
        if deg == 0:
            q0 = res["new"]
            ok("well: aligned truth (fault on row faces)", q0 > 0, f"{q0:.2f} of 2000 m3/d cross the fault")
            continue
        en, eu = 100 * (res["new"] / q0 - 1), 100 * (res["unscaled"] / q0 - 1)
        ok(f"well {deg} deg: per-face within 1 % of the aligned truth, unscaled > +5 %", abs(en) < 1.0 and eu > 5,
           f"per-face {en:+.2f} %, unscaled {eu:+.2f} %")


def case_centres(exe, root):
    """Traces exactly through cell centres: the old strict test skipped those centres' connections (a hole,
    NaN factor). Now: one closed staircase per layer, finite weights, analytic heads away from the trace."""
    n, dx, c = 61, 10.0, 0.005
    cx = n * dx / 2                                     # a cell centre (n odd)
    for deg, label in ((0, "0 deg along a row of centres"), (45, "45 deg through the diagonal centres"),
                       (30, "30 deg through one centre")):
        th = math.radians(deg)
        t = np.array([math.cos(th), math.sin(th)])
        p0 = (cx, cx)
        tr = [tuple(np.asarray(p0) - 2000 * t), tuple(np.asarray(p0) + 2000 * t)]
        g = grb_of(exe, root, n, dx)
        rows, info = barriers_along_line(g, tr, c, report=True)
        ch = barrier_chains(g, [dict(node1=g.node(a), node2=g.node(b)) for a, b, _ in rows])
        r = case_uniform(exe, root, f"centres{deg}", n, dx, tr, [c], p0, th)
        ok(f"centres {label}: one piece, finite hydchr, analytic heads",
           len(ch) == 1 and all(np.isfinite(h) for *_, h in rows) and r["new"]["maxerr"] < 1e-5
           and abs(r["new"]["qerr"]) < 0.05,
           f"{len(rows)} faces, {info[0]['centres_on_trace']} centres on the trace, max head error "
           f"{r['new']['maxerr']:.1e} m, flow {r['new']['qerr']:+.4f} %")


def case_two(exe, root):
    """Two parallel 30 deg faults (c 0.005 and 0.02) in one call: analytic heads; two crossing faults: one row
    per face, hydchr of a face crossed by both = the two weighted barriers in series."""
    n, dx = 61, 10.0
    cx = n * dx / 2
    th = math.radians(30)
    t, m = np.array([math.cos(th), math.sin(th)]), np.array([-math.sin(th), math.cos(th)])
    p0 = np.array([cx + 0.37, cx + 0.21])
    trs = [[tuple(p0 + o * m - 2000 * t), tuple(p0 + o * m + 2000 * t)] for o in (-60.0, 60.0)]
    r = case_uniform(exe, root, "two", n, dx, trs, [0.005, 0.02], p0, th, offsets=(-60.0, 60.0))
    ok("two parallel faults in one call: analytic heads", r["new"]["maxerr"] < 1e-5,
       f"max head error {r['new']['maxerr']:.1e} m (jumps 4 and 1 m)")
    g = grb_of(exe, root, n, dx)
    x1 = [(0.0, cx + 0.3), (n * dx, cx - 100.3)]
    x2 = [(cx + 0.3, 0.0), (cx - 100.3, n * dx)]
    rows = barriers_along_line(g, [x1, x2], [0.01, 0.02])
    keys = [tuple(sorted((a, b))) for a, b, _ in rows]
    r1 = {tuple(sorted((a, b))): h for a, b, h in barriers_along_line(g, x1, 0.01)}
    r2 = {tuple(sorted((a, b))): h for a, b, h in barriers_along_line(g, x2, 0.02)}
    both = set(r1) & set(r2)
    ser = all(abs(dict(zip(keys, [h for *_, h in rows]))[k] - 1 / (1 / r1[k] + 1 / r2[k])) < 1e-12 for k in both)
    ok("two crossing faults: one row per face, series hydchr where both cross", len(keys) == len(set(keys)) and ser
       and len(keys) == len(set(r1) | set(r2)), f"{len(rows)} rows, {len(both)} face(s) crossed by both")


def case_layers(exe, root):
    """Layer-limited barriers, an inactive block in layer 1 on the trace, per-trace layer lists, layers=None."""
    n, dx = 41, 10.0
    idm = np.ones((3, n, n), int)
    idm[0, 24:34, 15:25] = 0                          # on the trace in layer 0
    g = grb_of(exe, root, n, dx, nlay=3, idomain=idm)
    tr = [(0.0, 3.3), (n * dx, n * dx * math.tan(math.radians(30)) + 3.3)]
    per = lambda rows: [sum(1 for a, *_ in rows if a[0] == k) for k in range(3)]  # noqa: E731
    r12 = barriers_along_line(g, tr, 0.01, layers=(1, 2))
    rall = barriers_along_line(g, tr, 0.01, layers=None)
    tr2 = [(0.0, 300.3), (n * dx, 300.3 + n * dx * math.tan(math.radians(10)))]
    rmix = barriers_along_line(g, [tr, tr2], [0.01, 0.02], layers=[(0,), (1, 2)])
    old = staircase_factor(g, [(a, b) for a, b, _ in r12])
    ok("layers (1, 2) only: no row in layer 0, the same staircase in layers 1 and 2", per(r12)[0] == 0 and
       per(r12)[1] == per(r12)[2] > 0, f"rows per layer {per(r12)} (superseded staircase_factor here: {old})")
    ok("layers=None: every layer; cells with idomain 0 skipped", per(rall)[1] == per(rall)[2] > per(rall)[0] > 0,
       f"rows per layer {per(rall)}")
    n0 = len(barriers_along_line(g, tr, 0.01, layers=(0,)))
    n1 = len(barriers_along_line(g, tr2, 0.02, layers=(1,)))
    ok("per-trace layer lists", per(rmix) == [n0, n1, n1], f"rows per layer {per(rmix)} = [{n0}, {n1}, {n1}]")


# ---------------------------------------------------------------------------------------------- curved
def case_quarter(exe, root):
    """Radial flow in the quadrant x, y > 0 (no-flow axes = the grid's west and south edges) through a
    quarter-circle fault r = 200 m (c 0.005): CHD analytic for r < 60 m (20 m) and r > 400 m (10 m).
    Truth Q/4 = (dh / (ln(a/r_in)/(2 pi T) + 1/(2 pi a b c) + ln(R/a)/(2 pi T))) / 4."""
    T, a, rin, R, c = K * B, 200.0, 60.0, 400.0, 0.005
    Qf = (20.0 - 10.0) / (math.log(a / rin) / (2 * math.pi * T) + 1 / (2 * math.pi * a * B * c) + math.log(R / a) / (2 * math.pi * T))
    Q0 = (20.0 - 10.0) / (math.log(R / rin) / (2 * math.pi * T))
    arc = [(a * math.cos(u), a * math.sin(u)) for u in np.linspace(math.radians(-2), math.radians(92), 200)]
    for dx in (10.0, 5.0):
        n = int(round(430 / dx))
        g = grb_of(exe, root, n, dx)
        X, Y = centres(n, dx)
        r = np.hypot(X, Y)
        h_in = lambda rr: 20.0 - Qf * np.log(rr / rin) / (2 * math.pi * T)  # noqa: E731
        h_out = lambda rr: 10.0 + Qf * np.log(R / rr) / (2 * math.pi * T)  # noqa: E731
        chd = [((0, i, j), float(h_in(r[i, j]) if r[i, j] < a else h_out(r[i, j])))
               for i, j in zip(*np.nonzero((r < rin) | (r > R)))]
        chd0 = [((0, i, j), float(20.0 - Q0 * np.log(r[i, j] / rin) / (2 * math.pi * T)))
                for i, j in zip(*np.nonzero((r < rin) | (r > R)))]
        new = barriers_along_line(g, arc, c)
        old, f = old_rows(g, arc, c)
        # baseline: the same radial problem without a fault (grid error of radial flow on squares)
        ws = run_dis(Path(root) / f"quarter{dx:g}_nofault", exe, n, dx, chd0)
        qb = face_flows(ws, [(a_, b_, 1.0) for a_, b_, _ in new])
        shutil.rmtree(ws)
        base = 100 * (abs(qb.sum()) / (Q0 / 4) - 1)
        out = {}
        for name, rows in (("new", new), ("unscaled", unscaled(new, c)), ("old", old)):
            ws = run_dis(Path(root) / f"quarter{dx:g}_{name}", exe, n, dx, chd, rows)
            out[name] = 100 * (abs(face_flows(ws, rows).sum()) / (Qf / 4) - 1)
            shutil.rmtree(ws)
        ok(f"quarter circle dx {dx:g}: per-face within 1 % of analytic; unscaled > +15 %; old chord factor < -5 %",
           abs(out["new"]) < 1.0 and out["unscaled"] > 15 and out["old"] < -5,
           f"per-face {out['new']:+.2f} %, unscaled {out['unscaled']:+.2f} %, old (x{f:.3f}) {out['old']:+.2f} % "
           f"(no-fault grid baseline {base:+.2f} %)")


def case_closed(exe, root):
    """Circular fault (a 150 m, c 0.005) in uniform flow G 0.01 along x, CHD = analytic outside 380 m.
    Inside gradient A = 2 c a G / (K + 2 c a) (thin resistive ring); unscaled ring: c_eff = c x 4/pi."""
    a, G, c, R = 150.0, 0.01, 0.005, 380.0
    A = 2 * c * a * G / (K + 2 * c * a)
    ce = c * 4 / math.pi
    Au = 2 * ce * a * G / (K + 2 * ce * a)
    errs = {}
    for dx in (10.0, 5.0):
        n = int(round(800 / dx)) + 1
        g = grb_of(exe, root, n, dx)
        X, Y = centres(n, dx)
        cx = n * dx / 2
        x, y = X - cx, Y - cx
        r = np.hypot(x, y)
        Bc = (A - G) * a * a
        h = np.where(r < a, -A * x, -G * x + Bc * x / np.maximum(r, 1e-9) ** 2) + 50.0
        chd = [((0, i, j), float(h[i, j])) for i, j in zip(*np.nonzero(r > R))]
        ring = [(cx + a * math.cos(u), cx + a * math.sin(u)) for u in np.linspace(0, 2 * math.pi, 361)]
        new = barriers_along_line(g, ring, c)
        out = {}
        for name, rows in (("new", new), ("unscaled", unscaled(new, c))):
            ws = run_dis(Path(root) / f"closed{dx:g}_{name}", exe, n, dx, chd, rows, strt=h)
            hh = heads(ws)[0]
            msk = r < 0.6 * a
            coef = np.linalg.lstsq(np.c_[np.ones(msk.sum()), x[msk], y[msk]], hh[msk], rcond=None)[0]
            out[name] = -coef[1]
            shutil.rmtree(ws)
        errs[dx] = (100 * (out["new"] / A - 1), 100 * (out["unscaled"] / A - 1))
    (e10, u10), (e5, u5) = errs[10.0], errs[5.0]
    # the staircase ring's position error (half a cell) gives a first-order error common to every weighting
    ok("closed circle: per-face within 1.5 % at dx 5 and converging (error halves dx 10 -> 5); unscaled > +20 %",
       abs(e5) < 1.5 and abs(e5) < 0.6 * abs(e10) and u5 > 20 and u10 > 20,
       f"inside gradient vs analytic: per-face {e10:+.2f} % (dx 10), {e5:+.2f} % (dx 5); unscaled {u10:+.2f} / "
       f"{u5:+.2f} % (thin-ring theory with c x 4/pi: {100 * (Au / A - 1):+.1f} %)")


def case_scurve(exe, root):
    """One sine wave y = 80 sin(2 pi x / 500), x = -250 .. 250 m (an open S-curve), c 0.005, uniform flow along y,
    CHD = 50 - 0.002 y outside 380 m. Truth: per-face weights at dx 2.5 m (4x finer than dx 10)."""
    c, R = 0.005, 380.0
    out = {}
    for dx in (2.5, 5.0, 10.0):
        n = int(round(800 / dx)) + 1
        g = grb_of(exe, root, n, dx)
        X, Y = centres(n, dx)
        cx = n * dx / 2
        rr = np.hypot(X - cx, Y - cx)
        chd = [((0, i, j), float(50.0 - 0.002 * (Y[i, j] - cx))) for i, j in zip(*np.nonzero(rr > R))]
        sx = np.linspace(-250, 250, 201)
        tr = [(cx + u, cx + 80 * math.sin(2 * math.pi * u / 500)) for u in sx]
        new = barriers_along_line(g, tr, c)
        variants = [("new", new)] if dx == 2.5 else [("new", new), ("unscaled", unscaled(new, c)), ("old", old_rows(g, tr, c)[0])]
        for name, rows in variants:
            ws = run_dis(Path(root) / f"s{dx:g}_{name}", exe, n, dx, chd, rows)
            out[(dx, name)] = float(face_flows(ws, rows).sum())
            shutil.rmtree(ws)
    q0 = out[(2.5, "new")]
    e = {(dx, k): 100 * (out[(dx, k)] / q0 - 1) for dx in (5.0, 10.0) for k in ("new", "unscaled", "old")}
    # open ends inside the domain: each end is placed to within half a cell, so the per-face error is first order
    ok("S-curve: per-face within 2.5 % (dx 10) and 1 % (dx 5) of the dx 2.5 truth and converging; unscaled > +10 %; "
       "old chord factor < -5 %", abs(e[(10.0, "new")]) < 2.5 and abs(e[(5.0, "new")]) < 1.0
       and abs(e[(5.0, "new")]) < 0.6 * abs(e[(10.0, "new")]) and min(e[(5.0, "unscaled")], e[(10.0, "unscaled")]) > 10
       and max(e[(5.0, "old")], e[(10.0, "old")]) < -5,
       f"dx 10 / 5: per-face {e[(10.0, 'new')]:+.2f} / {e[(5.0, 'new')]:+.2f} %, unscaled {e[(10.0, 'unscaled')]:+.2f} / "
       f"{e[(5.0, 'unscaled')]:+.2f} %, old {e[(10.0, 'old')]:+.2f} / {e[(5.0, 'old')]:+.2f} % (truth {abs(q0):.2f} m3/d)")


# ---------------------------------------------------------------------------------------------- check_hfb
def case_check(exe, root):
    """check_hfb.py on staircases: per-face PASS, unscaled WARN at 30 and 3 deg, one face family unweighted FAIL,
    NaN FAIL, a hole WARN."""
    n, dx, c = 41, 10.0, 0.005
    g = grb_of(exe, root, n, dx)
    X, Y = centres(n, dx)
    cx = n * dx / 2

    def model(tag, deg, rowfun, nan=False):
        th = math.radians(deg)
        t = np.array([math.cos(th), math.sin(th)])
        p0 = (cx + 0.37, cx + 0.21)
        tr = [tuple(np.asarray(p0) - 2000 * t), tuple(np.asarray(p0) + 2000 * t)]
        hA, _ = analytic_uniform(X, Y, p0, th, [c])
        out = (X - cx) ** 2 + (Y - cx) ** 2 > (0.45 * n * dx) ** 2
        chd = [((0, i, j), float(hA[i, j])) for i, j in zip(*np.nonzero(out))]
        rows = rowfun(barriers_along_line(g, tr, c))
        ws = Path(root) / f"check_{tag}"
        if nan:
            rows = [(a, b, (float("nan") if i == 3 else h)) for i, (a, b, h) in enumerate(rows)]
            try:
                run_dis(ws, exe, n, dx, chd, rows, strt=hA)
            except RuntimeError:
                pass                                       # MF6 may stop on NaN: check_hfb must still FAIL it
        else:
            run_dis(ws, exe, n, dx, chd, rows, strt=hA)
        p = subprocess.run([sys.executable, str(HERE / "scripts" / "check_hfb.py"), str(ws)],
                           capture_output=True, text=True, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
        shutil.rmtree(ws, ignore_errors=True)
        return p.returncode, p.stdout
    rc, s = model("weighted", 30, lambda r: r)
    ok("check_hfb: per-face weighted staircase PASS", rc == 0 and "per-face weighted" in s and "[WARN] P1 layer" not in s,
       next((l for l in s.splitlines() if "staircase" in l), "")[:150])
    rc, s = model("unscaled30", 30, lambda r: unscaled(r, c))
    ok("check_hfb: unscaled 30 deg staircase WARN", rc == 0 and "[WARN]" in s and "same hydchr" in s,
       next((l for l in s.splitlines() if "same hydchr" in l), "")[:150])
    rc, s = model("unscaled3", 3, lambda r: unscaled(r, c))
    ok("check_hfb: unscaled 3 deg staircase WARN (old rule: no warning below ~13 deg)",
       rc == 0 and "same hydchr" in s, next((l for l in s.splitlines() if "same hydchr" in l), "")[:150])
    rc, s = model("missing", 30, lambda r: [(a, b, h if a[1] == b[1] else c) for a, b, h in r])
    ok("check_hfb: y-faces left at the fault value FAIL (missing factors)", rc == 1 and "factor missing" in s,
       next((l for l in s.splitlines() if "factor missing" in l), "")[:150])
    rc, s = model("nan", 30, lambda r: r, nan=True)
    ok("check_hfb: NaN hydchr FAIL", rc == 1 and "hydchr is a finite number" in s,
       next((l for l in s.splitlines() if "finite number" in l), "")[:150])
    rc, s = model("hole", 30, lambda r: r[:40] + r[42:])
    ok("check_hfb: a two-face hole WARN", "end next to each other" in s,
       next((l for l in s.splitlines() if "next to each other" in l), "")[:150])


def case_world_disv(exe, root):
    """world=True on a rotated DIS (xorigin, yorigin, angrot) = the same rows as local coordinates; DISV: the
    template's triangle mesh with the wall as a constraint -> the same faces as the template, weights 1."""
    ws = Path(root) / "world"
    if ws.exists():
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=40, ncol=40, delr=10.0, delc=10.0, top=10.0, botm=[0.0],
                            xorigin=5000.0, yorigin=7000.0, angrot=30.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data={0: [((0, 0, 0), 0.0)]})
    sim.write_simulation(silent=True)
    subprocess.run([exe], cwd=ws, capture_output=True)
    g = Grid(ws / "gwf.dis.grb")
    loc = [(0.0, 50.3), (400.0, 50.3 + 400 * math.tan(math.radians(20)))]
    a = math.radians(30)
    wor = [(5000 + x * math.cos(a) - y * math.sin(a), 7000 + x * math.sin(a) + y * math.cos(a)) for x, y in loc]
    r1, r2 = barriers_along_line(g, loc, 1.0), barriers_along_line(g, wor, 1.0, world=True)
    ok("world=True: rotated, shifted DIS gives the local rows",
       [x[:2] for x in r1] == [x[:2] for x in r2] and max(abs(x[2] - y[2]) for x, y in zip(r1, r2)) < 1e-12,
       f"{len(r1)} rows")
    try:
        barriers_along_line(g, wor, 1.0)
        raised = False
    except ValueError:
        raised = True
    ok("world coordinates passed as local: ValueError (no face), not a silent empty list", raised)
    shutil.rmtree(ws)
    ws = Path(root) / "disv"
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    subprocess.run([sys.executable, str(HERE / "reference" / "hfb_template.py"), "--mode", "disv", "--ws", str(ws),
                    "--exe", exe], capture_output=True, text=True, env=env, check=True)
    from tools_hfb import read_hfb
    g = Grid(next(ws.glob("*.disv.grb")))
    rows = barriers_along_line(g, [(500.0, -1.0), (500.0, 101.0)], 2e-3)
    s1 = sorted(tuple(sorted((tuple(a_), tuple(b_)))) for a_, b_, _ in rows)
    s2 = sorted(tuple(sorted((tuple(b["cellid1"]), tuple(b["cellid2"])))) for b in read_hfb(ws))
    ok("DISV mesh with the wall as a constraint: the template's faces, weight 1",
       s1 == s2 and all(abs(h - 2e-3) < 1e-12 for *_, h in rows), f"{len(rows)} faces")
    shutil.rmtree(ws)


TESTS = {"straight": case_straight, "well": case_well, "centres": case_centres,
         "two": case_two, "layers": case_layers, "quarter": case_quarter,
         "closed": case_closed, "scurve": case_scurve, "check": case_check, "world_disv": case_world_disv}


# ---------------------------------------------------------------------------------------------- pytest
def _exe():
    return os.environ.get("MF6_EXE") or str(HERE.parents[1] / ".bin" / "mf6")


def _pytest_run(name, tmp_path_factory):
    RES.clear()
    TESTS[name](_exe(), tmp_path_factory.mktemp(name))
    bad = [f"{n}: {i}" for n, good, i in RES if not good]
    assert not bad, "\n".join(bad)


def test_straight(tmp_path_factory):
    _pytest_run("straight", tmp_path_factory)


def test_well(tmp_path_factory):
    _pytest_run("well", tmp_path_factory)


def test_centres(tmp_path_factory):
    _pytest_run("centres", tmp_path_factory)


def test_two(tmp_path_factory):
    _pytest_run("two", tmp_path_factory)


def test_layers(tmp_path_factory):
    _pytest_run("layers", tmp_path_factory)


def test_quarter(tmp_path_factory):
    _pytest_run("quarter", tmp_path_factory)


def test_closed(tmp_path_factory):
    _pytest_run("closed", tmp_path_factory)


def test_scurve(tmp_path_factory):
    _pytest_run("scurve", tmp_path_factory)


def test_check(tmp_path_factory):
    _pytest_run("check", tmp_path_factory)


def test_world_disv(tmp_path_factory):
    _pytest_run("world_disv", tmp_path_factory)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=_exe())
    ap.add_argument("--root", default=None)
    ap.add_argument("--only", default=",".join(TESTS))
    a = ap.parse_args()
    root = Path(a.root) if a.root else Path(tempfile.mkdtemp(prefix="test_staircase_"))
    root.mkdir(parents=True, exist_ok=True)
    for name in a.only.split(","):
        print(f"== {name}", flush=True)
        TESTS[name](str(Path(a.exe).resolve()), root)
    if not a.root:
        shutil.rmtree(root, ignore_errors=True)
    nf = sum(not good for _, good, _ in RES)
    print(f"{len(RES)} tests, {nf} failed")
    return 1 if nf else 0


if __name__ == "__main__":
    sys.exit(main())

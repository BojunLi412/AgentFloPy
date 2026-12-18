"""XSS13: generates the delivered flow simulation tasks/coverage_94/inputs/XSS13/model/ (text files only) and the two CSV files.

The site (hidden from the solver except through the files): an outwash valley aquifer, feet and days.
  parent "regional": 7 layers x 30 rows x 40 columns of 500 ft, irregular valley outline (IDOMAIN),
                     upper sand (layer 1 holds the water table, convertible; layer 2), silty fine sand (layers 3-4),
                     lower sand and gravel (layers 5-7); heterogeneous K
  child  "wellfield": replaces parent rows 12-19, columns 22-29 (all layers), 3 x 3 in plan, parent layers split
                     1 / 2 / 2 / 2 / 2 / 2 / 2 -> 13 layers x 24 rows x 24 columns of 166.67 ft
  GWF-GWF exchange with NEWTON and a ghost-node file; both models use NEWTON
  recharge (RCH), river (RIV, layer 1), outflow at the east end (GHB), three production wells in the child (WEL)
  two steady stress periods of 1 day: period 1 without the wells, period 2 with the wells
    build(ws, variant=None) writes the simulation to ws; run as a script it writes the inputs folder and runs it once.
variant (for traps and verification in model.py / verify.py):
    f            refinement factor of both grids in plan (1 = delivered model)
    fz           every layer of both grids split into fz layers
    single       one model "regional" at the child's resolution (plan and layers) over the whole valley, no exchange
    ims          (dvclose, rclose) of the flow solution instead of the delivered values
"""
from __future__ import annotations
import json, shutil, sys
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
import common as C  # noqa: E402

TID = "XSS13"
INP = C.INPUTS / TID
X0, Y0 = 1_240_000.0, 482_000.0           # lower-left corner of the regional grid (ft)
NROW, NCOL, DP = 30, 40, 500.0
BLOCK_ROWS, BLOCK_COLS = (12, 19), (22, 29)   # parent cells replaced by the child (1-based, inclusive)
NCPP = 3
UNIT_OF_LAYER = [0, 0, 1, 1, 2, 2, 2]    # parent layers -> hydrostratigraphic unit
NCPPL = [1, 2, 2, 2, 2, 2, 2]            # child layers per parent layer
IMS_DELIVERED = (0.05, 1000.0)            # OUTER/INNER_DVCLOSE (ft), RCLOSE (ft3/d) of the delivered flow.ims
GPM = 192.5                               # ft3/d per gpm (1440 / 7.48052)
RECH_IN_PER_YR = 6.0
WELLS = {   # name: (x, y, parent-layer sublayers of the child that are screened (0-based child layers), rate gpm)
    "PW-1": (X0 + 12583.33, Y0 + 7416.67, [7, 8, 9, 10], 260.0),
    "PW-2": (X0 + 13083.33, Y0 + 8583.33, [9, 10, 11, 12], 190.0),
    "PW-3": (X0 + 11916.67, Y0 + 6583.33, [7, 8], 140.0),
}
MONITOR = {  # name: (x, y, model, layer of the delivered grid (0-based) whose centre is the screen centre)
    "MW-R7": (X0 + 6750.0, Y0 + 9250.0, "regional", 5),      # lower sand and gravel, middle layer
    "MW-W2": (X0 + 12250.0, Y0 + 8083.33, "wellfield", 5),   # silty fine sand, third of its four child layers
}


def yc(x):
    return Y0 + 7500.0 + 1500.0 * np.sin(2 * np.pi * (x - X0) / 17000.0 + 0.5)


def halfwidth(x):
    return 4400.0 + 800.0 * np.cos(2 * np.pi * (x - X0) / 12000.0 + 1.0)


def yriver(x):
    return yc(x) + 700.0 * np.sin(2 * np.pi * (x - X0) / 6000.0 + 2.0)


def stage(x):
    return 792.0 - 0.0004 * (x - X0)


def surfaces(xc, yc_):
    """top and the bottoms of the three units on the PARENT cells (the child copies the parent cell it lies in)."""
    X, Y = np.meshgrid(xc, yc_)
    top = stage(X) + 8.0 + 0.006 * np.abs(Y - yriver(X)) + 2.0 * np.sin((X - X0) / 900.0) * np.cos((Y - Y0) / 700.0)
    b1 = 742.0 - 0.0004 * (X - X0) + 3.0 * np.sin((X - X0) / 2300.0 + (Y - Y0) / 3100.0)
    b2 = b1 - 40.0 - 6.0 * np.cos((X - X0) / 4100.0)
    b3 = b2 - 100.0 + 12.0 * np.sin((Y - Y0) / 2600.0 + 0.7)
    return np.round(top, 2), np.round(np.array([b1, b2, b3]), 2)


def kfield(X, Y, unit):
    mean = [60.0, 3.0, 120.0][unit]
    ph = [(0.3, 1.1, 2.0), (1.7, 0.2, 0.9), (2.6, 2.2, 0.4)][unit]
    ln = (np.log(mean) + 0.40 * np.sin(2 * np.pi * (X - X0) / 7000.0 + ph[0]) * np.cos(2 * np.pi * (Y - Y0) / 5200.0 + ph[1])
          + 0.22 * np.sin(2 * np.pi * ((X - X0) + (Y - Y0)) / 3100.0 + ph[2]))
    return np.exp(ln)


def kvratio(unit):
    return [0.1, 0.02, 0.1][unit]


class G:
    def __init__(self, x0, y0, nrow, ncol, d):
        self.x0, self.y0, self.nrow, self.ncol, self.d = x0, y0, nrow, ncol, d
        self.xc = x0 + (np.arange(ncol) + 0.5) * d
        self.yc = y0 + (nrow - np.arange(nrow) - 0.5) * d


def river_cells(g: G, active2d):
    """Cells of grid g crossed by the river curve (sampled every 5 ft); returns {(i, j): length in the cell}."""
    xs = np.arange(X0, X0 + NCOL * DP, 5.0) + 2.5
    ys = yriver(xs)
    seg = np.hypot(5.0, np.gradient(ys, xs) * 5.0)
    out = {}
    for x, y, s in zip(xs, ys, seg):
        j = int((x - g.x0) // g.d)
        i = int((g.y0 + g.nrow * g.d - y) // g.d)
        if 0 <= i < g.nrow and 0 <= j < g.ncol and x >= g.x0 and y <= g.y0 + g.nrow * g.d and active2d[i, j]:
            out[(i, j)] = out.get((i, j), 0.0) + float(s)
    return out


def exchange(gp: G, gc: G, idp, kp_of_kc, nsub, r0, c0, ncpp):
    """Exchange and ghost-node records, one per child cell face on the outline of the block (inactive parent cells
    skipped). Ordered by side (west, east, north, south), then child layer, then along the side."""
    recs = []
    nlc = len(kp_of_kc)
    def one(kc, ic, jc, i2, j2, ang, axis):
        kp = kp_of_kc[kc]
        if not (0 <= i2 < gp.nrow and 0 <= j2 < gp.ncol) or idp[kp, i2, j2] != 1:
            return
        ihc = 2 if nsub[kp] > 1 else 1
        dx, dy = gc.xc[jc] - gp.xc[j2], gc.yc[ic] - gp.yc[i2]
        off = dy if axis == "x" else dx
        gn, alpha = (-1, -1, -1), 0.0
        if abs(off) > 1e-6:
            inb, jnb = (i2 - int(np.sign(off)), j2) if axis == "x" else (i2, j2 + int(np.sign(off)))
            if 0 <= inb < gp.nrow and 0 <= jnb < gp.ncol and idp[kp, inb, jnb] == 1:
                gn, alpha = (kp, inb, jnb), abs(off) / gp.d
        recs.append(([(kp, i2, j2), (kc, ic, jc), ihc, 0.5 * gp.d, 0.5 * gc.d, gc.d, ang, float(np.hypot(dx, dy))],
                     [(kp, i2, j2), (kc, ic, jc), gn, alpha]))
    for side in "WENS":
        for kc in range(nlc):
            if side in "WE":
                for ic in range(gc.nrow):
                    jc = 0 if side == "W" else gc.ncol - 1
                    one(kc, ic, jc, r0 + ic // ncpp, c0 + jc // ncpp + (-1 if side == "W" else 1), 0.0 if side == "E" else 180.0, "x")
            else:
                for jc in range(gc.ncol):
                    ic = 0 if side == "N" else gc.nrow - 1
                    one(kc, ic, jc, r0 + ic // ncpp + (-1 if side == "N" else 1), c0 + jc // ncpp, 90.0 if side == "N" else 270.0, "y")
    # ANGLDEGX is the direction of the normal pointing away from the model-1 (parent) cell: flip by 180 degrees
    for e, _ in recs:
        e[6] = (e[6] + 180.0) % 360.0
    return [e for e, _ in recs], [g_ for _, g_ in recs]


def build(ws, variant=None):
    v = dict(variant or {})
    f = int(v.get("f", 1))
    ws = Path(ws)
    dp = DP / f
    nrow, ncol = NROW * f, NCOL * f
    gp0 = G(X0, Y0, NROW, NCOL, DP)                      # the delivered parent grid defines surfaces and outline
    top0, bot0 = surfaces(gp0.xc, gp0.yc)
    Xp0, Yp0 = np.meshgrid(gp0.xc, gp0.yc)
    act0 = np.abs(Yp0 - yc(Xp0)) < halfwidth(Xp0)
    gp = G(X0, Y0, nrow, ncol, dp)
    rep = lambda a: np.repeat(np.repeat(a, f, axis=-2), f, axis=-1)
    top, bot, act = rep(top0), rep(bot0), rep(act0)
    fz = int(v.get("fz", 1))
    # parent layers: unit 0 and 1 one layer each, unit 2 three layers of equal thickness; each split into fz
    def split(upper, lower, n):
        return [upper - (upper - lower) * (s_ + 1) / n for s_ in range(n)]
    Xr, _ = np.meshgrid(gp.xc, gp.yc)
    wt_bot = rep(np.round(stage(np.meshgrid(gp0.xc, gp0.yc)[0]) - 12.0, 2))     # bottom of the water-table layer
    assert (wt_bot > bot[0] + 5.0).all()
    pb, pu = [], []
    for u, upper_, lower_, n in ((0, top, wt_bot, 1), (0, wt_bot, bot[0], 1), (1, bot[0], bot[1], 2), (2, bot[1], bot[2], 3)):
        for b_ in split(upper_, lower_, n * fz):
            pb.append(b_); pu.append(u)
    if fz > 1:      # the water-table layer itself is not split (its upper part would be dry)
        pb, pu = [pb[fz - 1]] + pb[fz:], [0] + pu[fz:]
    botp = np.round(np.array(pb), 3)
    nlp = len(pu)
    ncppl = [NCPPL[0]] + [n for n in NCPPL[1:] for _ in range(fz)]
    idp = np.repeat(act[None].astype(int), nlp, axis=0)
    r0, r1 = (BLOCK_ROWS[0] - 1) * f, BLOCK_ROWS[1] * f
    c0, c1 = (BLOCK_COLS[0] - 1) * f, BLOCK_COLS[1] * f
    assert act[r0 - f:r1 + f, c0 - f:c1 + f].all(), "the block and its ring must lie inside the valley"
    idp[:, r0:r1, c0:c1] = 0
    # child grid
    nrc, ncc = (r1 - r0) * NCPP, (c1 - c0) * NCPP
    gc = G(X0 + c0 * dp, Y0 + (nrow - r1) * dp, nrc, ncc, dp / NCPP)
    repc = lambda a: np.repeat(np.repeat(a[..., r0:r1, c0:c1], NCPP, axis=-2), NCPP, axis=-1)
    topc, botp_c = repc(top), repc(botp)
    kp_of_kc, botc, cu = [], [], []
    upper = topc
    for kp in range(nlp):
        for b_ in split(upper, botp_c[kp], ncppl[kp]):
            botc.append(b_); kp_of_kc.append(kp); cu.append(pu[kp])
        upper = botp_c[kp]
    botc = np.round(np.array(botc), 3)

    single = bool(v.get("single"))
    if single:      # the whole valley on the child's grid: no block, no exchange
        gp = G(X0, Y0, nrow * NCPP, ncol * NCPP, dp / NCPP)
        rep3 = lambda a: np.repeat(np.repeat(a, NCPP, axis=-2), NCPP, axis=-1)
        top_s, act_s = rep3(top), rep3(act)
        bot_s, up = [], top_s
        for kp in range(nlp):
            bot_s += split(up, rep3(botp[kp]), ncppl[kp]); up = rep3(botp[kp])
        bot_s = np.round(np.array(bot_s), 3)
        idp_s = np.repeat(act_s[None].astype(int), len(cu), axis=0)
    sim = flopy.mf6.MFSimulation(sim_name="cedarflats", sim_ws=str(ws), exe_name=str(C.MF6))
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0)], time_units="DAYS")
    # solver settings of the delivered model: adequate for a head match of a few hundredths of a foot
    dvc, rcl = v.get("ims", IMS_DELIVERED)
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=dvc, inner_dvclose=dvc, rcloserecord=[rcl, "STRICT"],
                         outer_maximum=100, inner_maximum=100, linear_acceleration="BICGSTAB", filename="flow.ims")
    rech = RECH_IN_PER_YR / 12.0 / 365.25
    info = {}
    models = ([("regional", gp, idp_s, top_s, bot_s, cu)] if single else
              [("regional", gp, idp, top, botp, pu), ("wellfield", gc, None, topc, botc, cu)])
    for name, g, idom, tp, bt, kmap in models:
        gwf = flopy.mf6.ModflowGwf(sim, modelname=name, newtonoptions="NEWTON", save_flows=True)
        flopy.mf6.ModflowGwfdis(gwf, nlay=len(kmap), nrow=g.nrow, ncol=g.ncol, delr=g.d, delc=g.d, top=tp, botm=bt,
                                idomain=idom, xorigin=g.x0, yorigin=g.y0, length_units="FEET")
        X, Y = np.meshgrid(g.xc, g.yc)
        k = np.round(np.array([kfield(X, Y, u) for u in kmap]), 3)
        k33 = np.round(np.array([kfield(X, Y, u) * kvratio(u) for u in kmap]), 4)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1] + [0] * (len(kmap) - 1), k=k, k33=k33, save_specific_discharge=True)
        flopy.mf6.ModflowGwfic(gwf, strt=np.repeat(stage(X)[None] + 3.0, len(kmap), axis=0))
        a2 = np.ones((g.nrow, g.ncol), bool) if idom is None else idom[0] == 1
        # recharge: 6 in/yr, 1.5 x within 1,000 ft of the valley wall
        edge = (halfwidth(X) - np.abs(Y - yc(X))) < 1000.0
        r = np.where(edge, 1.5 * rech, rech)
        flopy.mf6.ModflowGwfrcha(gwf, recharge=np.round(r, 7))
        # river in layer 1: bed 60 ft wide, 2 ft thick, K 0.8 ft/d -> 24 ft2/d per ft of channel
        riv = [[(0, i, j), round(float(stage(g.xc[j])), 3), round(24.0 * L, 2), round(float(stage(g.xc[j])) - 6.0, 3)]
               for (i, j), L in sorted(river_cells(g, a2).items())]
        flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv, maxbound=len(riv))
        info[name] = {"nriv": len(riv), "river_length_ft": sum(x[2] for x in riv) / 24.0}
        if name == "regional":
            fg = f * (NCPP if single else 1)                     # GHB cells per delivered parent cell along the edge
            lay0 = max(n for n, u in enumerate(kmap) if u == 0)
            lay2 = [n for n, u in enumerate(kmap) if u == 2]
            ghb = []
            for i in range(g.nrow):
                if a2[i, g.ncol - 1]:
                    ghb.append([(lay0, i, g.ncol - 1), 782.0, round(400.0 / fg, 2)])
                    for l in lay2:
                        ghb.append([(l, i, g.ncol - 1), 782.0, round(1500.0 / fg / len(lay2), 2)])
            flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, maxbound=len(ghb))
        if name == "wellfield" or single:
            wel = []
            for wn, (x, y, lays0, gpm) in WELLS.items():
                lays = [1 + (l - 1) * fz + s_ for l in lays0 for s_ in range(fz)]
                j = int((x - g.x0) // g.d); i = int((g.y0 + g.nrow * g.d - y) // g.d)
                thk = [float((tp[i, j] if l == 0 else bt[l - 1, i, j]) - bt[l, i, j]) for l in lays]
                T = [float(k[l, i, j]) * t for l, t in zip(lays, thk)]
                for l, t in zip(lays, T):
                    wel.append([(l, i, j), round(-gpm * GPM * t / sum(T), 2), wn])
            for wn, (_, _, _, gpm) in WELLS.items():       # the WEL file and wells.csv agree (1 gpm = 192.5 ft3/d)
                assert abs(sum(-w[1] for w in wel if w[2] == wn) - gpm * GPM) < 0.05
            flopy.mf6.ModflowGwfwel(gwf, stress_period_data={1: wel}, maxbound=len(wel), boundnames=True)
            info["wel"] = [[list(w[0]), w[1], w[2]] for w in wel]
        flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{name}.hds", budget_filerecord=f"{name}.cbc",
                               saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    if single:
        sim.write_simulation(silent=True)
        return info
    exg, gnc = exchange(gp, gc, idp, kp_of_kc, ncppl, r0, c0, NCPP)
    ex = flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="regional", exgmnameb="wellfield", nexg=len(exg),
                                 exchangedata=exg, auxiliary=["ANGLDEGX", "CDIST"], newton=True, save_flows=True,
                                 gnc_filerecord="nested.gnc", filename="nested.gwfgwf")
    flopy.mf6.ModflowGwfgnc(ex, numgnc=len(gnc), numalphaj=1, gncdata=gnc, filename="nested.gnc")
    sim.write_simulation(silent=True)
    info["monitor_z"] = {}
    for n, (x, y, mname, l0) in MONITOR.items():
        g, tp, bt = (gp, top, botp) if mname == "regional" else (gc, topc, botc)
        j = int((x - g.x0) // g.d); i = int((g.y0 + g.nrow * g.d - y) // g.d)
        l_top, l_bot = 1 + (l0 - 1) * fz, l0 * fz          # the delivered layer l0 = these layers of a split grid
        info["monitor_z"][n] = round(float(bt[l_top - 1, i, j] + bt[l_bot, i, j]) / 2.0, 1)
    info.update({"nexg": len(exg), "child_shape": [len(kp_of_kc), nrc, ncc], "child_origin": [gc.x0, gc.y0],
                 "active_parent_cells": int(idp.sum()), "valley_cells_2d": int(act.sum())})
    return info


if __name__ == "__main__":
    if INP.exists():
        shutil.rmtree(INP)
    (INP / "model").mkdir(parents=True)
    info = build(INP / "model")
    # tidy: flopy header lines keep the date; replace them so that the files are reproducible
    for p in (INP / "model").iterdir():
        t = p.read_text().splitlines()
        if t and t[0].startswith("# File generated by Flopy"):
            p.write_text("\n".join(["# Cedar Flats wellfield model, regional + nested wellfield grid (feet, days)"] + t[1:]) + "\n")
    (INP / "wells.csv").write_text("well,x_ft,y_ft,rate_gpm\n" + "".join(
        f"{n},{x:.2f},{y:.2f},{q:.0f}\n" for n, (x, y, _, q) in WELLS.items()))
    (INP / "monitoring_wells.csv").write_text("well,x_ft,y_ft,screen_centre_elev_ft\n" + "".join(
        f"{n},{x:.2f},{y:.2f},{info['monitor_z'][n]:.1f}\n" for n, (x, y, _, _) in MONITOR.items()))
    # run the delivered model once in a scratch copy (must run as delivered)
    ws = C.scratch(TID, "delivered")
    shutil.copytree(INP / "model", ws, dirs_exist_ok=True)
    C.run_mf6(ws)
    lst = (ws / "mfsim.lst").read_text()
    print(json.dumps(info, indent=1)[:1500])
    for n in ("regional", "wellfield"):
        t = (ws / f"{n}.lst").read_text()
        k = t.rfind("VOLUME BUDGET FOR ENTIRE MODEL")
        print(n, "\n".join(l for l in t[k:k + 2600].splitlines() if "=" in l and ("RATES" not in l)))
    size = sum(p.stat().st_size for p in INP.rglob("*") if p.is_file())
    print("inputs size MB", round(size / 1e6, 2))
    C.clean_binaries(ws)

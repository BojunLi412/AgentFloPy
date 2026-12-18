"""HSS06 reference: steady seepage below and around an embankment dam with a partial cutoff wall.
A coarse valley model (parent) and a refined model of the dam foundation (child), joined by a GWF-GWF exchange with
ghost-node correction (GNC); the cutoff wall is an HFB in the child. Units: metres, days; flows reported in L/min.

    solve(variant=None, ws=None) -> dict of answers (+ "_info": states, counts, balances)

variant switches (one thing at a time; used by traps/run_traps.py and verify.py):
    f                      global refinement factor of both grids, all three directions (1 = as in the text)
    single                 one uniform grid at the child's resolution over the whole valley, no exchange
    lgr                    exchange and ghost nodes from flopy's Lgr utility instead of this file's own routine
    no_gnc, gnc_explicit   without ghost nodes / explicit ghost-node terms
    parent_active          TRAP: the parent cells replaced by the child stay active
    ihc1                   TRAP: all horizontal exchange connections entered with ihc = 1
    trench_chd_budget_only TRAP: trench inflow read from the CHD budget record alone
    ghb_cond_parent        TRAP: the blanket conductance per cell of the parent copied into the child
    wall_layers            TRAP: list of child layers (0-based) that get the wall
    y_wall                 TRAP: (y0, y1) extent of the wall
    no_k33                 TRAP: K33 not given (vertical K = horizontal K)
    m3_per_d               TRAP: flows left in m3/d
    seepage_parent_only    reservoir seepage from the parent's reservoir cells only
Run as a script: writes ref/HSS06/answer.json and prints the wall time.
"""
from __future__ import annotations
import json, sys, time, warnings
from pathlib import Path
import numpy as np
import flopy
from flopy.utils.lgrutil import Lgr

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
import common as C  # noqa: E402

warnings.filterwarnings("ignore", category=DeprecationWarning)
TID = "HSS06"
HERE = Path(__file__).resolve().parent

# ---------------------------------------------------------------- the site, exactly as the text states it
LX, LY = 1020.0, 840.0                    # model area: x downstream (east), y north; origin at the SW corner
DP = 60.0                                 # parent cell size
NROWP, NCOLP = 14, 17
UNITS = [(100.0, 88.0), (88.0, 70.0), (70.0, 46.0)]   # upper alluvium, lower alluvium, weathered rock (top, bottom)
Y_ABUT_S, Y_ABUT_N = 120.0, 720.0         # y < 120 and y > 720: abutment rock in all three units
K_H = {"sand": 2.0, "gravel": 12.0, "rock": 0.25}     # horizontal K, m/d
K_V = {"sand": 0.5, "gravel": 1.2, "rock": 0.25}      # vertical K, m/d
H_RES, X_RES = 118.0, 780.0               # reservoir level; reservoir floor is x < 780 (upstream toe of the dam)
BLANKET_K, BLANKET_B = 0.0025, 0.5        # silt blanket on the reservoir floor: K (m/d), thickness (m)
X_WALL, Y_WALL, Z_WALL = 840.0, (180.0, 540.0), 79.0  # cutoff wall: plane, extent in y, tip elevation
WALL_K_MS, WALL_B = 2.0e-8, 0.8           # wall K (m/s) and thickness (m)
X_TRENCH, Y_TRENCH = 990.0, (120.0, 720.0)            # pressure-relief trench: line x = 990 m, alluvium only
H_TRENCH = 97.0                           # water level held in the trench; fixed head in units 1 and 2
Y_SPLIT = 420.0                           # north outfall: y > 420; south outfall: y < 420
CHILD_ROWS, CHILD_COLS = (2, 13), (12, 16)            # block of parent cells replaced by the child (1-based, inclusive)
NCPP, NCPPL = 5, [4, 4, 1]                # child cells per parent cell (each horizontal direction); child layers per unit
PIEZ = {"pz_a": (894.0, 414.0, 85.75), "pz_b": (714.0, 414.0, 98.5), "pz_c": (810.0, 30.0, 79.0)}
M3D_TO_LMIN = 1000.0 / 1440.0

KEYS = ["reservoir_seepage_L_per_min", "trench_inflow_north_L_per_min", "trench_inflow_south_L_per_min",
        "head_pz_a_m", "head_pz_b_m", "head_pz_c_m"]
TOL = {"reservoir_seepage_L_per_min": ["rel", 0.03], "trench_inflow_north_L_per_min": ["rel", 0.03],
       "trench_inflow_south_L_per_min": ["rel", 0.03],
       "head_pz_a_m": ["abs", 0.25], "head_pz_b_m": ["abs", 0.25], "head_pz_c_m": ["abs", 0.25]}


def material(yc, iunit):
    if yc < Y_ABUT_S or yc > Y_ABUT_N or iunit == 2:
        return "rock"
    return "sand" if iunit == 0 else "gravel"


class Grid:
    """A regular grid inside the model area: origin (x0, y0) at its SW corner, row 0 at the north."""

    def __init__(self, x0, y0, nrow, ncol, d, tops, bots, unit_of_layer):
        self.x0, self.y0, self.nrow, self.ncol, self.d = x0, y0, nrow, ncol, d
        self.tops, self.bots, self.unit = list(tops), list(bots), list(unit_of_layer)
        self.nlay = len(self.bots)
        self.xc = x0 + (np.arange(ncol) + 0.5) * d
        self.yc = y0 + (nrow - np.arange(nrow) - 0.5) * d

    def kfields(self):
        k = np.zeros((self.nlay, self.nrow, self.ncol))
        k33 = np.zeros_like(k)
        for l in range(self.nlay):
            for i in range(self.nrow):
                m = material(self.yc[i], self.unit[l])
                k[l, i, :], k33[l, i, :] = K_H[m], K_V[m]
        return k, k33

    def contains(self, x, y):
        return self.x0 < x < self.x0 + self.ncol * self.d and self.y0 < y < self.y0 + self.nrow * self.d

    def cell(self, x, y, z):
        j = int((x - self.x0) // self.d)
        i = int((self.y0 + self.nrow * self.d - y) // self.d)
        l = [n for n in range(self.nlay) if self.bots[n] <= z < self.tops[n]][0]
        return l, i, j


def layering(f, ncppl):
    """Parent layers: every unit split into f layers. Child: ncppl[unit] layers per parent layer."""
    ptop, pbot, punit = [], [], []
    for u, (t, b) in enumerate(UNITS):
        for s in range(f):
            ptop.append(t - (t - b) * s / f)
            pbot.append(t - (t - b) * (s + 1) / f)
            punit.append(u)
    ctop, cbot, cunit, nl = [], [], [], []
    for t, b, u in zip(ptop, pbot, punit):
        n = ncppl[u]
        nl.append(n)
        for s in range(n):
            ctop.append(t - (t - b) * s / n)
            cbot.append(t - (t - b) * (s + 1) / n)
            cunit.append(u)
    return (ptop, pbot, punit), (ctop, cbot, cunit), nl


def add_packages(gwf, g: Grid, idomain, v, is_child):
    """All packages of one model, built from the site description (coordinates), for grid g."""
    nlay, nrow, ncol, d = g.nlay, g.nrow, g.ncol, g.d
    flopy.mf6.ModflowGwfdis(gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=d, delc=d, top=g.tops[0],
                            botm=g.bots, idomain=idomain, xorigin=g.x0, yorigin=g.y0, length_units="meters")
    k, k33 = g.kfields()
    if v.get("no_k33"):
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, save_flows=True)          # trap: K33 defaults to K
    else:
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k33, save_flows=True)
    flopy.mf6.ModflowGwfic(gwf, strt=100.0)
    act = np.ones((nlay, nrow, ncol), dtype=int) if idomain is None else np.asarray(idomain)
    area = d * d
    # reservoir floor: head-dependent inflow through the silt blanket, top layer, x < X_RES, full width
    cghb = BLANKET_K / BLANKET_B * area
    if is_child and v.get("ghb_cond_parent"):
        cghb = BLANKET_K / BLANKET_B * DP * DP      # trap: the per-cell value of the parent copied into the child
    ghb = [[(0, i, j), H_RES, cghb] for i in range(nrow) for j in range(ncol) if g.xc[j] < X_RES and act[0, i, j] > 0]
    if ghb:
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, maxbound=len(ghb), pname="RES", save_flows=True)
    # relief trench: fixed head in the cells that contain the line x = X_TRENCH, units 1 and 2, alluvium only
    chd = []
    jt = [j for j in range(ncol) if g.xc[j] - 0.5 * d < X_TRENCH <= g.xc[j] + 0.5 * d]
    for l in range(nlay):
        if g.unit[l] > 1:
            continue
        for i in range(nrow):
            for j in jt:
                if Y_TRENCH[0] < g.yc[i] < Y_TRENCH[1] and act[l, i, j] > 0:
                    chd.append([(l, i, j), H_TRENCH])
    if chd:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, maxbound=len(chd), pname="TRENCH", save_flows=True)
    # cutoff wall: horizontal-flow barrier on the plane x = X_WALL, from the surface down to Z_WALL
    hfb = []
    jw = [j for j in range(ncol - 1) if abs(g.xc[j] + 0.5 * d - X_WALL) < 1e-6]
    hyd = WALL_K_MS * 86400.0 / WALL_B              # hydraulic characteristic = K / thickness, 1/d
    for j in jw:
        for l in range(nlay):
            if v.get("wall_layers") is not None:
                if l not in v["wall_layers"]:
                    continue
            elif g.bots[l] < Z_WALL - 1e-6:
                continue
            yw = v.get("y_wall", Y_WALL)
            for i in range(nrow):
                if yw[0] < g.yc[i] < yw[1] and act[l, i, j] > 0 and act[l, i, j + 1] > 0:
                    hfb.append([(l, i, j), (l, i, j + 1), hyd])
    if hfb and not v.get("no_wall"):
        flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=hfb, maxhfb=len(hfb))
    name = gwf.name
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord=f"{name}.hds", budget_filerecord=f"{name}.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    return {"nghb": len(ghb), "ghb_area_m2": len(ghb) * area, "nhfb": len(hfb), "nchd": len(chd), "hfb_cols": jw,
            "wall_area_m2": sum(d * (g.tops[e[0][0]] - g.bots[e[0][0]]) for e in hfb)}


def hand_exchange(gp: Grid, gc: Grid, mask, f):
    """Exchange and ghost-node data built directly from the two grids (independent of flopy's Lgr utility).
    One record per child cell face on the outline of the child; ihc = 2 where the parent layer is split vertically;
    ghost node in the parent cell at the child cell's position along the face, one contributing neighbour."""
    n5 = NCPP
    r0, c0 = (CHILD_ROWS[0] - 1) * f, (CHILD_COLS[0] - 1) * f
    exg, gnc = [], []
    for kc in range(gc.nlay):
        kp = [n for n in range(gp.nlay) if gp.bots[n] - 1e-9 <= gc.bots[kc] and gc.tops[kc] <= gp.tops[n] + 1e-9][0]
        nsub = sum(1 for n in range(gc.nlay) if gp.bots[kp] - 1e-9 <= gc.bots[n] and gc.tops[n] <= gp.tops[kp] + 1e-9)
        ihc = 2 if nsub > 1 else 1
        for ic in range(gc.nrow):
            for jc in range(gc.ncol):
                ip, jp = r0 + ic // n5, c0 + jc // n5
                sides = []
                if jc == 0:
                    sides.append((ip, jp - 1, 180.0, "x"))
                if jc == gc.ncol - 1:
                    sides.append((ip, jp + 1, 0.0, "x"))
                if ic == 0:
                    sides.append((ip - 1, jp, 90.0, "y"))
                if ic == gc.nrow - 1:
                    sides.append((ip + 1, jp, 270.0, "y"))
                for (i2, j2, ang_from_child, axis) in sides:
                    if not (0 <= i2 < gp.nrow and 0 <= j2 < gp.ncol) or mask[kp, i2, j2] == 0:
                        continue
                    ang = (ang_from_child + 180.0) % 360.0          # normal pointing away from the parent cell
                    dx, dy = gc.xc[jc] - gp.xc[j2], gc.yc[ic] - gp.yc[i2]
                    exg.append([(kp, i2, j2), (kc, ic, jc), ihc, 0.5 * gp.d, 0.5 * gc.d, gc.d, ang,
                                float(np.hypot(dx, dy))])            # CDIST: horizontal distance of the centres
                    # ghost node: offset of the child cell centre along the face, relative to the parent cell centre
                    off = dy if axis == "x" else dx
                    if abs(off) < 1e-9:
                        gnc.append([(kp, i2, j2), (kc, ic, jc), (-1, -1, -1), 0.0])
                        continue
                    if axis == "x":
                        inb, jnb = i2 - int(np.sign(off)), j2      # y up = row index down
                    else:
                        inb, jnb = i2, j2 + int(np.sign(off))
                    if 0 <= inb < gp.nrow and 0 <= jnb < gp.ncol and mask[kp, inb, jnb] != 0:
                        gnc.append([(kp, i2, j2), (kc, ic, jc), (kp, inb, jnb), abs(off) / gp.d])
                    else:
                        gnc.append([(kp, i2, j2), (kc, ic, jc), (-1, -1, -1), 0.0])
    return exg, {"numgnc": len(gnc), "numalphaj": 1, "gncdata": gnc}


def budget_sum(ws, name, text):
    cbc = flopy.utils.CellBudgetFile(str(Path(ws) / f"{name}.cbc"), precision="double")
    names = [n.decode().strip() for n in cbc.get_unique_record_names()]
    if text not in names:
        return 0.0
    return sum(float(rec["q"].sum()) for rec in cbc.get_data(text=text))


def trench_inflow(ws, name, g: Grid, chd_only=False):
    """Water entering the trench cells (m3/d), split at Y_SPLIT, for the model that holds the trench.
    The CHD record of MF6 holds only the flow through connections inside the model; what the trench cells receive
    through the GWF-GWF exchange is in the exchange record (FLOW-JA-FACE, list type) of the same budget file."""
    cbc = flopy.utils.CellBudgetFile(str(Path(ws) / f"{name}.cbc"), precision="double")
    ncpl = g.nrow * g.ncol
    per_cell = {}
    chd = cbc.get_data(text="CHD")[0]
    for node, q in zip(chd["node"], chd["q"]):
        per_cell[int(node)] = -float(q)             # CHD q < 0: water leaves the model through the fixed head
    nx = 0
    if not chd_only:
        for rec in cbc.get_data(text="FLOW-JA-FACE"):
            if isinstance(rec, np.recarray) and "node2" in rec.dtype.names:
                for node, q in zip(rec["node"], rec["q"]):
                    if int(node) in per_cell:
                        per_cell[int(node)] += float(q)   # q > 0: flow into this model's cell from the other model
                        nx += 1
    north = sum(q for n, q in per_cell.items() if g.yc[((n - 1) % ncpl) // g.ncol] > Y_SPLIT)
    south = sum(q for n, q in per_cell.items() if g.yc[((n - 1) % ncpl) // g.ncol] < Y_SPLIT)
    return north, south, nx, min(per_cell.values())


def solve(variant=None, ws=None):
    v = dict(variant or {})
    f = int(v.get("f", 1))                       # global refinement factor of both grids (verification)
    ws = Path(ws) if ws else C.scratch(TID, "ref")
    sim = flopy.mf6.MFSimulation(sim_name="dam", sim_ws=str(ws), exe_name=str(C.MF6))
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="days")
    dvc = v.get("dvclose", 1e-9)
    flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=dvc, inner_dvclose=dvc / 10,
                         rcloserecord=[v.get("rclose", 1e-6), "STRICT"], outer_maximum=200, inner_maximum=500,
                         linear_acceleration="BICGSTAB")
    info = {"ws": str(ws)}
    (pt, pb, pu), (ct, cb, cu), nl = layering(f, NCPPL)
    if v.get("single"):
        # one uniform grid at the child's resolution over the whole valley (independent check, no exchange)
        d = DP / f / NCPP
        g = Grid(0.0, 0.0, int(round(LY / d)), int(round(LX / d)), d, ct, cb, cu)
        gwf = flopy.mf6.ModflowGwf(sim, modelname="valley", save_flows=True)
        info["valley"] = add_packages(gwf, g, None, v, False)
        grids = {"valley": g}
        parent_name = "valley"
    else:
        dp = DP / f
        nrowp, ncolp = NROWP * f, NCOLP * f
        gp = Grid(0.0, 0.0, nrowp, ncolp, dp, pt, pb, pu)
        mask = np.ones((len(pb), nrowp, ncolp), dtype=int)
        r0, r1 = (CHILD_ROWS[0] - 1) * f, CHILD_ROWS[1] * f
        c0, c1 = (CHILD_COLS[0] - 1) * f, CHILD_COLS[1] * f
        mask[:, r0:r1, c0:c1] = 0
        botp = np.array(pb)[:, None, None] * np.ones((1, nrowp, ncolp))
        lgr = Lgr(len(pb), nrowp, ncolp, dp, dp, pt[0], botp, refine_mask=mask, ncpp=NCPP, ncppl=nl)
        nlc, nrc, ncc = lgr.get_shape()
        xll, yll = lgr.get_lower_left()
        gc = Grid(xll, yll, nrc, ncc, dp / NCPP, ct, cb, cu)
        assert nlc == len(cb) and np.allclose(lgr.botm[:, 0, 0], cb)
        if f == 1:   # what the text states
            assert (len(pb), nrowp, ncolp) == (3, 14, 17) and pb == [88.0, 70.0, 46.0]
            assert (nlc, nrc, ncc) == (9, 60, 25) and (xll, yll) == (660.0, 60.0) and gc.d == 12.0
            assert np.allclose(cb, [97, 94, 91, 88, 83.5, 79, 74.5, 70, 46])
            assert int((mask == 0).sum()) == 12 * 5 * 3 == 180 and int(mask.sum()) == 534
        idp = mask.copy()
        if v.get("parent_active"):
            idp = np.ones_like(mask)                # trap: the replaced parent cells are left active
        gwfp = flopy.mf6.ModflowGwf(sim, modelname="parent", save_flows=True)
        info["parent"] = add_packages(gwfp, gp, idp, v, False)
        gwfc = flopy.mf6.ModflowGwf(sim, modelname="child", save_flows=True)
        info["child"] = add_packages(gwfc, gc, None, v, True)
        # Reference: exchange and ghost nodes built in this file (every offset connection of every layer gets a
        # ghost node). flopy 3.11.0 Lgr.get_exchange_data() gives the same exchange records, but
        # Lgr.get_gnc_data() writes corrections for the connections of parent layer 1 only (variant "lgr").
        if v.get("lgr"):
            exg = lgr.get_exchange_data(angldegx=True, cdist=True)
            gnc = lgr.get_gnc_data()
        else:
            exg, gnc = hand_exchange(gp, gc, mask, f)
            if f == 1:
                e_l = {(tuple(e[0]), tuple(e[1])): e[2:7] for e in lgr.get_exchange_data(angldegx=True, cdist=True)}
                assert len(e_l) == len(exg) and all(np.allclose(e_l[(tuple(e[0]), tuple(e[1]))], e[2:7]) for e in exg)
        if v.get("ihc1"):
            for e in exg:
                if e[2] == 2:
                    e[2] = 1                        # trap: every horizontal connection entered as ihc = 1
        info["nexg"] = len(exg)
        info["n_ihc2"] = sum(1 for e in exg if e[2] == 2)
        kw = {} if v.get("no_gnc") else {"gnc_filerecord": "dam.gnc"}
        ex = flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="parent", exgmnameb="child", nexg=len(exg),
                                     exchangedata=exg, auxiliary=["ANGLDEGX", "CDIST"], print_flows=True,
                                     save_flows=True, filename="dam.gwfgwf", **kw)
        if not v.get("no_gnc"):
            info["numgnc"] = gnc["numgnc"]
            info["n_gnc_with_correction"] = sum(1 for r in gnc["gncdata"] if r[-1] > 0)
            flopy.mf6.ModflowGwfgnc(ex, numgnc=gnc["numgnc"], numalphaj=gnc["numalphaj"], gncdata=gnc["gncdata"],
                                    explicit=bool(v.get("gnc_explicit")), filename="dam.gnc")
        grids = {"parent": gp, "child": gc}
        parent_name = "parent"
        if f == 1 and not any(v.get(x) for x in ("parent_active", "wall_layers", "no_wall", "y_wall")):
            # counts and totals that follow from the text
            assert len(exg) == 2 * 60 * 9 + 2 * 25 * 9 == 1530
            assert info["parent"]["nghb"] == 158 and info["child"]["nghb"] == 600
            assert abs(info["parent"]["ghb_area_m2"] + info["child"]["ghb_area_m2"] - X_RES * LY) < 1e-6
            assert info["child"]["nhfb"] == 30 * 6 == 180 and info["parent"]["nhfb"] == 0
            assert abs(info["child"]["wall_area_m2"] - 360.0 * 21.0) < 1e-6 and info["child"]["hfb_cols"] == [14]
            assert info["parent"]["nchd"] == 20 and info["child"]["nchd"] == 0
            if not v.get("no_gnc") and not v.get("lgr"):
                assert info["n_gnc_with_correction"] == 1530 * 4 // 5 == 1224
    sim.write_simulation(silent=True)
    info["mf6_s"] = C.run_mf6(ws)

    out = {}
    heads = {n: flopy.utils.HeadFile(str(ws / f"{n}.hds")).get_data() for n in grids}
    res = sum(budget_sum(ws, n, "GHB") for n in grids)
    if v.get("seepage_parent_only"):
        res = budget_sum(ws, parent_name, "GHB")    # the reservoir cells of one model only
    out["reservoir_seepage_L_per_min"] = res * M3D_TO_LMIN
    qn, qs, nx, qmin = trench_inflow(ws, parent_name, grids[parent_name], chd_only=bool(v.get("trench_chd_budget_only")))
    out["trench_inflow_north_L_per_min"], out["trench_inflow_south_L_per_min"] = qn * M3D_TO_LMIN, qs * M3D_TO_LMIN
    info["n_exchange_flows_into_trench_cells"] = nx
    info["min_net_inflow_of_a_trench_cell_m3_per_d"] = qmin
    for p, (x, y, z) in PIEZ.items():
        n = "valley" if v.get("single") else ("child" if grids["child"].contains(x, y) else "parent")
        l, i, j = grids[n].cell(x, y, z)
        if v.get("piez_cell") and p in v["piez_cell"]:
            n, (l, i, j) = v["piez_cell"][p]
        out[f"head_{p}_m"] = float(heads[n][l, i, j])
        info[f"cell_{p}"] = (n, l + 1, i + 1, j + 1)
    if v.get("m3_per_d"):
        for k in out:
            if k.endswith("L_per_min"):
                out[k] /= M3D_TO_LMIN                # trap: m3/d reported as L/min
    # states and balances
    info["balance_L_per_min"] = (sum(budget_sum(ws, n, "GHB") for n in grids) - qn - qs) * M3D_TO_LMIN
    info["chd_budget_record_L_per_min"] = -budget_sum(ws, parent_name, "CHD") * M3D_TO_LMIN
    for n, g in grids.items():
        h = heads[n]
        hh = np.where(np.abs(h) > 1e20, np.nan, h)
        info[f"{n}_hmin"], info[f"{n}_hmax"] = float(np.nanmin(hh)), float(np.nanmax(hh))
        xx = np.broadcast_to(g.xc[None, :], hh[0].shape)
        yy = np.broadcast_to(g.yc[:, None], hh[0].shape)
        dn = hh[0][(xx > X_RES + 180.0) & (yy > Y_ABUT_S) & (yy < Y_ABUT_N)]
        info[f"{n}_hmax_top_valley_floor_downstream_of_toe"] = float(np.nanmax(dn)) if dn.size and np.isfinite(dn).any() else None
        lst = (ws / f"{n}.lst").read_text()
        k = lst.rfind("PERCENT DISCREPANCY")
        info[f"{n}_percent_discrepancy"] = float(lst[k:].split("=")[1].split()[0])
    out["_info"] = info
    return out


if __name__ == "__main__":
    t0 = time.time()
    a = solve()
    info = a.pop("_info")
    dt = time.time() - t0
    assert [k for k in a] == KEYS
    (HERE / "answer.json").write_text(json.dumps(a, indent=1))
    print(json.dumps(a, indent=1))
    print(json.dumps(info, indent=1, default=str))
    print(f"wall time {dt:.1f} s")

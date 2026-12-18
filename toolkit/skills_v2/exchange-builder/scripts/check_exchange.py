"""Post-run checks for a MODFLOW 6 simulation with several models joined by GWF-GWF, GWT-GWT or GWE-GWE
exchanges (split domains, LGR parent/child). Exit code 1 if any check FAILs.

Usage:
  python check_exchange.py WS [--tol 1] [--cont-ratio 5]
                              [--ref REFWS [--ref-tol V] [--exclude-r R]]
                              [--thiem Q T R1 R2 [R3 ...]]
                              [--gnc on|off] [--xt3d on|off]

Checks (one [PASS]/[FAIL]/[WARN]/[INFO]/[SKIP] line each; exit code 1 only on a FAIL; SKIP = output or
option missing, not checked; INFO = no effect on this run):
  1. layout, from the input files (runs even when MF6 failed):
     - every exchange names models of mfsim.nam, and both models are in ONE solution (P11, P16)
     - geometry of every row (DIS/DISV grids, world coordinates from the .grb XORIGIN/YORIGIN):
       cellids active in their own model with MODEL 1 FIRST and the two cells sharing a face (P1);
       IHC matches the geometry (side by side = IHC>0, stacked = 0); HWVA = shared face width (IHC>0)
       or plan overlap area (IHC=0); CL1/CL2 = centre-to-face distances; aux ANGLDEGX = outward normal
       of model 1's face; aux CDIST = centre distance (P2, P7). ANGLDEGX / CDIST are judged only where MF6
       reads them (XT3D on the exchange, K22/ANGLE1, specific discharge: NPF SAVE_SPECIFIC_DISCHARGE, GWT DSP,
       GWE CND, PRT; GWT-GWT never reads CDIST), else INFO. A used CDIST off by <= 25 % (e.g. CL1 + CL2 on an
       offset coarse-fine face) is INFO, <= x2 WARN, more FAIL (P7: x30 -> specific discharge up to 6 % off)
     - every face between active cells of the two models has an exchange row (P2)
     - no active cell of one GWF model overlaps an active cell of another (parent IDOMAIN 0 under the
       child, P4); child placed by XORIGIN/YORIGIN (P9)
     MF6 never uses XORIGIN / YORIGIN when solving: when the origins leave rows whose cells share no face but
     one move of model 2 makes every row fit, that is an INFO line and the checks above are judged at that
     placement (v2.6.3); rows no single move fits stay a FAIL (wrong cellid or model order)
     - coarse-fine rows (centres offset along the face) covered by GNC or XT3D on the exchange (P3)
     - transport: a GWT-GWT (GWE-GWE) exchange for every GWF-GWF pair whose two models both carry a
       GWT (GWE) model, with the same rows and gwfmodelname1/2 (P5, P15); its ADV_SCHEME and
       DSP/CND XT3D switch equal to the models' (P6)
  2. mfsim.lst Normal termination (prints the ERROR REPORT if not); the output checks need it
  3. every model's worst budget PERCENT DISCREPANCY <= --tol (%)
  4. exchange consistency at every saved time: flow (mass, energy) out of model 1 across each row =
     flow into model 2 (budget files; needs SAVE_FLOWS on the exchange), and the .lst exchange totals
  5. interface continuity: the head (C, T) gradient across each exchange row is at most --cont-ratio
     times the largest gradient between the two cells and their own in-model neighbours
  6. --ref: head (C, T at up to 5 saved times) at every active cell centre of every model vs a reference
     simulation (one model, or several) at the same world point; cells within --exclude-r of a WEL
     cell skipped; PASS if max |err| <= --ref-tol (default 1 % of the reference range)
  7. --thiem: h(r) - h(r1) at r_i (mean of 4 directions from the WEL cell centre, read across all
     models) vs |Q|/(2 pi T) ln(r_i/r1); max rel. error <= 5 %
"""

from __future__ import annotations

import argparse
import re
import sys
from math import log, pi
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tools_exchange as TX  # noqa: E402

TEXT = {"GWF6": "HEAD", "GWT6": "CONCENTRATION", "GWE6": "TEMPERATURE"}
results = []


def report(status, name, detail=""):
    results.append(status)
    print(f"[{status}] {name}" + (f": {detail}" if detail else ""))


def same_family(e):
    a, b = e.etype.split("-")
    return a == b and a in ("GWF6", "GWT6", "GWE6")


# ------------------------------------------------------------------------------------------ geometry
def row_geometry(e, g1, g2):
    """Problems of each row: list of (check name, message). Also returns the coarse-fine row count."""
    bad = {k: [] for k in ("cell", "ihc", "hwva", "cl", "ang", "cdist", "cdist_ratio")}
    offset = 0
    for r, (c1, c2, ihc, cl1, cl2, hwva, aux, bn) in enumerate(e.rows):
        tag = f"row {r + 1} {tuple(v + 1 for v in c1)}-{tuple(v + 1 for v in c2)}"
        n1, n2 = g1.node(c1), g2.node(c2)
        if n1 is None or n2 is None:
            bad["cell"].append(f"{tag}: cellid outside its model")
            continue
        (k1, i1), (k2, i2) = g1.kc(n1), g2.kc(n2)
        if g1.idomain[k1, i1] <= 0 or g2.idomain[k2, i2] <= 0:
            bad["cell"].append(f"{tag}: inactive cell (IDOMAIN <= 0)")
            continue
        p1, p2 = g1.polys[i1], g2.polys[i2]
        t1, b1, t2, b2 = g1.top[k1, i1], g1.bot[k1, i1], g2.top[k2, i2], g2.bot[k2, i2]
        zover = min(t1, t2) - max(b1, b2)
        face = TX.shared_face(p1, p2)
        c1xy = np.array([g1.xc[i1], g1.yc[i1]])
        c2xy = np.array([g2.xc[i2], g2.yc[i2]])
        stacked = abs(b1 - t2) < 1e-6 * max(1.0, abs(b1)) or abs(b2 - t1) < 1e-6 * max(1.0, abs(b2))
        if face is not None and zover > 1e-9:
            w, mid, nrm = face
            if ihc == 0:
                bad["ihc"].append(f"{tag}: IHC=0 but the cells are side by side")
            if abs(hwva - w) > 1e-3 * w:
                bad["hwva"].append(f"{tag}: HWVA {hwva:g} vs shared face width {w:g}")
            d1, d2 = abs((mid - c1xy) @ nrm), abs((c2xy - mid) @ nrm)
            if abs(cl1 - d1) > 1e-3 * max(d1, 1e-9) + 1e-6 or abs(cl2 - d2) > 1e-3 * max(d2, 1e-9) + 1e-6:
                bad["cl"].append(f"{tag}: CL1/CL2 {cl1:g}/{cl2:g} vs centre-to-face {d1:g}/{d2:g}")
            dv = c2xy - c1xy
            tang = dv - (dv @ nrm) * nrm
            if np.hypot(*tang) > 1e-6 * max(np.hypot(*dv), 1.0):
                offset += 1
            if "ANGLDEGX" in aux:
                ang = np.degrees(np.arctan2(nrm[1], nrm[0])) % 360.0
                if min(abs(aux["ANGLDEGX"] - ang) % 360, 360 - abs(aux["ANGLDEGX"] - ang) % 360) > 1e-3:
                    bad["ang"].append(f"{tag}: ANGLDEGX {aux['ANGLDEGX']:g} vs outward normal {ang:g}")
            if "CDIST" in aux:
                cd = float(np.hypot(*dv))
                if abs(aux["CDIST"] - cd) > 1e-3 * cd:
                    bad["cdist"].append(f"{tag}: CDIST {aux['CDIST']:g} vs centre distance {cd:g}"
                                        + (" (= CL1 + CL2, the normal distance)"
                                           if abs(aux["CDIST"] - (cl1 + cl2)) <= 1e-3 * (cl1 + cl2) else ""))
                    bad["cdist_ratio"].append(aux["CDIST"] / cd if cd > 0 else np.inf)
        elif stacked and TX.plan_overlap(p1, p2) > 1e-9:
            A = TX.plan_overlap(p1, p2)
            if ihc != 0:
                bad["ihc"].append(f"{tag}: IHC={ihc} but the cells are stacked")
            if abs(hwva - A) > 1e-3 * A:
                bad["hwva"].append(f"{tag}: vertical HWVA {hwva:g} vs plan overlap area {A:g}")
            if "CDIST" in aux:
                cd = abs(0.5 * (t1 + b1) - 0.5 * (t2 + b2))
                if abs(aux["CDIST"] - cd) > 1e-3 * cd:
                    bad["cdist"].append(f"{tag}: CDIST {aux['CDIST']:g} vs centre elevation difference {cd:g}")
                    bad["cdist_ratio"].append(aux["CDIST"] / cd if cd > 0 else np.inf)
        else:
            d = float(np.hypot(*(c2xy - c1xy)))
            bad["cell"].append(f"{tag}: the cells share no face (centres {d:.4g} m apart): wrong cellid order, "
                               "model order or XORIGIN/YORIGIN")
    return bad, offset


class Shifted:
    """A model grid moved by (dx, dy) in plan: the placement the exchange rows imply. MF6 never uses XORIGIN /
    YORIGIN when solving (an exchange connects cells through CL1, CL2, HWVA and IHC only), so origins that do not put
    the two models side by side are no error of the run (v2.6.3)."""

    def __init__(self, g, dx, dy):
        self.g, self.dx, self.dy = g, float(dx), float(dy)
        self.polys = [np.asarray(q, float) + np.array([self.dx, self.dy]) for q in g.polys]
        self.xc, self.yc = np.asarray(g.xc, float) + self.dx, np.asarray(g.yc, float) + self.dy

    def __getattr__(self, name):
        return getattr(self.g, name)

    def cell_at(self, x, y):
        return self.g.cell_at(x - self.dx, y - self.dy)


def rows_offset(e, g1, g2):
    """(dx, dy) to move model 2 by so that every exchange row joins two cells sharing a face (or stacked), when the
    XORIGIN / YORIGIN placement leaves rows whose cells share no face; None when the origins already fit, or when no
    single move fits every row (then the rows themselves are wrong: wrong cellid order, model order, ...)."""
    bad, _ = row_geometry(e, g1, g2)
    if not bad["cell"] or any("outside its model" in x or "inactive" in x for x in bad["cell"]):
        return None
    if overlap_count(g1, g2) + overlap_count(g2, g1) == 0 and interface_pairs(g1, g2):
        return None              # the origins place the models side by side: the rows are wrong, not the origins (P1)
    for c1, c2, ihc, cl1, cl2, hwva, aux, bn in e.rows[:1]:
        n1, n2 = g1.node(c1), g2.node(c2)
        if n1 is None or n2 is None:
            return None
        i1, i2 = g1.kc(n1)[1], g2.kc(n2)[1]
        c1xy, c2xy = np.array([g1.xc[i1], g1.yc[i1]]), np.array([g2.xc[i2], g2.yc[i2]])
        poly1, poly2 = np.asarray(g1.polys[i1], float), np.asarray(g2.polys[i2], float)
        cands = [c1xy - c2xy] if ihc == 0 else []
        if ihc != 0:                                  # centres CL1 + CL2 apart across each face of cell 1
            cen = poly1.mean(axis=0)
            for a, b in zip(poly1, np.roll(poly1, -1, axis=0)):
                v = 0.5 * (a + b) - cen
                if np.hypot(*v) > 0:
                    cands.append(c1xy + v / np.hypot(*v) * (cl1 + cl2) - c2xy)
        cands += [v1 - v2 for v1 in poly1 for v2 in poly2]      # a vertex of cell 2 on a vertex of cell 1
        best, have = None, set()
        for r in e.rows:
            a, b = g1.node(r[0]), g2.node(r[1])
            if a is not None and b is not None:
                have.add((a, b))
        for t in cands:
            g2s = Shifted(g2, *t)
            b2, _ = row_geometry(e, g1, g2s)
            if b2["cell"]:
                continue
            # of the placements every row fits, the one with the fewest row problems, overlapping cells and faces
            # without a row (a model placed on the wrong side of the face fits the rows too)
            key = (sum(len(v) for k, v in b2.items() if k != "cdist_ratio"),
                   overlap_count(g1, g2s) + overlap_count(g2s, g1),
                   len(interface_pairs(g1, g2s) - have) if e.etype == "GWF6-GWF6" else 0, float(np.hypot(*t)))
            if best is None or key < best[0]:
                best = (key, t)
        return None if best is None else (float(best[1][0]), float(best[1][1]))
    return None


def interface_pairs(g1, g2):
    """{(node1, node2)} of every face between an active cell of model 1 and one of model 2 (probes at edge
    midpoints and below cell bottoms, from both sides)."""
    pairs = set()

    def probe(ga, gb, flip):
        for ic, p in enumerate(ga.polys):
            cen = p.mean(axis=0)
            for a, b in zip(p, np.roll(p, -1, axis=0)):
                mid = 0.5 * (a + b)
                L = float(np.hypot(*(b - a)))
                if L == 0:
                    continue
                q = mid + (mid - cen) / max(np.hypot(*(mid - cen)), 1e-12) * 1e-3 * L
                jb = gb.cell_at(*q)
                if jb is None:
                    continue
                for ka in range(ga.nlay):
                    if ga.idomain[ka, ic] <= 0:
                        continue
                    for kb in range(gb.nlay):
                        if gb.idomain[kb, jb] <= 0:
                            continue
                        if min(ga.top[ka, ic], gb.top[kb, jb]) - max(ga.bot[ka, ic], gb.bot[kb, jb]) > 1e-9:
                            n = (ka * ga.ncpl + ic, kb * gb.ncpl + jb)
                            pairs.add(n[::-1] if flip else n)
            # vertical: the cell below the bottom of an active cell, when this model has none there
            jb = gb.cell_at(*cen)
            if jb is None:
                continue
            for ka in range(ga.nlay):
                if ga.idomain[ka, ic] <= 0 or (ka + 1 < ga.nlay and ga.idomain[ka + 1, ic] > 0):
                    continue
                z = ga.bot[ka, ic] - 1e-6
                for kb in range(gb.nlay):
                    if gb.idomain[kb, jb] > 0 and gb.bot[kb, jb] <= z <= gb.top[kb, jb]:
                        n = (ka * ga.ncpl + ic, kb * gb.ncpl + jb)
                        pairs.add(n[::-1] if flip else n)
    probe(g1, g2, False)
    probe(g2, g1, True)
    return pairs


def overlap_count(ga, gb):
    """Number of active cells of model b whose centre lies in an active cell of model a (vertical overlap)."""
    n = 0
    for ic in range(gb.ncpl):
        ja = ga.cell_at(gb.xc[ic], gb.yc[ic])
        if ja is None:
            continue
        for kb in range(gb.nlay):
            if gb.idomain[kb, ic] <= 0:
                continue
            zm = 0.5 * (gb.top[kb, ic] + gb.bot[kb, ic])
            for ka in range(ga.nlay):
                if ga.idomain[ka, ja] > 0 and ga.bot[ka, ja] < zm < ga.top[ka, ja]:
                    n += 1
                    break
    return n


# ------------------------------------------------------------------------------------------ input checks
def opt_text(path, block="OPTIONS"):
    try:
        lines = TX._lines(path)
    except Exception:
        return {}
    d = {}
    for o in TX._block(lines, block):
        s = o.split()
        d[s[0].upper()] = " ".join(s[1:]).upper() if len(s) > 1 else True
    return d


def model_scheme(m):
    adv = m.pkgs("ADV6")
    if not adv:
        return "NONE"
    return str(opt_text(adv[0][1]).get("SCHEME", "UPSTREAM")).upper()


def model_xt3d_off(m):
    p = m.pkgs("DSP6") or m.pkgs("CND6")
    return bool(p) and "XT3D_OFF" in opt_text(p[0][1])


def _npf_opts_and_arrays(m):
    """(NPF option names, GRIDDATA array names) of a GWF model."""
    npf = m.pkgs("NPF6")
    if not npf:
        return set(), set()
    opts = set(opt_text(npf[0][1]))
    try:
        names = {r.split()[0].upper() for r in TX._block(TX._lines(npf[0][1]), "GRIDDATA") if r.split()}
    except Exception:                                         # noqa: BLE001
        names = set()
    return opts, names


def spdis_reasons(lay, gwfs):
    """Why MF6 computes the specific discharge of these GWF models (then it reads the exchange ANGLDEGX and
    CDIST): NPF SAVE_SPECIFIC_DISCHARGE, a coupled GWT model with DSP, GWE with CND, or a coupled PRT model."""
    why = []
    for g in gwfs:
        m = lay["models"].get(g)
        if m is None or m.mtype != "GWF6":
            continue
        if "SAVE_SPECIFIC_DISCHARGE" in _npf_opts_and_arrays(m)[0]:
            why.append(f"{m.name} NPF SAVE_SPECIFIC_DISCHARGE")
        for mt, ft in (("GWT6", "DSP6"), ("GWE6", "CND6")):
            for t in TX.coupled(lay, g, mt):
                if t in lay["models"] and lay["models"][t].pkgs(ft):
                    why.append(f"{mt[:3]} {t.lower()} {ft[:3]} (dispersion uses the specific discharge)")
        for x in lay["exchanges"]:
            if x.etype == "GWF6-PRT6" and x.m1 == g:
                why.append(f"PRT {x.m2.lower()}")
    return why


def aux_use(lay, e):
    """(reasons ANGLDEGX is used, reasons CDIST is used) for exchange e (empty list = MF6 ignores it in this run).
    GWF-GWF: ANGLDEGX for XT3D on the exchange, horizontal anisotropy (K22/ANGLE1) and specific discharge;
    CDIST only for the specific discharge of the exchange cells (exchange-builder P7: 0 m on the heads).
    GWT-GWT / GWE-GWE: ANGLDEGX for dispersion (DSP / CND); CDIST is not read by GWT-GWT (flopy dfn); GWE-GWE
    reads it like GWF-GWF. The flow models are the GWF models of the exchange (gwfmodelname1/2)."""
    fam = e.etype[:4]
    if fam == "GWF6":
        gwfs = [e.m1, e.m2]
    else:
        gwfs = [str(e.options.get("GWFMODELNAME1", "")).upper(), str(e.options.get("GWFMODELNAME2", "")).upper()]
    sp = spdis_reasons(lay, gwfs)
    ang, cd = [], []
    if fam == "GWF6":
        if "XT3D" in e.options:
            ang.append("XT3D on the exchange")
        for g in gwfs:
            m = lay["models"].get(g)
            if m is not None:
                arrays = _npf_opts_and_arrays(m)[1]
                if arrays & {"K22", "ANGLE1"}:
                    ang.append(f"{m.name} NPF {'/'.join(sorted(arrays & {'K22', 'ANGLE1'}))} (horizontal anisotropy)")
        ang += sp
        cd += sp
    else:
        ft = "DSP6" if fam == "GWT6" else "CND6"
        if any(lay["models"][t].pkgs(ft) for t in (e.m1, e.m2) if t in lay["models"]):
            ang.append(f"{ft[:3]} in the {fam[:3]} models")
        if fam == "GWE6":
            cd += sp
    return ang, cd


def check_layout(lay, a):
    models, exch = lay["models"], lay["exchanges"]
    sol_of = {}
    for st, f, ms in lay["solutions"]:
        for m in ms:
            sol_of[m] = f
    pairs = [e for e in exch if same_family(e)]
    shifts = {}                                       # model -> (dx, dy) the exchange rows imply (v2.6.3)
    if not pairs:
        report("FAIL", "model-model exchanges", "no GWF6-GWF6, GWT6-GWT6 or GWE6-GWE6 exchange in mfsim.nam")
        return
    for e in pairs:
        name = f"{e.etype} {e.m1.lower()}-{e.m2.lower()} ({e.file.name})"
        if e.m1 not in models or e.m2 not in models:
            report("FAIL", f"{name}: model names exist in mfsim.nam",
                   f"unknown {[m for m in (e.m1, e.m2) if m not in models]} (MF6: 'invalid (unrecognized) model name(s)')")
            continue
        if sol_of.get(e.m1) != sol_of.get(e.m2):
            report("FAIL", f"{name}: both models in one solution", f"{e.m1.lower()} in {sol_of.get(e.m1)}, "
                   f"{e.m2.lower()} in {sol_of.get(e.m2)} (MF6 stops: 'in different solutions')")
        else:
            report("PASS", f"{name}: both models in one solution", str(sol_of.get(e.m1)))
        if e.error:
            report("FAIL", f"{name}: exchange file readable", e.error)
            continue
        if e.nexg is not None and e.nexg != len(e.rows):
            report("FAIL", f"{name}: NEXG = number of rows", f"{e.nexg} vs {len(e.rows)}")
        m1, m2 = models[e.m1], models[e.m2]
        if m1.grb is None or m2.grb is None:
            report("SKIP", f"{name}: geometry", "no .grb file (MF6 not run?): geometry checks not made")
            continue
        try:
            g1, g2 = TX.geom(m1.grb), TX.geom(m2.grb)
        except NotImplementedError as ex:
            report("SKIP", f"{name}: geometry", str(ex))
            continue
        if e.m1.upper() in shifts:
            g1 = Shifted(g1, *shifts[e.m1.upper()])
        t = rows_offset(e, g1, g2)
        if t is not None:
            # v2.6.3: MF6 ignores XORIGIN / YORIGIN when solving; judge the rows where they place model 2
            base = shifts.get(e.m1.upper()) or (0.0, 0.0)
            shifts[e.m2.upper()] = (t[0] + base[0], t[1] + base[1])
            g2 = Shifted(g2, *t)
            report("INFO", f"{name}: XORIGIN / YORIGIN", f"the origins do not put {e.m2.lower()} next to "
                   f"{e.m1.lower()} as the exchange rows join them; every row fits once {e.m2.lower()} is moved by "
                   f"({t[0]:.6g}, {t[1]:.6g}): MF6 does not use the origins when solving (the results are the same), "
                   "but every reader that finds a point by x, y (answer.py, value_at_sim, plots) does: a value read "
                   f"at a point of {e.m2.lower()} comes from the wrong place unless the origin is set (P9); the "
                   "geometry below is judged at the rows' placement")
        elif e.m2.upper() in shifts:
            g2 = Shifted(g2, *shifts[e.m2.upper()])
        bad, offset = row_geometry(e, g1, g2)
        labels = {"cell": "cells active and sharing a face (model 1 cellid first)",
                  "ihc": "IHC matches the geometry", "hwva": "HWVA = face width (IHC>0) / plan overlap area (IHC=0)",
                  "cl": "CL1/CL2 = centre-to-face distances", "ang": "ANGLDEGX = outward normal of model 1's face",
                  "cdist": "CDIST = centre distance"}
        ang_use, cd_use = aux_use(lay, e)
        for k, lab in labels.items():
            if k == "ang" and "ANGLDEGX" not in e.aux:
                continue
            if k == "cdist" and "CDIST" not in e.aux:
                continue
            if not bad[k]:
                report("PASS", f"{name}: {lab}", f"{len(e.rows)} rows")
                continue
            msg = f"{len(bad[k])} of {len(e.rows)} rows, e.g. {bad[k][0]}"
            if k in ("ang", "cdist"):
                use = ang_use if k == "ang" else cd_use
                if not use:
                    # an aux value MF6 never reads in this run: no effect on any result (P7, P12)
                    why = ("GWT-GWT does not read CDIST" if k == "cdist" and e.etype.startswith("GWT6") else
                           "no XT3D, K22/ANGLE1, specific discharge or dispersion reads it in this run")
                    report("INFO", f"{name}: {lab}", msg + f"; not used by MF6 ({why}): no effect on the results")
                    continue
                if k == "cdist":
                    r = np.asarray(bad["cdist_ratio"], float)
                    worst = float(np.nanmax(np.maximum(r, 1.0 / np.maximum(r, 1e-30))))
                    used = "; used for: " + ", ".join(use[:3])
                    if worst <= 1.25:
                        # CDIST only weights the exchange face in the cell's specific discharge: P7 needed x30 for 6 %
                        report("INFO", f"{name}: {lab}", msg + f"{used}; off by <= {100 * (worst - 1):.0f} %: only the "
                               "specific discharge of the exchange cells changes, slightly (P7: CDIST x30 -> up to 6 %)")
                        continue
                    if worst <= 2.0:
                        report("WARN", f"{name}: {lab}", msg + f"{used}; off by up to {100 * (worst - 1):.0f} %: the "
                               "specific discharge of the exchange cells is somewhat off (P7)")
                        continue
                    report("FAIL", f"{name}: {lab}", msg + f"{used}; off by x{worst:.3g}: specific discharge of the "
                           "exchange cells wrong (P7: flopy Lgr built at an offset origin)")
                    continue
                report("FAIL", f"{name}: {lab}", msg + "; used for: " + ", ".join(use[:3]))
                continue
            report("FAIL", f"{name}: {lab}", msg)
        if e.etype == "GWF6-GWF6":
            want = interface_pairs(g1, g2)
            have = set()
            for c1, c2, *_ in e.rows:
                n1, n2 = g1.node(c1), g2.node(c2)
                if n1 is not None and n2 is not None:
                    have.add((n1, n2))
            miss = want - have
            if miss:
                n1, n2 = sorted(miss)[0]
                report("FAIL", f"{name}: every face between the two models has an exchange row",
                       f"{len(miss)} of {len(want)} faces have none (e.g. nodes {n1 + 1} / {n2 + 1}): no flow there")
            else:
                report("PASS", f"{name}: every face between the two models has an exchange row", f"{len(want)} faces")
            gnc = "GNC6" in e.options
            xt3d = "XT3D" in e.options
            if offset:
                msg = f"{offset} coarse-fine rows (centres offset along the face); GNC {'on' if gnc else 'off'}, " \
                      f"XT3D {'on' if xt3d else 'off'}"
                if not (gnc or xt3d):
                    report("WARN", f"{name}: coarse-fine faces corrected (GNC or XT3D on the exchange)",
                           msg + ": plain CVFD biases heads (P3)")
                else:
                    report("PASS", f"{name}: coarse-fine faces corrected (GNC or XT3D on the exchange)", msg)
            for flag, on in (("gnc", gnc), ("xt3d", xt3d)):
                want_on = getattr(a, flag)
                if want_on is not None and (want_on == "on") != on:
                    report("FAIL", f"{name}: {flag.upper()} on the exchange as intended (--{flag} {want_on})",
                           f"it is {'on' if on else 'off'}")
            if gnc:
                gd = opt_text(e.options["GNC6"], "DIMENSIONS")
                ng = int(gd.get("NUMGNC", -1)) if str(gd.get("NUMGNC", "")).lstrip("-").isdigit() else -1
                if ng != len(e.rows):
                    report("WARN", f"{name}: GNC rows = exchange rows", f"NUMGNC {ng} vs {len(e.rows)} rows")
    # overlap between GWF models (parent IDOMAIN under the child, P4)
    gwfs = [m for m in models.values() if m.mtype == "GWF6" and m.grb is not None]
    for i in range(len(gwfs)):
        for j in range(i + 1, len(gwfs)):
            try:
                ga, gb = TX.geom(gwfs[i].grb), TX.geom(gwfs[j].grb)
            except NotImplementedError:
                continue
            if gwfs[i].name.upper() in shifts:
                ga = Shifted(ga, *shifts[gwfs[i].name.upper()])
            if gwfs[j].name.upper() in shifts:
                gb = Shifted(gb, *shifts[gwfs[j].name.upper()])
            n = overlap_count(ga, gb) + overlap_count(gb, ga)
            name = f"no active cells of {gwfs[i].name} and {gwfs[j].name} overlap"
            if n:
                report("FAIL", name, f"{n} active cells lie inside an active cell of the other model: the area is "
                       "counted twice (LGR: parent IDOMAIN = Lgr refine_mask, 0 under the child; or a wrong XORIGIN)")
            else:
                report("PASS", name)
    # transport mirrors (P5, P15, P6)
    for e in [x for x in pairs if x.etype == "GWF6-GWF6"]:
        for mt in ("GWT6", "GWE6"):
            t1, t2 = TX.coupled(lay, e.m1, mt), TX.coupled(lay, e.m2, mt)
            if not t1 and not t2:
                continue
            fam = f"{mt[:3]}-{mt[:3]}"
            name = f"{fam} exchange mirrors GWF-GWF {e.m1.lower()}-{e.m2.lower()}"
            if not (t1 and t2):
                report("WARN", name, f"only one of the two flow models carries a {mt[:3]} model")
                continue
            tx = [x for x in pairs if x.etype == f"{mt}-{mt}" and {x.m1, x.m2} == {t1[0], t2[0]}]
            if not tx:
                report("FAIL", name, f"no {mt}-{mt} exchange between {t1[0].lower()} and {t2[0].lower()}: MF6 runs, "
                       "but nothing crosses the interface (solute/heat piles up on the upstream side, P5)")
                continue
            x = tx[0]
            g1n, g2n = str(x.options.get("GWFMODELNAME1", "")).upper(), str(x.options.get("GWFMODELNAME2", "")).upper()
            same = [r[:6] for r in x.rows] == [r[:6] for r in e.rows]
            if x.m1 == t1[0] and g1n == e.m1 and g2n == e.m2 and same:
                report("PASS", name, f"{len(x.rows)} identical rows, gwfmodelname1/2 = {e.m1.lower()}/{e.m2.lower()}")
            else:
                report("FAIL", name, f"rows identical: {same}; order/names {x.m1.lower()}-{x.m2.lower()} with "
                       f"gwfmodelname1/2 {g1n.lower()}/{g2n.lower()} (MF6 needs identical rows in the same order, P15)")
            ms = {model_scheme(lay["models"][t]) for t in (t1[0], t2[0])}
            xs = str(x.options.get("ADV_SCHEME", "UPSTREAM")).upper()
            if xs in ms and len(ms) == 1:
                report("PASS", f"{fam} exchange ADV_SCHEME = the models' ADV scheme", xs)
            else:
                report("FAIL", f"{fam} exchange ADV_SCHEME = the models' ADV scheme",
                       f"exchange {xs}{' (default)' if 'ADV_SCHEME' not in x.options else ''}, models {sorted(ms)} (P6)")
            key = "DSP_XT3D_OFF" if mt == "GWT6" else "CND_XT3D_OFF"
            moff = {model_xt3d_off(lay["models"][t]) for t in (t1[0], t2[0])}
            if (key in x.options) not in moff or len(moff) > 1:
                report("WARN", f"{fam} exchange {key} as in the models",
                       f"exchange {'on' if key in x.options else 'off'}, models XT3D_OFF {sorted(moff)}")


# ------------------------------------------------------------------------------------------ output checks
def lst_discrepancy(path):
    """mf6_read.lst_balance of a model's .lst: the worst rate discrepancy with each table judged against the run's
    flow (v2.6.3: a table carrying < 1e-3 of the peak flow, e.g. 5.8e-51 before the solute arrives, is no longer
    judged on its own ~0 flow), or None. Before v2.6.3: the largest printed percent, cumulative columns included."""
    try:
        return TX.lst_balance(path)
    except Exception:  # noqa: BLE001
        return None


def lst_exchange_net(path, pkg):
    """Net (IN - OUT) of the exchange package rows in the last budget table of a model .lst."""
    try:
        txt = Path(path).read_text(errors="replace")
    except OSError:
        return None
    i = txt.rfind("BUDGET FOR ENTIRE MODEL")
    if i < 0:
        return None
    j = txt.find("PERCENT DISCREPANCY", i)
    b = txt[i:j if j > 0 else None]
    net, side = 0.0, None
    for line in b.splitlines():
        s = line.strip()
        if s.startswith("IN:"):
            side = 1
        elif s.startswith("OUT:"):
            side = -1
        m = re.match(r"^\s*(\S+)\s*=\s*\S+\s+\S+\s*=\s*(\S+)\s+(\S+)\s*$", line)
        if m and side and m.group(3).upper() == pkg.upper():
            net += side * float(m.group(2))
    return net


def check_outputs(lay, a):
    models = lay["models"]
    for m in models.values():
        b = lst_discrepancy(m.lst)
        if b is None:
            report("SKIP", f"{m.name} budget", f"no budget table in {m.lst.name}: not checked (add OC printrecord BUDGET)")
            continue
        d = max(b["worst"], abs(b["cum_pct"]))
        info = (f"worst PERCENT DISCREPANCY {d:.3g} % over {b['n']} tables (cumulative {b['cum_pct']:.3g} %"
                + (f"; {b['low']} tables with < 1e-3 of the run's flow judged against it, printed max "
                   f"{b['worst_raw']:.3g} %" if b["low"] and b["worst_raw"] > d else "") + ")")
        if d <= a.tol:
            report("PASS", f"{m.name} budget", f"{info} (<= {a.tol})")
        else:
            report("FAIL", f"{m.name} budget", f"{info} (> {a.tol})")
    import flopy
    for e in [x for x in lay["exchanges"] if same_family(x)]:
        if e.m1 not in models or e.m2 not in models:
            continue
        m1, m2 = models[e.m1], models[e.m2]
        unit = {"GWF6": "flow", "GWT6": "mass", "GWE6": "energy"}[e.etype[:4]]
        name = f"{e.etype} {e.m1.lower()}-{e.m2.lower()}: {unit} out of model 1 = {unit} into model 2"
        f1, f2 = m1.out.get("BUDGET"), m2.out.get("BUDGET")
        if not (f1 and f2 and Path(f1).exists() and Path(f2).exists()):
            report("SKIP", name, "a model has no budget file: per-row check not made (OC budget_filerecord)")
        else:
            def recs(m, other):
                cb = flopy.utils.CellBudgetFile(str(m.out["BUDGET"]), precision="double")
                ra = cb.recordarray
                return [(float(ra[i]["totim"]), cb.get_record(i)) for i, r in enumerate(ra)
                        if r["text"].strip().upper() == b"FLOW-JA-FACE" and int(r["imeth"]) == 6
                        and r["modelnam2"].strip().upper().decode() == other.upper()]
            try:
                r1, r2 = recs(m1, e.m2), recs(m2, e.m1)
            except Exception as ex:                       # noqa: BLE001  (e.g. an empty .cbc: save_flows off)
                r1 = r2 = None
                report("SKIP", name, f"budget file not readable ({str(ex)[:120]}): per-row check not made")
            if r1 is None:
                pass
            elif not r1 or not r2 or len(r1) != len(r2):
                report("SKIP", name, "no exchange records in the budget files: not checked (set save_flows=True on the "
                       "exchange to enable it)")
            else:
                worst, scale, tot = 0.0, 0.0, 0.0
                for (t, d1), (_, d2) in zip(r1, r2):
                    q2 = {(int(n), int(n2)): float(q) for n, n2, q in zip(d2["node"], d2["node2"], d2["q"])}
                    for n, n2, q in zip(d1["node"], d1["node2"], d1["q"]):
                        worst = max(worst, abs(float(q) + q2.get((int(n2), int(n)), np.nan)))
                        scale = max(scale, abs(float(q)))
                    tot = -float(np.sum(d1["q"]))
                ok = np.isfinite(worst) and worst <= 1e-6 * max(scale, 1e-30) + 1e-12
                report("PASS" if ok else "FAIL", name, f"{len(r1)} saved times x {len(r1[0][1])} rows: max |q1 + q2| "
                       f"{worst:.3g} (largest row {scale:.4g}); last total {tot:.6g} from model 1 into model 2")
        n1, n2 = lst_exchange_net(m1.lst, e.budget_name), lst_exchange_net(m2.lst, e.budget_name)
        if n1 is not None and n2 is not None and (n1 or n2):
            ok = abs(n1 + n2) <= 1e-4 * max(abs(n1), abs(n2)) + 1e-9
            report("PASS" if ok else "FAIL", f"{e.etype} {e.m1.lower()}-{e.m2.lower()}: .lst {e.budget_name} net of "
                   "model 1 = -net of model 2", f"{n1:.6g} vs {n2:.6g}")
        check_continuity(e, m1, m2, a)


def neighbours(g):
    """{node: [(node, plan distance)]} of same-layer in-model neighbours (from the grb IA/JA)."""
    out = {}
    if g.ia is None:
        return out
    ia, ja = g.ia, g.ja
    for n in range(len(ia) - 1):
        k, ic = g.kc(n)
        lst = []
        for p in range(ia[n] + 1, ia[n + 1]):
            m = int(ja[p])
            km, im = g.kc(m)
            if km == k:
                lst.append((m, float(np.hypot(g.xc[ic] - g.xc[im], g.yc[ic] - g.yc[im]))))
        out[n] = lst
    return out


def check_continuity(e, m1, m2, a):
    text = TEXT.get(e.etype[:4])
    name = f"{e.etype} {e.m1.lower()}-{e.m2.lower()}: {text.lower()} continuous across the interface"
    try:
        g1, g2 = TX.geom(m1.grb), TX.geom(m2.grb)
        f = TX._out_file(m1, text)
    except Exception as ex:                                   # noqa: BLE001
        report("SKIP", name, f"not checked ({ex})")
        return
    import flopy
    hf = flopy.utils.HeadFile(str(f), text=text) if text != "HEAD" else flopy.utils.HeadFile(str(f))
    times = hf.get_times()
    pick = sorted({times[int(round(i))] for i in np.linspace(0, len(times) - 1, min(len(times), 10))})
    nb1, nb2 = neighbours(g1), neighbours(g2)
    worst = (0.0, None)
    for t in pick:
        v1 = TX.model_values(m1, text, t).ravel()
        v2 = TX.model_values(m2, text, t).ravel()
        allv = np.concatenate([v1[np.abs(v1) < TX.DRY], v2[np.abs(v2) < TX.DRY]])
        rng = float(np.ptp(allv)) if allv.size else 0.0
        for c1, c2, ihc, cl1, cl2, *_ in e.rows:
            if ihc == 0:
                continue
            n1, n2 = g1.node(c1), g2.node(c2)
            if n1 is None or n2 is None or abs(v1[n1]) >= TX.DRY or abs(v2[n2]) >= TX.DRY:
                continue
            jump = abs(v1[n1] - v2[n2])
            if jump <= 1e-6 * max(rng, 1e-30):
                continue
            gx = jump / (cl1 + cl2)
            gi = max([abs(v1[n1] - v1[m]) / d for m, d in nb1.get(n1, []) if abs(v1[m]) < TX.DRY and d > 0] +
                     [abs(v2[n2] - v2[m]) / d for m, d in nb2.get(n2, []) if abs(v2[m]) < TX.DRY and d > 0] + [1e-30])
            ratio = gx / gi
            if ratio > worst[0]:
                worst = (ratio, (t, c1, c2, v1[n1], v2[n2]))
    if worst[1] is None:
        report("PASS", name, "no jump across any row")
        return
    t, c1, c2, x1, x2 = worst[1]
    msg = (f"worst gradient across a row = {worst[0]:.3g} x the largest in-model gradient of its two cells "
           f"(t={t:g}, {tuple(v + 1 for v in c1)}={x1:.5g} vs {tuple(v + 1 for v in c2)}={x2:.5g})")
    report("PASS" if worst[0] <= a.cont_ratio else "FAIL", name, msg + f", limit {a.cont_ratio:g}")


def wel_points(lay):
    """World (x, y, layer, model) of every WEL cell of every GWF model (first stress period listed)."""
    out = []
    for m in lay["models"].values():
        if m.mtype != "GWF6" or m.grb is None:
            continue
        g = TX.geom(m.grb)
        nd = {"DIS": 3, "DISV": 2}.get(g.type, 1)
        for _, f, _ in m.pkgs("WEL6"):
            for r in TX._block(TX._lines(f), "PERIOD"):
                s = r.split()
                try:
                    c = tuple(int(v) - 1 for v in s[:nd])
                except ValueError:
                    continue
                n = g.node(c)
                if n is not None:
                    k, ic = g.kc(n)
                    out.append((g.xc[ic], g.yc[ic], k, m.name))
    return out


def check_ref(lay, a):
    ref = TX.sim_layout(a.ref)
    wells = wel_points(lay)
    for mtype, text in TEXT.items():
        mine = [m for m in lay["models"].values() if m.mtype == mtype and m.grb is not None and TX.OUTKEY[text] in m.out]
        theirs = [m for m in ref["models"].values() if m.mtype == mtype and TX.OUTKEY[text] in m.out]
        if not mine:
            continue
        if not theirs:
            report("SKIP", f"{text.lower()} vs reference", f"the reference has no {mtype[:3]} model: not compared")
            continue
        import flopy
        f0 = TX._out_file(mine[0], text)
        hf = flopy.utils.HeadFile(str(f0), text=text) if text != "HEAD" else flopy.utils.HeadFile(str(f0))
        times = hf.get_times()
        pick = sorted({times[int(round(i))] for i in np.linspace(0, len(times) - 1, min(len(times), 5))})
        worst, where, refvals = 0.0, None, []
        for t in pick:
            for m in mine:
                g = TX.geom(m.grb)
                v = TX.model_values(m, text, t)
                for k in range(g.nlay):
                    rp, rv = TX._points(ref, text, t, k, None)
                    tri = TX._delaunay(np.ascontiguousarray(rp).tobytes(), rp.shape)
                    refvals.append(rv)
                    for ic in range(g.ncpl):
                        if g.idomain[k, ic] <= 0 or abs(v[k, ic]) >= TX.DRY:
                            continue
                        x, y = g.xc[ic], g.yc[ic]
                        if a.exclude_r and any(np.hypot(x - wx, y - wy) < a.exclude_r for wx, wy, *_ in wells):
                            continue
                        s = int(tri.find_simplex([[x, y]])[0])
                        if s < 0:
                            r = float(rv[int(np.argmin(np.hypot(rp[:, 0] - x, rp[:, 1] - y)))])
                        else:
                            b = tri.transform[s, :2] @ (np.array([x, y]) - tri.transform[s, 2])
                            r = float(np.r_[b, 1 - b.sum()] @ rv[tri.simplices[s]])
                        d = abs(v[k, ic] - r)
                        if d > worst:
                            worst, where = d, (t, m.name, k, x, y, v[k, ic], r)
        rng = float(np.ptp(np.concatenate(refvals))) if refvals else 0.0
        tol = a.ref_tol if a.ref_tol is not None else 0.01 * rng
        name = f"{text.lower()} vs reference {Path(a.ref).name}"
        det = f"max |err| {worst:.4g} (tol {tol:.3g}; ref range {rng:.4g}; {len(pick)} time(s))"
        if where:
            t, mn, k, x, y, v, r = where
            det += f" at t={t:g} {mn} layer {k + 1} ({x:.1f}, {y:.1f}): {v:.6g} vs {r:.6g}"
        report("PASS" if worst <= tol else "FAIL", name, det)


def check_thiem(lay, a):
    q, T = abs(a.thiem[0]), a.thiem[1]
    rs = a.thiem[2:]
    wells = wel_points(lay)
    if not wells:
        report("FAIL", "Thiem", "no WEL cell found")
        return
    wx, wy, k, mname = wells[0]
    h = {}
    for r in rs:
        h[r] = np.mean([TX.value_at_sim(lay["ws"], wx + dx, wy + dy, layer=k)
                        for dx, dy in ((r, 0), (-r, 0), (0, r), (0, -r))])
    errs = []
    for r in rs[1:]:
        an = q / (2 * pi * T) * log(r / rs[0])
        sim = h[r] - h[rs[0]]
        errs.append((abs(sim - an) / an, r, sim, an))
    e = max(errs)
    det = "; ".join(f"r={r:g}: {s:.4f} vs {x:.4f} m" for _, r, s, x in errs)
    report("PASS" if e[0] <= 0.05 else "FAIL", f"Thiem h(r) - h({rs[0]:g}) across models (well in {mname})",
           f"max rel. error {100 * e[0]:.2f} % (limit 5 %); {det}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("ws", type=Path)
    ap.add_argument("--tol", type=float, default=1.0, help="budget percent discrepancy limit")
    ap.add_argument("--cont-ratio", type=float, default=5.0)
    ap.add_argument("--ref", type=Path)
    ap.add_argument("--ref-tol", type=float)
    ap.add_argument("--exclude-r", type=float, default=0.0)
    ap.add_argument("--thiem", type=float, nargs="+", metavar="Q T R1 R2")
    ap.add_argument("--gnc", choices=["on", "off"])
    ap.add_argument("--xt3d", choices=["on", "off"])
    a = ap.parse_args()
    if a.thiem is not None and len(a.thiem) < 4:
        ap.error("--thiem needs Q T R1 R2 [R3 ...]")
    lay = TX.sim_layout(a.ws)
    print(f"check_exchange {a.ws}: models " + ", ".join(f"{m.name} ({m.mtype[:3]} {m.grid_ftype[:-1]})"
                                                       for m in lay["models"].values()))
    for e in lay["exchanges"]:
        print(f"  exchange {e.etype} {e.m1.lower()} -> {e.m2.lower()} ({e.file.name}, {len(e.rows)} rows"
              + (f", options {' '.join(k for k in e.options)}" if e.options else "") + ")")
    check_layout(lay, a)
    lst = a.ws / "mfsim.lst"
    txt = lst.read_text(errors="replace") if lst.exists() else ""
    if "Normal termination" in txt:
        report("PASS", "normal termination", "mfsim.lst")
        check_outputs(lay, a)
        if a.ref:
            check_ref(lay, a)
        if a.thiem:
            check_thiem(lay, a)
    else:
        i = txt.find("ERROR REPORT")
        report("FAIL", "normal termination", (" ".join(txt[i:i + 600].split()) if i >= 0 else
                                              "no 'Normal termination' in mfsim.lst (crash or not run)"))
    nf = results.count("FAIL")
    print(f"check_exchange: {results.count('PASS')} PASS, {nf} FAIL, {results.count('WARN')} WARN, "
          f"{results.count('INFO')} INFO, {results.count('SKIP')} SKIP")
    return 1 if nf else 0


if __name__ == "__main__":
    sys.exit(main())

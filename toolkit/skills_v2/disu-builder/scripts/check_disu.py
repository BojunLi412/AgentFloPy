"""Post-run checks for a MODFLOW 6 GWF model on a DISU grid. Exit code 1 if any check FAILs
([WARN] [INFO] [SKIP] lines never do; SKIP = not checked because an output or input is missing).

Usage:
  python check_disu.py WS [--gwf gwf] [--tol 1] [--allow-dry]
                          [--ref REFWS [--ref-gwf gwf] [--ref-tol M] [--exclude-r R]]
                          [--thiem Q T R1 R2 [R3 ...]]
                          [--gnc on|off] [--xt3d on|off]

Checks:
  1. connectivity, from the DISU input (runs even when MF6 failed):
     - IAC/JA: sum(IAC) = NJA, each node's own number first, the others ascending and unique (P15)
     - JA symmetric (m in n's list <=> n in m's list), IHC and HWVA symmetric (P14)
     - TOP > BOT for every node
     - IHC matches the elevations: IHC=0 only between cells that do not overlap vertically, IHC>0
       only between cells that do (P20)
     - vertical HWVA <= the smaller AREA; with VERTICES/CELL2D: = the overlap of the two footprints (P1)
     - every node is connected to the nodes below it over the whole overlapping footprint (a
       pinched-out cell removed without a through connection is caught here, P2)
  2. geometry, when VERTICES/CELL2D are given (SKIP if not: plotting, intersect and tools_disu
     need them, P12): AREA = polygon area (P6); centre inside its polygon; for every horizontal
     connection HWVA = shared edge length (P1), CL12 = distance from the centre to that edge (P7),
     ANGLDEGX = its outward normal, 0 = +x, 90 = +y (P8). ANGLDEGX FAILs only when MF6 reads it (NPF
     XT3D, SAVE_SPECIFIC_DISCHARGE, K22/ANGLE1, coupled GWT DSP / GWE CND / PRT); otherwise INFO
  3. coarse-fine faces (centre line offset along the face): WARN if some are covered neither by a
     GNC ghost node nor by XT3D (P4)
  4. GNC: each n-m pair connected, n the coarser cell, 0 < sum(alpha) < 1, and the ghost node
     (1 - sum a) c_n + sum a_j c_j lies on the line through c_m normal to the face (P3)
  5. mfsim.lst Normal termination (prints the ERROR REPORT block if not); grb IA/JA = the input
  6. worst budget PERCENT DISCREPANCY <= --tol; heads (1, 1, nodes); no dry node without a wet node below
     it (through IHC = 0 connections) unless --allow-dry; dry nodes above the water table are INFO
  7. --ref: heads at every node centre vs a reference model (DIS, DISV or DISU) interpolated
     linearly in the reference nodes spanning the node's mid elevation; nodes within --exclude-r
     of a WEL node skipped; PASS if max |err| <= --ref-tol (default 1 % of the reference range)
  8. --thiem: h(r) - h(r1) at r_i, each the mean of 4 directions from the WEL node centre, in the
     nodes spanning the WEL node's mid elevation, vs |Q|/(2 pi T) ln(r_i/r1); max rel. error <= 5 %
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import flopy
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tools_disu as TU  # noqa: E402

TOLZ = 1e-6


def model_budgets(lst: str):
    out = []
    for blk in re.split(r"\n\s*(?=\S+ BUDGET FOR ENTIRE MODEL)", lst):
        if not blk.lstrip().startswith("VOLUME BUDGET FOR ENTIRE MODEL"):
            continue
        tin = re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", blk)
        pdc = re.findall(r"PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)", blk)
        if tin and pdc:
            out.append((abs(float(tin[-1])), float(pdc[-1])))
    return out


def npf_xt3d(ws: Path, gwf: str) -> bool:
    nam = (ws / f"{gwf}.nam").read_text(errors="replace")
    m = re.search(r"NPF6\s+(\S+)", nam, re.I)
    f = ws / (m.group(1) if m else f"{gwf}.npf")
    txt = f.read_text(errors="replace")
    opt = re.search(r"BEGIN\s+OPTIONS(.*?)END\s+OPTIONS", txt, re.I | re.S)
    body = "\n".join(l.split("#")[0] for l in (opt.group(1) if opt else "").splitlines())
    return bool(re.search(r"^\s*XT3D\b", body, re.I | re.M))


def _opts_names(path: Path) -> tuple[set, set]:
    """(OPTIONS keywords, GRIDDATA array names) of an MF6 input file, upper case."""
    try:
        txt = path.read_text(errors="replace")
    except OSError:
        return set(), set()
    def body(blk):
        m = re.search(rf"BEGIN\s+{blk}(.*?)END\s+{blk}", txt, re.I | re.S)
        return [l.split("#")[0].split() for l in (m.group(1) if m else "").splitlines()]
    return ({r[0].upper() for r in body("OPTIONS") if r}, {r[0].upper() for r in body("GRIDDATA") if r})


def angldegx_users(ws: Path, gwf: str) -> list:
    """What makes MF6 read DISU ANGLDEGX in this run (flopy dfn gwf-disu; details.md P8, P13): NPF XT3D,
    SAVE_SPECIFIC_DISCHARGE, horizontal anisotropy (K22 / ANGLE1), a coupled GWT model with DSP or GWE with
    CND (dispersion uses the specific discharge), a coupled PRT model. Empty: ANGLDEGX has no effect."""
    use = []
    nam = (ws / f"{gwf}.nam").read_text(errors="replace") if (ws / f"{gwf}.nam").exists() else ""
    m = re.search(r"^\s*NPF6\s+(\S+)", nam, re.I | re.M)
    opts, names = _opts_names(ws / (m.group(1) if m else f"{gwf}.npf"))
    use += [f"NPF {o}" for o in ("XT3D", "SAVE_SPECIFIC_DISCHARGE") if o in opts]
    if names & {"K22", "ANGLE1"}:
        use.append(f"NPF {'/'.join(sorted(names & {'K22', 'ANGLE1'}))} (horizontal anisotropy)")
    simnam = (ws / "mfsim.nam").read_text(errors="replace") if (ws / "mfsim.nam").exists() else ""
    models = {}
    for r in re.findall(r"^\s*(GW[TE]6|PRT6)\s+(\S+)\s*(\S*)", simnam, re.I | re.M):
        models[(r[2] or Path(r[1]).stem).upper()] = (r[0].upper(), ws / r[1])
    for et, m1, m2 in re.findall(r"^\s*GWF6-(GWT6|GWE6|PRT6)\s+\S+\s+(\S+)\s+(\S+)", simnam, re.I | re.M):
        if m1.upper() != gwf.upper() or m2.upper() not in models:
            continue
        mt, f = models[m2.upper()]
        if mt == "PRT6":
            use.append(f"PRT {m2}")
            continue
        ft = "DSP6" if mt == "GWT6" else "CND6"
        txt = f.read_text(errors="replace") if f.exists() else ""
        if re.search(rf"^\s*{ft}\s", txt, re.I | re.M):
            use.append(f"{mt[:3]} {m2} {ft[:3]}")
    return use


def arr(pkg, name):
    try:
        d = getattr(pkg, name).array
        return None if d is None else np.asarray(d)
    except Exception:
        return None


class Disu:
    """DISU input arrays (0-based JA, as flopy loads them)."""

    def __init__(self, disu):
        self.nodes = int(disu.nodes.get_data())
        self.nja = int(disu.nja.get_data())
        self.iac = arr(disu, "iac").astype(int)
        self.ja = arr(disu, "ja").astype(int)
        self.ihc = arr(disu, "ihc").astype(int)
        self.cl12 = arr(disu, "cl12").astype(float)
        self.hwva = arr(disu, "hwva").astype(float)
        ang = arr(disu, "angldegx")
        self.ang = None if ang is None else ang.astype(float)
        self.top = arr(disu, "top").astype(float).ravel()
        self.bot = arr(disu, "bot").astype(float).ravel()
        self.area = arr(disu, "area").astype(float).ravel()
        idm = arr(disu, "idomain")
        self.idomain = np.ones(self.nodes, int) if idm is None else idm.astype(int).ravel()
        self.ia = np.r_[0, np.cumsum(self.iac)]
        v = disu.vertices.array
        c = disu.cell2d.array
        self.polys = None
        if v is not None and c is not None and len(c) == self.nodes:
            xy = np.c_[v["xv"], v["yv"]].astype(float)
            ivn = [n for n in c.dtype.names if n.startswith("icvert")]
            self.polys = []
            for row in c:
                iv = [int(row[n]) for n in ivn[: int(row["ncvert"])]]
                p = xy[iv]
                if len(p) > 1 and np.allclose(p[0], p[-1]):
                    p = p[:-1]
                self.polys.append(p)
            self.xc = np.asarray(c["xc"], float)
            self.yc = np.asarray(c["yc"], float)

    def conns(self):
        """(n, m, position) for every off-diagonal entry."""
        for n in range(self.nodes):
            for p in range(self.ia[n] + 1, self.ia[n + 1]):
                yield n, int(self.ja[p]), p


def vertical_pair(d, n, m):
    return d.bot[n] >= d.top[m] - TOLZ or d.bot[m] >= d.top[n] - TOLZ


def check_connectivity(d, res):
    ja, ia = d.ja, d.ia
    bad = []
    if len(ja) != d.nja or int(d.iac.sum()) != d.nja:
        bad.append(f"sum(IAC)={int(d.iac.sum())}, NJA={d.nja}, len(JA)={len(ja)}")
    else:
        for n in range(d.nodes):
            row = ja[ia[n]:ia[n + 1]]
            if row[0] != n:
                bad.append(f"node {n + 1}: first JA entry is {row[0] + 1}, not itself"
                           + (" (JA passed 1-based to flopy?)" if row[0] == n + 1 else ""))
            elif np.any(np.diff(row[1:]) <= 0) or n in row[1:]:
                bad.append(f"node {n + 1}: off-diagonal JA not strictly ascending: {list(row[1:] + 1)}")
            if len(bad) >= 3:
                break
    res.append(("IAC/JA structure (own node first, then ascending)", not bad, "; ".join(bad[:3])))
    if bad:
        return False
    pos = {}
    for n, m, p in d.conns():
        pos[(n, m)] = p
    miss = [(n, m) for (n, m) in pos if (m, n) not in pos]
    asym_ihc = [(n, m) for (n, m), p in pos.items() if (m, n) in pos and d.ihc[p] != d.ihc[pos[(m, n)]]]
    asym_hw = [(n, m) for (n, m), p in pos.items() if (m, n) in pos and
               abs(d.hwva[p] - d.hwva[pos[(m, n)]]) > 1e-6 * max(abs(d.hwva[p]), 1e-30)]
    res.append(("JA / IHC / HWVA symmetric", not (miss or asym_ihc or asym_hw),
                f"{len(miss)} one-way connections, {len(asym_ihc)} IHC and {len(asym_hw)} HWVA mismatches"
                + (f"; first one-way: {miss[0][0] + 1}->{miss[0][1] + 1}" if miss else "")))
    act = d.idomain > 0
    thin = np.where(act & (d.top - d.bot <= 0))[0]
    res.append(("TOP > BOT for every active node", len(thin) == 0,
                f"{len(thin)} nodes" + (f", first {thin[0] + 1}: top {d.top[thin[0]]} bot {d.bot[thin[0]]}" if len(thin) else "")))
    wrong0, wrong1 = [], []
    for n, m, p in d.conns():
        v = vertical_pair(d, n, m)
        if d.ihc[p] == 0 and not v:
            wrong0.append((n, m))
        if d.ihc[p] != 0 and v:
            wrong1.append((n, m))
    res.append(("IHC matches elevations", not (wrong0 or wrong1),
                f"{len(wrong0)} IHC=0 between vertically overlapping cells, {len(wrong1)} IHC>0 between stacked cells"
                + (" (IHC=1 on a vertical connection crashes MF6: floating invalid)" if wrong1 else "")))
    return True


def _vertex_rounding(polys) -> float:
    """Half the last printed digit of the vertex coordinates (5e-5 for 666.6667; ~0 for full-precision values)."""
    k = 0
    for q in polys:
        for x in np.ravel(np.asarray(q, float))[:64]:
            for d_ in range(0, 13):
                if abs(x - round(x, d_)) <= 1e-12 * max(1.0, abs(x)):
                    k = max(k, d_)
                    break
            else:
                return 0.0
    return 0.5 * 10.0 ** (-k)


def check_geometry(d, res, xt3d, gnc_pairs, ang_use=()):
    from shapely.geometry import Polygon
    from shapely.strtree import STRtree
    vert = [(n, m, p) for n, m, p in d.conns() if d.ihc[p] == 0]
    over = [(n, m) for n, m, p in vert if d.hwva[p] > min(d.area[n], d.area[m]) * (1 + 1e-6) or d.hwva[p] <= 0]
    if d.polys is None:
        res.append(("vertical HWVA <= smaller AREA", not over, f"{len(over)} of {len(vert)} vertical connections"))
        res.append(("connection geometry (HWVA, CL12, ANGLDEGX, AREA)", "SKIP", "no VERTICES/CELL2D: not checked; "
                    "plotting, intersect and tools_disu lookups impossible too (P12); add vertices and cell2d"))
        return
    polys = [Polygon(p) for p in d.polys]
    parea = np.array([abs(TU.signed_area(p)) for p in d.polys])
    # v2.6.3: vertices printed with a few decimals (666.6667) move a polygon's area by up to its perimeter x half the
    # last printed digit: tolerated (an AREA 711.111 against a polygon of 711.113 m2 is rounding, not an error)
    rnd = _vertex_rounding(d.polys)
    perim = np.array([float(np.sum(np.hypot(*(np.roll(np.asarray(q, float), -1, axis=0) - np.asarray(q, float)).T)))
                      for q in d.polys])
    atol = 2.0 * rnd * perim
    badA = np.where(np.abs(parea - d.area) > np.maximum(1e-6 * np.maximum(parea, 1e-30), atol))[0]
    res.append(("AREA = cell polygon area", len(badA) == 0,
                f"{len(badA)} nodes" + (f", first {badA[0] + 1}: AREA {d.area[badA[0]]:.6g} vs polygon {parea[badA[0]]:.6g} m2"
                                        " (AREA feeds RCH/EVT/STO)" if len(badA) else "")))
    inside = [TU.point_in_poly(d.xc[n], d.yc[n], d.polys[n]) for n in range(d.nodes)]
    res.append(("CELL2D centre inside its polygon", all(inside), f"{inside.count(False)} outside"))
    # vertical: HWVA = overlap area; coverage of the footprint by connections downward
    badv = []
    for n, m, p in vert:
        ov = polys[n].intersection(polys[m]).area
        if abs(d.hwva[p] - ov) > 1e-3 * max(ov, 1e-30):
            badv.append((n, m, d.hwva[p], ov))
    res.append(("vertical HWVA = footprint overlap area", not badv,
                f"{len(badv)} of {len(vert)}" + (f"; first {badv[0][0] + 1}-{badv[0][1] + 1}: HWVA {badv[0][2]:.6g} vs "
                                                 f"overlap {badv[0][3]:.6g} m2 (HWVA is the AREA for IHC=0)" if badv else "")))
    tree = STRtree(polys)
    down = np.zeros(d.nodes)
    for n, m, p in vert:
        if d.top[m] <= d.bot[n] + TOLZ:
            down[n] += d.hwva[p]
    uncon = []
    act = d.idomain > 0
    for n in range(d.nodes):
        if not act[n]:
            continue
        cand = [int(m) for m in tree.query(polys[n]) if m != n and act[m] and d.top[m] <= d.bot[n] + TOLZ]
        if not cand:
            continue
        below = polys[cand[0]]
        for m in cand[1:]:
            below = below.union(polys[m])
        need = polys[n].intersection(below).area
        if need > max(1e-6 * parea[n], atol[n]) and down[n] < need * (1 - 1e-6) - atol[n]:
            uncon.append((n, need - down[n]))
    res.append(("every node connected to the nodes below it", not uncon,
                f"{len(uncon)} nodes" + (f"; first {uncon[0][0] + 1}: {uncon[0][1]:.4g} m2 of footprint with a node below "
                                         "but no vertical connection (pinched-out cell removed without connecting "
                                         "the layers above and below?)" if uncon else "")))
    # horizontal: shared edge length, CL12, ANGLDEGX
    badw, badc, bada, noedge, offset, covered = [], [], [], [], 0, 0
    for n, m, p in d.conns():
        if d.ihc[p] == 0:
            continue
        L, nrm, mid = TU.shared_edge(d.polys[n], d.polys[m])
        if L <= 0:
            noedge.append((n, m))
            continue
        c = np.array([d.xc[n], d.yc[n]])
        v = mid - c
        if v @ nrm < 0:
            nrm = -nrm
        if abs(d.hwva[p] - L) > 1e-3 * L:
            badw.append((n, m, d.hwva[p], L))
        dist = abs(v @ nrm)
        if abs(d.cl12[p] - dist) > 1e-3 * max(dist, 1e-30):
            badc.append((n, m, d.cl12[p], dist))
        if d.ang is not None:
            a = float(np.degrees(np.arctan2(nrm[1], nrm[0])) % 360)
            if min(abs(a - d.ang[p]) % 360, 360 - abs(a - d.ang[p]) % 360) > 1.0:
                bada.append((n, m, d.ang[p], a))
        cm = np.array([d.xc[m], d.yc[m]])
        tang = np.array([-nrm[1], nrm[0]])
        if abs((cm - c) @ tang) > 1e-3 * np.hypot(*(cm - c)):
            offset += 1
            covered += ((n, m) in gnc_pairs or (m, n) in gnc_pairs)
    f = lambda b, what: (f"; first {b[0][0] + 1}-{b[0][1] + 1}: {what} {b[0][2]:.6g} vs geometry {b[0][3]:.6g}" if b else "")  # noqa: E731
    res.append(("horizontal connections share an edge", not noedge,
                f"{len(noedge)} without a shared edge" + (f"; first {noedge[0][0] + 1}-{noedge[0][1] + 1}" if noedge else "")))
    res.append(("horizontal HWVA = shared edge length", not badw, f"{len(badw)} connections" + f(badw, "HWVA")))
    res.append(("CL12 = centre-to-face distance", not badc, f"{len(badc)} connections" + f(badc, "CL12")))
    if d.ang is None:
        res.append(("ANGLDEGX present", "INFO", "no ANGLDEGX: fine while nothing reads it; XT3D, "
                    "save_specific_discharge and GWT/GWE dispersion would stop MF6 (P13)"))
    elif bada and not ang_use:
        # MF6 reads ANGLDEGX only for XT3D, anisotropy and the specific discharge (flopy dfn gwf-disu): no effect here
        res.append(("ANGLDEGX = outward face normal (0 = +x, 90 = +y)", "INFO", f"{len(bada)} connections"
                    + f(bada, "ANGLDEGX") + "; not used by MF6 in this run (no XT3D, K22/ANGLE1, specific discharge "
                    "or dispersion): no effect on the results (it would bias the specific discharge if one were computed, P8)"))
    else:
        res.append(("ANGLDEGX = outward face normal (0 = +x, 90 = +y)", not bada, f"{len(bada)} connections"
                    + f(bada, "ANGLDEGX") + (f"; used for: {', '.join(ang_use[:3])}" if bada else "")))
    info = f"{offset} half-connections with offset centres, {covered} covered by GNC, XT3D={'on' if xt3d else 'off'}"
    if offset and not xt3d and covered < offset:
        res.append(("coarse-fine faces corrected (GNC or XT3D)", None,
                    info + " -> heads biased (P4: linear field 0.0185 m without GNC, 4e-15 with); add GNC or justify"))
    else:
        res.append(("coarse-fine faces corrected (GNC or XT3D)", True, info))


def check_gnc(d, gnc, res):
    a = gnc.gncdata.array
    if a is None or len(a) == 0:
        res.append(("GNC records", False, "GNC package without records"))
        return set()
    names = a.dtype.names
    jn = [x for x in names if x.startswith("cellidsj")]
    an = [x for x in names if x.startswith("alphasj")]
    pairs = set()
    pos = {(n, m) for n, m, _ in d.conns()}
    bad_sum, bad_conn, bad_size, bad_align = [], [], [], []
    have_xy = d.polys is not None
    for i, r in enumerate(a):
        n, m = int(r["cellidn"][0]), int(r["cellidm"][0])
        js = [int(r[x][0]) for x in jn]
        al = np.array([float(r[x]) for x in an])
        pairs.add((n, m))
        s = al.sum()
        if not (0 < s < 1):
            bad_sum.append((i, n, m, s))
        if (n, m) not in pos:
            bad_conn.append((i, n, m))
        if d.area[n] <= d.area[m]:
            bad_size.append((i, n, m))
        if have_xy and (n, m) in pos:
            cn, cm = np.array([d.xc[n], d.yc[n]]), np.array([d.xc[m], d.yc[m]])
            P = (1 - s) * cn + sum(w * np.array([d.xc[j], d.yc[j]]) for w, j in zip(al, js))
            L, nrm, _ = TU.shared_edge(d.polys[n], d.polys[m])
            if nrm is not None:
                tang = np.array([-nrm[1], nrm[0]])
                off = abs((cm - P) @ tang)
                if off > 1e-3 * np.hypot(*(cm - cn)):
                    bad_align.append((i, n, m, off))
    res.append(("GNC n-m connected", not bad_conn, f"{len(bad_conn)} of {len(a)}"
                + (f"; first record {bad_conn[0][0] + 1}: {bad_conn[0][1] + 1}-{bad_conn[0][2] + 1}" if bad_conn else "")))
    res.append(("GNC 0 < sum(alpha) < 1", not bad_sum, f"{len(bad_sum)} of {len(a)}"
                + (f"; first record {bad_sum[0][0] + 1}: sum {bad_sum[0][3]:.4g} (MF6 does not check this)" if bad_sum else "")))
    res.append(("GNC ghost node in the coarser cell n", not bad_size, f"{len(bad_size)} of {len(a)}"
                + (f"; first record {bad_size[0][0] + 1}: n={bad_size[0][1] + 1} is not coarser than m (n/m swapped?)" if bad_size else "")))
    if have_xy:
        res.append(("GNC ghost node aligned with cell m", not bad_align, f"{len(bad_align)} of {len(a)}"
                    + (f"; first record {bad_align[0][0] + 1}: off by {bad_align[0][3]:.4g} m (wrong alpha, wrong side "
                       "cell j, or n/m swapped; MF6 runs normally)" if bad_align else "")))
    return pairs


def ref_nodes(ref: Path, gwf: str):
    """(xc, yc, top, bot, heads) per node of a DIS / DISV / DISU reference."""
    grbf = next(iter(sorted(ref.glob(f"{gwf}.dis*.grb"))), None)
    if grbf is None:
        return None
    h = np.asarray(flopy.utils.HeadFile(str(ref / f"{gwf}.hds")).get_data(), float).ravel()
    g = flopy.mf6.utils.MfGrdFile(str(grbf), verbose=False)
    if g.grid_type == "DISU":
        G = TU.grid(grbf)
        return G.xc, G.yc, G.top, G.bot, h
    mg = g.modelgrid
    nlay = mg.nlay
    xc, yc = np.ravel(mg.xcellcenters), np.ravel(mg.ycellcenters)
    top = np.ravel(mg.top)
    botm = np.asarray(mg.botm).reshape(nlay, -1)
    tops = np.vstack([top, botm[:-1]])
    return np.tile(xc, nlay), np.tile(yc, nlay), tops.ravel(), botm.ravel(), h


class Interp:
    """Linear interpolation on the Delaunay triangulation of a node subset (cached per subset)."""

    def __init__(self, x, y, v):
        from scipy.spatial import Delaunay
        self.p = np.c_[x, y]
        self.v = np.asarray(v, float)
        self.tri = Delaunay(self.p)
        self.cen = self.p[self.tri.simplices].mean(axis=1)

    def __call__(self, x, y):
        s = int(self.tri.find_simplex([[x, y]])[0])
        if s < 0:
            s = int(np.argmin(np.hypot(self.cen[:, 0] - x, self.cen[:, 1] - y)))
        b = self.tri.transform[s, :2] @ (np.array([x, y]) - self.tri.transform[s, 2])
        return float(np.r_[b, 1 - b.sum()] @ self.v[self.tri.simplices[s]])


def slice_interp(xc, yc, top, bot, h, z, cache):
    sel = np.where((bot <= z + TOLZ) & (top >= z - TOLZ) & (np.abs(h) < 1e29))[0]
    key = sel.tobytes()
    if key not in cache:
        cache[key] = Interp(xc[sel], yc[sel], h[sel]) if len(sel) >= 3 else None
    return cache[key]


def wel_nodes(model):
    wel = model.get_package("wel")
    if wel is None:
        return []
    for kper, spd in sorted(wel.stress_period_data.get_data().items()):
        if spd is None:
            continue
        out = [(int(rec["cellid"][0]), float(rec["q"])) for rec in spd if rec["q"] != 0]
        if out:
            return out
    return []


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default="gwf")
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--allow-dry", action="store_true")
    ap.add_argument("--ref", type=Path)
    ap.add_argument("--ref-gwf", default="gwf")
    ap.add_argument("--ref-tol", type=float)
    ap.add_argument("--exclude-r", type=float, default=0.0)
    ap.add_argument("--thiem", nargs="+", type=float, metavar="Q T R1 R2")
    ap.add_argument("--gnc", choices=["on", "off"])
    ap.add_argument("--xt3d", choices=["on", "off"])
    a = ap.parse_args()
    res: list[tuple[str, bool | None, str]] = []

    sim = flopy.mf6.MFSimulation.load(sim_ws=str(a.ws), load_only=["disu", "npf", "gnc", "wel"], verbosity_level=0)
    model = sim.get_model(a.gwf)
    disu = model.get_package("disu")
    if disu is None:
        print("[FAIL] no DISU package in the model (this checker is for DISU; DIS: check_gwf.py, DISV: check_disv.py)")
        return 1
    d = Disu(disu)
    xt3d = npf_xt3d(a.ws, a.gwf)
    gnc = model.get_package("gnc")
    ok_struct = check_connectivity(d, res)
    pairs = check_gnc(d, gnc, res) if gnc is not None else set()
    if ok_struct:
        check_geometry(d, res, xt3d, pairs, angldegx_users(a.ws, a.gwf))
    if a.xt3d:
        res.append((f"XT3D is {a.xt3d} as intended", xt3d == (a.xt3d == "on"), f"NPF XT3D={'on' if xt3d else 'off'}"))
    if a.gnc:
        has = gnc is not None
        res.append((f"GNC is {a.gnc} as intended", has == (a.gnc == "on"),
                    f"GNC package {'present' if has else 'absent'}"
                    + (f", {'explicit' if gnc.explicit.get_data() else 'implicit'}" if has else "")))

    def report():
        for name, ok, info in res:
            tag = ok if isinstance(ok, str) else ("WARN" if ok is None else "PASS" if ok else "FAIL")
            print(f"[{tag}] {name} {info}")

    sim_lst = (a.ws / "mfsim.lst").read_text(errors="replace") if (a.ws / "mfsim.lst").exists() else ""
    if "Normal termination" not in sim_lst:
        lines = sim_lst.splitlines()
        s = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), max(len(lines) - 15, 0))
        print("[FAIL] normal termination\n" + "\n".join(lines[s:s + 15]))
        report()
        return 1
    res.insert(0, ("normal termination", True, ""))

    grbf = a.ws / f"{a.gwf}.disu.grb"
    g = flopy.mf6.utils.MfGrdFile(str(grbf), verbose=False)
    act = d.idomain > 0
    inp = {(n, m) for n, m, _ in d.conns() if act[n] and act[m]}
    gia, gja = np.asarray(g.ia, int), np.asarray(g.ja, int)
    grb = {(n, int(m)) for n in range(g.nodes) for m in gja[gia[n] + 1:gia[n + 1]]}
    res.append(("MF6 connections (grb) == DISU input", grb == inp,
                f"{len(grb)} vs {len(inp)} half-connections; grb NJA {g.nja} (idomain-0 nodes drop theirs)"))

    lst = (a.ws / f"{a.gwf}.lst").read_text(errors="replace")
    steps = model_budgets(lst)
    if steps:
        big = max(t for t, _ in steps)
        live = [(t, p) for t, p in steps if t > 1e-6 * max(big, 1e-30) and abs(p) / 100.0 * t > 1e-6]
        worst = max(abs(p) for _, p in live) if live else 0.0
        res.append((f"budget |%diff| <= {a.tol}", worst <= a.tol, f"max={worst:.3g}% over {len(live)} steps"))
    else:
        res.append((f"budget |%diff| <= {a.tol}", "SKIP", "no VOLUME BUDGET in .lst: not checked (add OC printrecord BUDGET)"))

    hall = flopy.utils.HeadFile(str(a.ws / f"{a.gwf}.hds")).get_alldata()
    res.append(("head array shape (1, 1, nodes)", hall.shape[1:] == (1, 1, d.nodes), f"{hall.shape[1:]}"))
    h = np.asarray(hall[-1], float).ravel()
    # a dry node (HDRY) with a wet node below it (through IHC = 0 connections, any depth) lies above the water
    # table: INFO; a dry node with no wet node below FAILs unless --allow-dry
    hv = np.asarray(hall, float).reshape(len(hall), -1)
    dry = (np.abs(hv) >= 1e29) & act[None]
    wet = act[None] & ~dry
    down = {}
    for n, m, p in d.conns():
        if d.ihc[p] == 0 and d.top[m] <= d.bot[n] + TOLZ:
            down.setdefault(n, []).append(m)
    wb = np.zeros_like(wet)
    for _ in range(64):                                   # propagate up the columns; 64 layers is plenty
        new = wb.copy()
        for n, ms in down.items():
            new[:, n] = np.any(wet[:, ms] | wb[:, ms], axis=1)
        if np.array_equal(new, wb):
            break
        wb = new
    nbad, nabove = int((dry & ~wb).any(axis=0).sum()), int((dry & wb).any(axis=0).sum())
    res.append(("no dry cells below the water table (all times)", nbad == 0 or a.allow_dry,
                f"{nbad} active nodes dry with no wet node below them at some time"))
    if nabove:
        res.append(("dry cells above the water table", "INFO", f"{nabove} nodes lie above a wet node at some time: "
                    "the water table is in a lower layer there"))

    wells = wel_nodes(model)
    if (a.ref is not None or a.thiem) and d.polys is None:
        res.append(("reference / Thiem comparison", "SKIP", "needs VERTICES/CELL2D (node centres): not compared"))
    else:
        zmid = 0.5 * (d.top + d.bot)
        if a.ref is not None:
            rn = ref_nodes(a.ref, a.ref_gwf)
            if rn is None:
                res.append(("reference heads", False, f"no {a.ref_gwf}.dis*.grb in {a.ref}"))
            else:
                rx, ry, rt, rb, rh = rn
                keep = act & (np.abs(h) < 1e29)
                for n, _ in wells:
                    keep &= np.hypot(d.xc - d.xc[n], d.yc - d.yc[n]) >= a.exclude_r - 1e-9
                cache, err = {}, []
                for n in np.where(keep)[0]:
                    f = slice_interp(rx, ry, rt, rb, rh, zmid[n], cache)
                    err.append(np.nan if f is None else abs(h[n] - f(d.xc[n], d.yc[n])))
                err = np.array(err)
                rng = float(np.ptp(rh[np.abs(rh) < 1e29]))
                tol = a.ref_tol if a.ref_tol is not None else 0.01 * rng
                ok = bool(np.all(np.isfinite(err))) and float(np.nanmax(err)) <= tol
                res.append((f"heads vs reference (tol {tol:.3g} m)", ok,
                            f"max|err|={np.nanmax(err):.4g} m, RMSE={np.sqrt(np.nanmean(err**2)):.4g} m, {len(err)} nodes "
                            f"(r >= {a.exclude_r:g} m from wells), ref range {rng:.3g} m"
                            + (f", {int(np.isnan(err).sum())} nodes with no reference layer at their elevation"
                               if np.isnan(err).any() else "")))
        if a.thiem:
            q, t, *radii = a.thiem
            if not wells:
                res.append(("Thiem", False, "no WEL entry with q != 0"))
            else:
                nw = wells[0][0]
                xw, yw = d.xc[nw], d.yc[nw]
                f = slice_interp(d.xc, d.yc, d.top, d.bot, h, zmid[nw], {})

                def ring(r):
                    return float(np.mean([f(xw + dx * r, yw + dy * r) for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))]))
                r1 = radii[0]
                h1 = ring(r1)
                worst = 0.0
                for r in radii[1:]:
                    sim_d = ring(r) - h1
                    ana_d = abs(q) / (2 * np.pi * t) * np.log(r / r1)
                    worst = max(worst, abs(sim_d - ana_d) / abs(ana_d))
                    print(f"  thiem r={r:g}: h(r)-h(r1) sim={sim_d:.4f} ana={ana_d:.4f}")
                req = r1 * np.exp(-2 * np.pi * t * (h1 - h[nw]) / abs(q))
                print(f"  well node {nw + 1} (1-based): area {d.area[nw]:.4g} m2; head {h[nw]:.4f} = Thiem head at "
                      f"r_eq={req:.3f} m = {req / np.sqrt(d.area[nw]):.3f}*sqrt(area) (square cell: 0.20*dx). NOT the well-bore head.")
                res.append((f"Thiem differences r1={r1:g} m", worst <= 0.05, f"max rel err={worst:.2%}"))

    report()
    return 0 if all(ok is not False for _, ok, _ in res) else 1     # only a FAIL (False) exits 1


if __name__ == "__main__":
    sys.exit(main())

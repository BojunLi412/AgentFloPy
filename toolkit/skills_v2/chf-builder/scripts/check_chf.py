"""EXPERIMENTAL checks of a MODFLOW 6 CHF (channel flow) simulation. Exit code 1 on any FAIL ([WARN] [INFO] [SKIP]
never; SKIP = not checked because an output or a unit is missing; INFO = no effect on the result asked for).
Verified on MF6 nightly 6.9.0.dev0+67116fb (tolerances calibrated on its output, details.md).

Usage:
  python check_chf.py WS [--chf NAME] [--input-only] [--manning wide|rect] [--cells I J ...] [--outlet-depth D]
                         [--junction] [--wave X C D] [--exchange] [--exchange-ref Q] [--rtol R]

Static input checks (always): DISV1D geometry and vertex sharing, network connectivity, bed slopes, DFW
TIME_CONVERSION vs TDIS units, MANNINGSN magnitude, IDCXS/CXS, initial stage vs bottom, FLW/ZDG/CDB/CHD rows,
outflow boundary, ZDG ROUGH = MANNINGSN / TIME_CONVERSION and CDB WIDTH = channel width x TIME_CONVERSION (P12),
ZDG/CDB IDCXS = DFW IDCXS (P4), Courant number of transient periods, CHF6-GWF6 exchange cells, bed elevations,
solution group, water table below the bed (no bottom cap, P13).

Run status: "Normal termination" -> PASS. A RELEASE MF6 (6.8.1) stops every CHF model with "CHF is still under
development" (P10): FAIL "normal termination" unless --input-only, which gives PASS "input accepted by the MF6
loader" + SKIP "CHF NOT RUN" (a develop/nightly MF6 is needed for results).

Output checks (after Normal termination), with the tolerance and the value seen on the template modes:
  budget percent discrepancy of CHF (and GWF) < 0.1 %                       template: 0.00 % (722 tables, wave)
  stage >= bottom - 1e-6 in every cell and saved time (P13)                 dry channel over a deep water table: -2 m
  --manning wide|rect   depth at --cells (default 10 and 25) vs the normal depth of the FLW total, 0.1 %;  1e-11
  --outlet-depth D      depth of the outlet cell (ZDG/CDB/CHD) vs D (e.g. the critical depth), 1 %;  CDB 0.012 %
  --junction            outlet boundaries = FLW (steady) 0.01 %; every cell with >= 3 connections balances 0.01 %;
                        prints the cross-flow between cells that share the junction vertex (P2)
  --wave X C D          face nearest X: peak time vs Hayami 3 % and peak rise vs Hayami 7 %;  template 0.2 % / 3.9 %
  --exchange            exchange from the CHF-GWF_1 listing rows vs sum C(stage - h), C = BEDLEAK*CFACT (FIXED_)
                        or BEDLEAK*CFACT*WIDTH, 1e-5;  template 5e-8
  --exchange-ref Q      total exchange (+ = channel -> aquifer) vs Q (SFR/RIV twin), --rtol (default 0.5 %); 0.065 %
"""
from __future__ import annotations

import argparse
import math
import re
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tools_chf as T  # noqa: E402

TIME_FACTORS = {"SECONDS": 1.0, "MINUTES": 60.0, "HOURS": 3600.0, "DAYS": 86400.0, "YEARS": 31557600.0}
NCOL = {"FLW6": 2, "CHD6": 2, "ZDG6": 5, "CDB6": 3, "PCP6": 2, "EVP6": 2}
nfail = 0


def out(tag: str, name: str, info: str = "") -> None:
    global nfail
    nfail += tag == "FAIL"
    print(f"[{tag}] {name}" + (f": {info}" if info else ""))


# ------------------------------------------------------------------------------------------------ parsing
def strip(line: str) -> str:
    return re.split(r"[#!]", line, maxsplit=1)[0].strip()


def blocks(path: Path, name: str) -> list:
    """[(header tokens, [rows])] of every BEGIN name ... END name block."""
    res, cur, hdr = [], None, None
    for raw in path.read_text(errors="replace").splitlines():
        s = strip(raw)
        if not s:
            continue
        tok = s.split()
        if tok[0].upper() == "BEGIN" and len(tok) > 1 and tok[1].upper() == name.upper():
            cur, hdr = [], tok[2:]
        elif tok[0].upper() == "END" and cur is not None and len(tok) > 1 and tok[1].upper() == name.upper():
            res.append((hdr, cur))
            cur = None
        elif cur is not None:
            cur.append([t.strip("'\"") for t in tok])
    return res


def rows(path: Path, name: str) -> list:
    return [r for _, rr in blocks(path, name) for r in rr]


def opt(path: Path, key: str):
    for r in rows(path, "options"):
        if r[0].upper() == key.upper():
            return r[1:] if len(r) > 1 else []
    return None


def array(path: Path, name: str, n: int, ws: Path) -> np.ndarray | None:
    """GRIDDATA array: CONSTANT, INTERNAL [FACTOR f], OPEN/CLOSE file, optionally LAYERED (concatenated)."""
    rr = rows(path, "griddata")
    for i, r in enumerate(rr):
        if r[0].upper() != name.upper():
            continue
        layered = len(r) > 1 and r[1].upper() == "LAYERED"
        vals, j = [], i + 1
        while j < len(rr) and len(vals) < n:
            h = rr[j]
            k = h[0].upper()
            if k == "CONSTANT":
                m = n if not layered else None
                vals += [float(h[1])] * (m if m else 1)
                j += 1
                if not layered:
                    break
                continue
            if k == "INTERNAL":
                fac = float(h[h.index("FACTOR") + 1]) if "FACTOR" in [x.upper() for x in h] else 1.0
                j += 1
                chunk = []
                while j < len(rr) and re.match(r"^[-+.\deE]+$", rr[j][0]):
                    chunk += [float(x) * fac for x in rr[j]]
                    j += 1
                vals += chunk
                if not layered:
                    break
                continue
            if k == "OPEN/CLOSE":
                fac = float(h[h.index("FACTOR") + 1]) if "FACTOR" in [x.upper() for x in h] else 1.0
                vals += [float(x) * fac for x in (ws / h[1]).read_text().split()]
                j += 1
                if not layered:
                    break
                continue
            break
        return np.array(vals, float)
    return None


class Chf:
    def __init__(self, ws: Path, name: str | None):
        self.ws = ws
        sim = ws / "mfsim.nam"
        models = [r for r in rows(sim, "models") if r[0].upper() == "CHF6"]
        if not models:
            raise SystemExit(f"[FAIL] no CHF6 model in {sim}")
        m = next((r for r in models if name is None or (len(r) > 2 and r[2].upper() == name.upper())), None)
        if m is None:
            raise SystemExit(f"[FAIL] CHF6 model {name} not in {sim}")
        self.name = m[2] if len(m) > 2 else Path(m[1]).stem
        self.nam = ws / m[1]
        self.pk = {}
        for r in rows(self.nam, "packages"):
            self.pk.setdefault(r[0].upper(), []).append(ws / r[1])
        self.sim = sim

    def one(self, ftype):
        p = self.pk.get(ftype)
        return p[0] if p else None


# ------------------------------------------------------------------------------------------------ checks
def run_status(ws: Path, input_only: bool) -> bool:
    lst = (ws / "mfsim.lst").read_text(errors="replace") if (ws / "mfsim.lst").exists() else ""
    if not lst:
        out("FAIL", "normal termination", "mfsim.lst missing: the simulation was not run")
        return False
    if "Normal termination" in lst:
        out("PASS", "normal termination")
        return True
    rep = lst[lst.find("ERROR REPORT"):] if "ERROR REPORT" in lst else lst[-1500:]
    errs = [m.group(1) for m in re.finditer(r"^\s*\d+\.\s+(.*)$", rep, re.M)]
    gate = bool(errs) and all(T.DEV_GATE in e for e in errs) and "UNIT ERROR" not in rep
    if gate and input_only:
        out("PASS", "input accepted by the MF6 loader", "the only error is the CHF develop-mode gate (P10)")
        out("SKIP", "CHF NOT RUN", "release MF6 build (IDEVELOPMODE = 0): no CHF result exists; output checks not made")
    elif gate:
        out("FAIL", "normal termination", "release MF6 build refuses CHF (P10); run with a develop build, or use "
            "--input-only to check the input only")
    else:
        tail = " | ".join(errs[:3]) if errs else "no ERROR REPORT: MF6 crashed (run it by hand to see stderr, " \
            "e.g. 'forrtl: error (72): floating overflow')"
        conv = "convergence failure" in lst.lower()
        out("FAIL", "normal termination" if conv or "ERROR REPORT" not in lst else "MF6 input errors",
            ("convergence failure (P3 initial stage? P12 ZDG/CDB conversion?) | " if conv else "") + tail)
    return False


def geometry(c: Chf):
    dis = c.one("DISV1D6")
    if dis is None:
        out("FAIL", "DISV1D geometry", "no DISV1D6 package in the CHF name file")
        return None
    dims = {r[0].upper(): int(r[1]) for r in rows(dis, "dimensions")}
    verts = {int(r[0]): (float(r[1]), float(r[2])) for r in rows(dis, "vertices")}
    cells = [(int(r[0]), float(r[1]), [int(x) for x in r[3:3 + int(r[2])]], int(r[2])) for r in rows(dis, "cell1d")]
    n = dims.get("NODES", 0)
    prob = []
    if len(cells) != n:
        prob.append(f"NODES {n} but {len(cells)} CELL1D rows")
    if len(verts) != dims.get("NVERT", -1):
        prob.append(f"NVERT {dims.get('NVERT')} but {len(verts)} VERTICES rows")
    for ic, fdc, iv, ncv in cells:
        if ncv != 2:
            prob.append(f"cell {ic}: NCVERT {ncv} (a channel cell is a segment: 2 vertices)")
        bad = [v for v in iv if v not in verts]
        if bad:
            prob.append(f"cell {ic}: vertex {bad[0]} not in VERTICES (1..{len(verts)})")
        if not 0.0 <= fdc <= 1.0:
            prob.append(f"cell {ic}: FDC {fdc} outside 0..1")
    if prob:
        out("FAIL", "DISV1D geometry", "; ".join(prob[:4]))
        return None
    length = np.array([sum(math.dist(verts[a], verts[b]) for a, b in zip(iv[:-1], iv[1:])) for _, _, iv, _ in cells])
    width = array(dis, "WIDTH", n, c.ws)
    bottom = array(dis, "BOTTOM", n, c.ws)
    if width is None or bottom is None or width.size != n or bottom.size != n:
        out("FAIL", "DISV1D geometry", "WIDTH or BOTTOM missing or wrong length")
        return None
    if (length <= 0).any() or (width <= 0).any():
        out("FAIL", "DISV1D geometry", f"zero-length or zero-width cells: {np.where((length <= 0) | (width <= 0))[0][:5] + 1}")
        return None
    out("PASS", "DISV1D geometry", f"{n} cells, {len(verts)} vertices, length {length.min():g}-{length.max():g} m, "
        f"width {width.min():g}-{width.max():g} m")
    # connectivity by SHARED vertex numbers (MF6 joins cells only through the vertex number)
    by_v = {}
    for i, (_, _, iv, _) in enumerate(cells):
        for v in (iv[0], iv[-1]):
            by_v.setdefault(v, []).append(i)
    nbr = [set() for _ in cells]
    for v, cs in by_v.items():
        for a in cs:
            nbr[a].update(x for x in cs if x != a)
    seen, stack = {0}, [0]
    while stack:
        a = stack.pop()
        for b in nbr[a] - seen:
            seen.add(b)
            stack.append(b)
    # distinct vertex numbers at the same location used as cell ends = a junction that is not one
    ends = {}
    for v in by_v:
        ends.setdefault((round(verts[v][0], 6), round(verts[v][1], 6)), []).append(v)
    dup = [vs for vs in ends.values() if len(vs) > 1]
    if dup:
        out("FAIL", "coincident vertices are shared", f"vertices {dup[0]} sit at the same x, y but are different numbers: "
            "the cells are NOT connected there (P2)")
    else:
        out("PASS", "coincident vertices are shared")
    if len(seen) != len(cells):
        miss = sorted(set(range(len(cells))) - seen)
        out("FAIL", "channel network connected", f"{len(cells) - len(seen)} cells not connected to cell 1, e.g. "
            f"cell {miss[0] + 1} (P2)")
    else:
        out("PASS", "channel network connected", f"{sum(len(x) >= 3 for x in nbr)} junction cell(s) (>= 3 connections)")
    return {"n": n, "length": length, "width": width, "bottom": bottom, "nbr": nbr, "cells": cells, "verts": verts}


def tdis(c: Chf):
    t = next((r[1] for r in rows(c.sim, "timing") if r[0].upper() == "TDIS6"), None)
    p = c.ws / t if t else None
    if p is None or not p.exists():
        return "DAYS", []
    u = (opt(p, "TIME_UNITS") or ["UNKNOWN"])[0].upper()
    per = [(float(r[0]), int(r[1]), float(r[2])) for r in rows(p, "perioddata")]
    return u, per


def dfw(c: Chf, g):
    p = c.one("DFW6")
    units, _ = tdis(c)
    if p is None:
        out("FAIL", "DFW package", "no DFW6 package (MF6 stops: 'DFW6 Package must be specified')")
        return None
    tc = opt(p, "TIME_CONVERSION")
    lc = opt(p, "LENGTH_CONVERSION")
    want = TIME_FACTORS.get(units)
    tcv = float(tc[0]) if tc else None
    if want is None:
        out("SKIP", "Manning time conversion", f"TDIS TIME_UNITS {units}: cannot tell the needed TIME_CONVERSION "
            "(set TDIS TIME_UNITS to enable the check)")
    elif tcv is None and want != 1.0:
        out("FAIL", "Manning time conversion", f"model time in {units.lower()} needs DFW TIME_CONVERSION {want:g} "
            f"(n in s/m^(1/3)); without it the nightly gave depth x482 at cell 10 (128.70 vs 0.267 m), Normal termination (P1)")
    elif tcv is not None and tcv <= 0:
        out("FAIL", "Manning time conversion", f"TIME_CONVERSION {tcv:g} must be > 0 (P1)")
    elif tcv is not None and want and abs(tcv - want) > 1e-6 * want:
        # v2.6.3: MF6 uses the DFW TIME_CONVERSION, never the TDIS TIME_UNITS label: an explicit factor that
        # disagrees with the label sets the model's time unit (ZDG/CDB below are checked against it); INFO
        known = next((u.lower() for u, v in TIME_FACTORS.items() if abs(tcv - v) <= 1e-6 * v), f"{tcv:g} s")
        out("INFO", "Manning time conversion", f"TIME_CONVERSION {tcv:g}: MF6 treats model time as {known}; the TDIS "
            f"TIME_UNITS label {units.lower()} is not used by MF6 (give every rate per {known.rstrip('s')}; P1)")
    else:
        out("PASS", "Manning time conversion", f"TIME_CONVERSION {tcv if tcv is not None else 1:g} for {units.lower()}")
    if lc is not None and float(lc[0]) not in (1.0,) and (opt(c.one("DISV1D6"), "LENGTH_UNITS") or ["?"])[0].upper().startswith("M"):
        out("WARN", "Manning length conversion", f"LENGTH_CONVERSION {lc[0]} in a model in meters (feet: 3.28084)")
    n = array(p, "MANNINGSN", g["n"], c.ws) if g else None
    if n is None:
        out("FAIL", "MANNINGSN", "missing")
        return None
    n = np.broadcast_to(n, (g["n"],)) if n.size == 1 else n
    if (n <= 0).any() or n.min() < 1e-3 or n.max() > 1.0:
        out("FAIL", "MANNINGSN magnitude", f"{n.min():.3g}..{n.max():.3g}: expected s/m^(1/3) 0.01-0.2 "
            "(a value / 86400 means the time conversion was applied by hand, P1)")
    elif n.min() < 0.01 or n.max() > 0.2:
        out("WARN", "MANNINGSN magnitude", f"{n.min():.3g}..{n.max():.3g} outside the usual 0.01-0.2")
    else:
        out("PASS", "MANNINGSN magnitude", f"{n.min():.3g}..{n.max():.3g} s/m^(1/3)")
    idc = array(p, "IDCXS", g["n"], c.ws)
    cxs = c.one("CXS6")
    nsec = 0
    if cxs is not None:
        nsec = int(next((r[1] for r in rows(cxs, "dimensions") if r[0].upper() == "NSECTIONS"), 0))
        pts = rows(cxs, "crosssectiondata")
        bad = []
        for k in range(1, nsec + 1):
            sec = [(float(r[1]), float(r[2]), float(r[3])) for r in pts if len(r) >= 4 and int(r[0]) == k]
            x = [s[0] for s in sec]
            if len(sec) < 2 or any(b < a for a, b in zip(x[:-1], x[1:])) or min(x) < 0 or max(x) > 1:
                bad.append(f"section {k}: xfraction must rise from 0 to 1")
            elif min(s[1] for s in sec) != 0 or any(s[2] <= 0 for s in sec):
                bad.append(f"section {k}: lowest height must be 0 (above BOTTOM), manfraction > 0")
        if any(len(r) < 4 for r in pts):
            bad.append("CROSSSECTIONDATA rows need 4 values: ifno xfraction height manfraction (P4)")
        out("FAIL" if bad else "PASS", "CXS sections", "; ".join(bad[:3]) or f"{nsec} section(s)")
    if idc is not None:
        idc = np.broadcast_to(idc, (g["n"],)) if idc.size == 1 else idc
        if idc.max() > nsec or idc.min() < 0:
            out("FAIL", "IDCXS references a CXS section", f"IDCXS {int(idc.max())} but {nsec} CXS section(s)"
                + (" (no CXS package)" if cxs is None else ""))
        else:
            out("PASS", "IDCXS references a CXS section")
    return n


def initial(c: Chf, g):
    p = c.one("IC6")
    if p is None:
        out("FAIL", "initial stage", "no IC6 package (MF6 stops)")
        return
    s = array(p, "STRT", g["n"], c.ws)
    s = np.broadcast_to(s, (g["n"],)) if s.size == 1 else s
    d = s - g["bottom"]
    if (d < -1e-9).any():
        i = int(np.argmin(d))
        out("FAIL", "initial stage >= bottom", f"cell {i + 1}: STRT {s[i]:.4g} < BOTTOM {g['bottom'][i]:.4g} "
            "(STRT is a stage, not a depth; P3)")
    elif (d < 1e-6).any():
        out("WARN", "initial stage >= bottom", f"{int((d < 1e-6).sum())} cells start dry (STRT = BOTTOM, P3)")
    else:
        out("PASS", "initial stage >= bottom", f"initial depth {d.min():.3g}-{d.max():.3g} m")


def boundaries(c: Chf, g, n_man):
    allrows = {}
    prob = []
    for ft, nc in NCOL.items():
        for p in c.pk.get(ft, []):
            for hdr, rr in blocks(p, "period"):
                for r in rr:
                    if r[0].upper() in ("TIMESERIES",):
                        continue
                    allrows.setdefault(ft, []).append((int(hdr[0]) if hdr else 1, r))
                    if len(r) < nc:
                        prob.append(f"{ft[:-1]} row '{' '.join(r)}' has {len(r)} values, needs {nc} (cell + "
                                    + {"FLW6": "q", "CHD6": "head", "ZDG6": "idcxs width slope rough",
                                       "CDB6": "idcxs width", "PCP6": "rate", "EVP6": "rate"}[ft] + ")")
                    elif not 1 <= int(r[0]) <= g["n"]:
                        prob.append(f"{ft[:-1]} cell {r[0]} outside 1..{g['n']}")
    out("FAIL" if prob else "PASS", "boundary rows (FLW/ZDG/CDB/CHD)", "; ".join(prob[:3]) or
        ", ".join(f"{k[:-1]} {len(v)}" for k, v in allrows.items()))
    if prob:
        return allrows
    if (allrows.get("FLW6") or allrows.get("PCP6")) and not any(allrows.get(k) for k in ("ZDG6", "CDB6", "CHD6")):
        out("FAIL", "outflow boundary", "inflow but no ZDG/CDB/CHD outlet: the water has nowhere to go (P5)")
    else:
        out("PASS", "outflow boundary")
    warn, prob = [], []
    tc = _tconv(c)
    idc = array(c.one("DFW6"), "IDCXS", g["n"], c.ws) if c.one("DFW6") is not None else None
    idc = (np.broadcast_to(idc, (g["n"],)) if idc is not None and idc.size == 1 else idc)
    for kp, r in allrows.get("ZDG6", []):
        i = int(r[0]) - 1
        w, s, rough = float(r[2]), float(r[3]), float(r[4])
        if abs(w - g["width"][i]) > 1e-6 * max(w, 1):
            warn.append(f"ZDG cell {i + 1} width {w:g} vs DISV1D WIDTH {g['width'][i]:g}")
        nb = sorted(g["nbr"][i])
        if len(nb) == 1:
            j = nb[0]
            sl = (g["bottom"][j] - g["bottom"][i]) / (0.5 * (g["length"][i] + g["length"][j]))
            if sl <= 0 or abs(s - sl) > 0.25 * sl:
                warn.append(f"ZDG cell {i + 1} slope {s:g} vs bed slope {sl:.3g}")
        else:
            warn.append(f"ZDG on cell {i + 1} with {len(nb)} neighbours: not a channel end")
        if n_man is not None:
            want = n_man[i] / tc
            if abs(rough - want) > 1e-3 * want:
                prob.append(f"ZDG cell {i + 1} ROUGH {rough:.6g}, expected MANNINGSN/{tc:g} = {want:.6g}"
                            + (" (ROUGH = n: 86400 x the outflow, convergence failure)" if abs(rough - n_man[i]) < 1e-9 else ""))
        if s <= 0:
            prob.append(f"ZDG cell {i + 1}: slope {s:g} must be > 0")
        if idc is not None and int(r[1]) != int(idc[i]):
            prob.append(f"ZDG cell {i + 1} IDCXS {r[1]} vs DFW IDCXS {int(idc[i])} (outlet uses another section, P4)")
    for kp, r in allrows.get("CDB6", []):
        i = int(r[0]) - 1
        w = float(r[2])
        want = g["width"][i] * tc
        if abs(w - want) > 1e-3 * want:
            prob.append(f"CDB cell {i + 1} WIDTH {w:g}, expected channel width x {tc:g} = {want:g} "
                        "(CDB uses g = 9.81 m/s2 unconverted)")
        if idc is not None and int(r[1]) != int(idc[i]):
            prob.append(f"CDB cell {i + 1} IDCXS {r[1]} vs DFW IDCXS {int(idc[i])} (P4)")
    if allrows.get("ZDG6") or allrows.get("CDB6"):
        out("FAIL" if prob else "PASS", "ZDG/CDB unit conversion and section (P12, P4)", "; ".join(prob[:3]))
    if warn:
        out("WARN", "ZDG matches the channel (width, slope)", "; ".join(warn[:3]) + " (P5)")
    elif allrows.get("ZDG6"):
        out("PASS", "ZDG matches the channel (width, slope)")
    return allrows


def _tconv(c) -> float:
    """Seconds per model time unit, for ZDG / CDB (P12): the DFW TIME_CONVERSION when given (MF6 uses it, never the
    TDIS label; v2.6.3), otherwise the TDIS TIME_UNITS label (P1 checks the missing factor), otherwise 1."""
    p = c.one("DFW6")
    tc = opt(p, "TIME_CONVERSION") if p is not None else None
    if tc and float(tc[0]) > 0:
        return float(tc[0])
    units, _ = tdis(c)
    return TIME_FACTORS.get(units, 1.0)


def adverse_slope(g):
    # report the steepest rise between connected cells along the cell numbering (upstream -> downstream)
    rises = [(g["bottom"][j] - g["bottom"][i], i, j) for i, nb in enumerate(g["nbr"]) for j in nb if j == i + 1]
    up = [r for r in rises if r[0] > 1e-9]
    if up:
        r, i, j = max(up)
        out("WARN", "bed slopes downstream along the cell numbering", f"{len(up)} rises, max {r:.3g} m from cell "
            f"{i + 1} to {j + 1} (a pool, or cells not numbered upstream -> downstream)")
    else:
        out("PASS", "bed slopes downstream along the cell numbering")


def courant(c: Chf, g, n_man, allrows):
    units, per = tdis(c)
    sto = c.one("STO6")
    trans = set()
    if sto is not None:
        state = None
        for hdr, rr in blocks(sto, "period"):
            k = int(hdr[0])
            for r in rr:
                state = r[0].upper()
            for kk in range(k, len(per) + 1):
                if state == "TRANSIENT":
                    trans.add(kk)
                else:
                    trans.discard(kk)
    if not trans:
        nflw = len({kp for kp, _ in allrows.get("FLW6", [])})
        if nflw > 1:
            out("WARN", "transient periods", "FLW changes between periods but STO is steady everywhere (P7)")
        return
    qmax = 0.0
    byp = {}
    for kp, r in allrows.get("FLW6", []):
        byp.setdefault(kp, 0.0)
        byp[kp] += float(r[1])
    qmax = max(byp.values(), default=0.0)
    if qmax <= 0 or n_man is None:
        return
    conv = TIME_FACTORS.get(units, 86400.0)
    w = float(np.median(g["width"]))
    sl = [(g["bottom"][i] - g["bottom"][i + 1]) / (0.5 * (g["length"][i] + g["length"][i + 1]))
          for i in range(g["n"] - 1) if (i + 1) in g["nbr"][i]]
    s = float(np.median([x for x in sl if x > 0])) if any(x > 0 for x in sl) else None
    if s is None:
        return
    cel = T.celerity(qmax, float(np.median(n_man)), w, s, conv)
    dt = max(pl / nstp if tm == 1 else pl * (tm - 1) / (tm ** nstp - 1) * tm ** (nstp - 1)
             for k, (pl, nstp, tm) in enumerate(per, 1) if k in trans)
    cr = cel * dt / float(g["length"].min())
    # DFW is implicit: any Courant number is stable. A large one only smears a flood wave (P7: rise / Hayami 0.78
    # at Cr ~0.5); volumes and slow exchange are not affected, so this is information, and --wave tests the shape.
    tag = "PASS" if cr <= 1.0 else "INFO"
    out(tag, "Courant number <= 1", f"c = {cel:.4g} m/{units.lower()[:-1]} at Q {qmax:.4g}, dt {dt:.4g}, "
        f"dx {g['length'].min():g}: Cr = {cr:.2f}" + ("" if cr <= 1 else " (implicit: stable; a flood-wave peak is "
                                                     "smeared, volumes are not: P7; --wave X C D tests the wave)"))


def exchange(c: Chf, g):
    ex = [r for r in rows(c.sim, "exchanges") if r[0].upper() in ("CHF6-GWF6",)]
    if not ex:
        return None
    if len(ex[0]) < 4:
        out("FAIL", "exchange line in mfsim.nam", f"'{' '.join(ex[0])}': needs CHF6-GWF6 FILE CHF_NAME GWF_NAME")
        return None
    r = ex[0]
    p = c.ws / r[1]
    gwf = r[3]
    gm = next((x for x in rows(c.sim, "models") if x[0].upper() == "GWF6" and
               (x[2] if len(x) > 2 else Path(x[1]).stem).upper() == gwf.upper()), None)
    sg = [x for x in rows(c.sim, "solutiongroup") if x[0].upper().startswith("IMS")]
    same = any(c.name.upper() in [t.upper() for t in x[2:]] and gwf.upper() in [t.upper() for t in x[2:]] for x in sg)
    out("PASS" if same else "FAIL", "CHF and GWF in the same solution",
        "" if same else "put both model names on ONE IMS6 line of the SOLUTIONGROUP ('Models must be in same solution', P6)")
    fixed = opt(p, "FIXED_CONDUCTANCE") is not None
    out("PASS", "exchange conductance", "FIXED_CONDUCTANCE: C = BEDLEAK*CFACT (CFACT = width*length)" if fixed else
        "no FIXED_CONDUCTANCE: C = BEDLEAK*CFACT*WIDTH (CFACT must be a LENGTH; width*length gives width x the flow, P6)")
    ed = rows(p, "exchangedata")
    gnam = c.ws / gm[1]
    gpk = {x[0].upper(): c.ws / x[1] for x in rows(gnam, "packages")}
    dis = gpk.get("DIS6")
    if dis is None:
        out("SKIP", "exchange cells", "GWF grid is not DIS: cellids not checked")
        return {"rows": [], "fixed": fixed, "gwf": gwf}
    d = {x[0].upper(): int(x[1]) for x in rows(dis, "dimensions")}
    nl, nr, ncl = d["NLAY"], d["NROW"], d["NCOL"]
    top = array(dis, "TOP", nr * ncl, c.ws)
    bot = array(dis, "BOTM", nl * nr * ncl, c.ws)
    top = np.broadcast_to(top, (nr * ncl,)) if top.size == 1 else top
    bot = np.repeat(bot, nr * ncl) if bot.size == nl else bot
    prob, warn, out_rows = [], [], []
    for x in ed:
        ic = int(x[0])
        k, i, j = (int(v) for v in x[1:4])
        bl, cf = float(x[4]), float(x[5])
        if not 1 <= ic <= g["n"]:
            prob.append(f"CHF cell {ic} outside 1..{g['n']}")
            continue
        if not (1 <= k <= nl and 1 <= i <= nr and 1 <= j <= ncl):
            prob.append(f"GWF cell ({k}, {i}, {j}) outside the grid {nl}x{nr}x{ncl} (1-based in the file)")
            continue
        node = (k - 1) * nr * ncl + (i - 1) * ncl + (j - 1)
        ztop = top[(i - 1) * ncl + (j - 1)] if k == 1 else bot[node - nr * ncl]
        zb = g["bottom"][ic - 1]
        if zb < bot[node]:
            prob.append(f"CHF cell {ic} bottom {zb:g} below GWF cell bottom {bot[node]:g}")
        elif zb > ztop + 1e-6:
            warn.append(f"CHF cell {ic} bottom {zb:g} above GWF cell top {ztop:g}")
        if bl <= 0 or cf <= 0:
            prob.append(f"CHF cell {ic}: BEDLEAK {bl:g}, CFACT {cf:g} must be > 0")
        out_rows.append((ic, node, bl, cf))
    out("FAIL" if prob else "PASS", "exchange cells and bed elevations", "; ".join(prob[:3]) or
        f"{len(ed)} connections, BEDLEAK*CFACT {min(r[2] * r[3] for r in out_rows):g}-"
        f"{max(r[2] * r[3] for r in out_rows):g}")
    if not fixed:
        big = [r for r in out_rows if r[3] > 1.5 * g["length"][r[0] - 1]]
        if big:
            out("WARN", "CFACT is a length without FIXED_CONDUCTANCE", f"cell {big[0][0]}: CFACT {big[0][3]:g} > cell "
                f"length {g['length'][big[0][0] - 1]:g} (an area? C would be x WIDTH too large, P6)")
    if warn:
        out("WARN", "channel bottom within the GWF cell", "; ".join(warn[:3]) + " (by analogy with SFR P2)")
    return {"rows": out_rows, "fixed": fixed, "gwf": gwf}


# ------------------------------------------------------------------------------------------------ output checks
def outputs(c: Chf, g, n_man, allrows, exg, a):
    pd = T.chf_percent_discrepancy(c.ws / f"{c.name}.lst")
    if pd:
        w = max(abs(x) for x in pd)
        out("PASS" if w < 0.1 else "FAIL", "CHF budget discrepancy < 0.1 %", f"max |{w:.4g}| % over {len(pd)} tables"
            + ("" if w < 0.1 else " (dry channel over a deep water table? P13)"))
    else:
        out("SKIP", "CHF budget discrepancy", f"no PERCENT DISCREPANCY in {c.name}.lst: not checked (PRINT BUDGET in OC)")
    if exg:
        pg = T.chf_percent_discrepancy(c.ws / f"{exg['gwf']}.lst")
        if pg:
            w = max(map(abs, pg))
            out("PASS" if w < 0.1 else "FAIL", "GWF budget discrepancy < 0.1 %", f"max |{w:.4g}| %")
    t, st = T.chf_stage(c.ws, time="all")
    d = st - g["bottom"][None, :]
    k = np.unravel_index(np.argmin(d), d.shape)
    out("PASS" if d.min() >= -1e-6 else "FAIL", "stage >= bottom", f"min depth {d.min():.4g} m (cell {k[1] + 1}, "
        f"t {t[k[0]]:g})" + ("" if d.min() >= -1e-6 else ": stage below the bed = negative water (P13)"))
    units, per = tdis(c)
    conv = TIME_FACTORS.get(units, 86400.0)
    last = max((kp for kp, _ in allrows.get("FLW6", [])), default=1)
    qin = sum(float(r[1]) for kp, r in allrows.get("FLW6", []) if kp == last)
    if a.manning:
        dl = d[-1]
        for i in a.cells or [10, 25]:
            j = i if i < g["n"] else i - 2
            s = (g["bottom"][j - 1] - g["bottom"][j]) / (0.5 * (g["length"][j - 1] + g["length"][j]))
            dn = T.normal_depth(qin, float(n_man[i - 1]), float(g["width"][i - 1]), s, conv, a.manning)
            err = abs(dl[i - 1] - dn) / dn
            out("PASS" if err < 1e-3 else "FAIL", f"Manning depth cell {i}",
                f"{dl[i - 1]:.7g} vs {a.manning} normal depth {dn:.7g} m ({err:.2e}); Q {qin:.6g}")
    if a.outlet_depth is not None:
        cells = [int(r[0]) for ft in ("ZDG6", "CDB6", "CHD6") for _, r in allrows.get(ft, [])]
        for i in sorted(set(cells)):
            err = abs(d[-1][i - 1] - a.outlet_depth) / a.outlet_depth
            out("PASS" if err < 0.01 else "FAIL", f"outlet depth cell {i}",
                f"{d[-1][i - 1]:.6g} vs {a.outlet_depth:.6g} m ({err:.3%})")
    if a.junction:
        bud = T.chf_budget(c.ws)
        outb = sum(v[1] - v[0] for k2, v in bud.items() if k2 in ("ZDG", "CDB", "CHD"))
        inb = sum(v[0] - v[1] for k2, v in bud.items() if k2 in ("FLW", "PCP"))
        rel = abs(outb - inb) / max(inb, 1e-30)
        out("PASS" if rel < 1e-4 else "FAIL", "outflow = inflow (steady)", f"out {outb:.8g} vs in {inb:.8g} ({rel:.2e})")
        for i, nb in enumerate(g["nbr"]):
            if len(nb) >= 3:
                qs = {j: T.chf_face_flow(c.ws, j + 1, i + 1) for j in sorted(nb)}
                ext = sum(float(r[1]) for kp, r in allrows.get("FLW6", []) if kp == last and int(r[0]) == i + 1)
                qi = sum(q for q in qs.values() if q > 0) + ext
                qo = -sum(q for q in qs.values() if q < 0)
                rel = abs(qi - qo) / max(qi, 1e-30)
                out("PASS" if rel < 1e-4 else "FAIL", f"junction cell {i + 1} balance",
                    f"in {qi:.8g} vs out {qo:.8g} ({rel:.2e}); face flows into it "
                    + ", ".join(f"{j + 1}: {q:.6g}" for j, q in qs.items()))
    if a.wave:
        x, cel, dif = a.wave
        xs = np.cumsum(g["length"])
        i = int(np.argmin(abs(xs - x)))
        times, qf = T.chf_face_flow(c.ws, i + 1, i + 2, "all")
        t0 = per[0][0]
        ts = times - t0
        flw = {kp: sum(float(r[1]) for kq, r in allrows["FLW6"] if kq == kp) for kp, _ in allrows["FLW6"]}
        ends = np.cumsum([p[0] for p in per]) - t0
        fine = np.arange(0, ts.max() + 1e-12, min(np.diff(ts).min() / 4, 1 / 1440))
        qin_f = np.array([flw.get(int(np.searchsorted(ends, tt, side="left")) + 1, flw[max(flw)]) for tt in fine])
        qin_f[0] = flw[1]
        ref = T.hayami_outflow(fine, qin_f, xs[i], cel, dif)
        tp, qp = ts[np.argmax(qf)], qf.max()
        tr, qr = fine[np.argmax(ref)], ref.max()
        e_t = abs(tp - tr) / max(tr, 1e-30)
        e_q = abs((qp - flw[1]) - (qr - flw[1])) / max(qr - flw[1], 1e-30)
        out("PASS" if e_t < 0.03 else "FAIL", "wave peak time vs Hayami", f"{tp * 24:.4g} vs {tr * 24:.4g} h ({e_t:.1%}) "
            f"at x {xs[i]:g} m")
        out("PASS" if e_q < 0.07 else "FAIL", "wave peak rise vs Hayami", f"{qp - flw[1]:.6g} vs {qr - flw[1]:.6g} "
            f"({(qp - flw[1]) / (qr - flw[1]):.3f} of Hayami; numerical diffusion, P7)")
    if exg and (a.exchange or a.exchange_ref is not None):
        import flopy
        h = flopy.utils.HeadFile(str(c.ws / f"{exg['gwf']}.hds")).get_data().ravel()
        st_last = st[-1]
        cfac = (lambda ic: 1.0) if exg["fixed"] else (lambda ic: float(g["width"][ic - 1]))
        q = sum(bl * cf * cfac(ic) * (st_last[ic - 1] - h[node]) for ic, node, bl, cf in exg["rows"])
        qg = T.exchange_flow(c.ws, exg["gwf"])
        below = [ic for ic, node, bl, cf in exg["rows"] if h[node] < g["bottom"][ic - 1]]
        if below:
            out("WARN", "water table below the channel bed", f"{len(below)} cells: CHF has no bottom cap, the "
                "exchange keeps growing with depth to water (RIV/SFR would cap it; P13)")
        if a.exchange:
            if qg is None:
                out("SKIP", "exchange consistency", f"no CHF-GWF row in {exg['gwf']}.lst: not compared (PRINT BUDGET "
                    "in the GWF OC)")
            else:
                rel = abs(qg - q) / max(abs(q), 1e-30)
                out("PASS" if rel < 1e-5 else "FAIL", "exchange consistency",
                    f"listing {qg:.8g} vs sum C(stage - h) {q:.8g} ({rel:.1e}; + = channel -> aquifer)")
        if a.exchange_ref is not None:
            v = qg if qg is not None else q
            rel = abs(v - a.exchange_ref) / max(abs(a.exchange_ref), 1e-30)
            out("PASS" if rel < a.rtol else "FAIL", "exchange vs reference", f"{v:.8g} vs {a.exchange_ref:.8g} ({rel:.3%})")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("ws", type=Path)
    ap.add_argument("--chf")
    ap.add_argument("--input-only", action="store_true")
    ap.add_argument("--manning", choices=["wide", "rect"])
    ap.add_argument("--cells", type=int, nargs="+")
    ap.add_argument("--junction", action="store_true")
    ap.add_argument("--wave", type=float, nargs=3, metavar=("X", "C", "D"))
    ap.add_argument("--exchange", action="store_true")
    ap.add_argument("--exchange-ref", type=float)
    ap.add_argument("--outlet-depth", type=float)
    ap.add_argument("--rtol", type=float, default=0.005)
    a = ap.parse_args(argv)
    c = Chf(a.ws, a.chf)
    print(f"check_chf (EXPERIMENTAL) {a.ws} [{c.name}]")
    ran = run_status(a.ws, a.input_only)
    g = geometry(c)
    if g is None:
        print(f"check_chf: {nfail} FAIL")
        return 1
    n_man = dfw(c, g)
    initial(c, g)
    allrows = boundaries(c, g, n_man)
    adverse_slope(g)
    courant(c, g, n_man, allrows)
    exg = exchange(c, g)
    if ran:
        try:
            outputs(c, g, n_man, allrows, exg, a)
        except Exception as e:                                    # noqa: BLE001
            out("FAIL", "output checks (UNVERIFIED readers)", repr(e)[:300])
    elif any((a.manning, a.junction, a.wave, a.exchange, a.exchange_ref is not None, a.outlet_depth is not None)):
        out("SKIP", "analytical checks", "the CHF model did not run: not made")
    print(f"check_chf: {nfail} FAIL")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())

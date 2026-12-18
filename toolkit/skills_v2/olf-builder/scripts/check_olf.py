"""EXPERIMENTAL post-run checks for a MODFLOW 6 OLF (overland flow) model, optionally coupled to GWF
by an OLF6-GWF6 exchange. Exit code 1 if any check FAILs ([WARN] [INFO] [SKIP] never do; SKIP = not checked
because an output or a unit is missing). Rates are in the model's own units (TDIS TIME_UNITS, DIS LENGTH_UNITS).

Usage:
  python check_olf.py WS [--olf olf] [--gwf gwf] [--tol 1] [--bal-tol 0.1] [--parse-only]
                         [--plane RAIN S0 N [--kw-tol 0.02]]
                         [--rising RAIN S0 N [--rise-tol 0.02]]
                         [--depression ZSPILL [--dep-tol 0.01]]

Verified on MF6 nightly 6.9.0.dev0+67116fb (scripts/selftest.py, RUN level). The release MF6 6.8.1
refuses OLF (P13): use --parse-only with it (static checks only). Tolerances calibrated on the template
modes (observed value in brackets); they are not general error bounds.

Checks:
  0. MF6 ran: "Normal termination". A release build stops OLF with "OLF is still under development":
     FAIL "OLF ran (develop build needed)" plus "static input parsed by MF6" PASS when the gate is the only
     error; --parse-only accepts the gate and skips the run checks.
  1. DFW TIME_CONVERSION matches TDIS TIME_UNITS (DAYS 86400 ...); LENGTH_CONVERSION matches LENGTH_UNITS (P1).
  2. ZDG rough == DFW n / TIME_CONVERSION and CDB width == face width * TIME_CONVERSION: ZDG and CDB
     ignore TIME_CONVERSION (P1; plane with rough = n: outflow 0.82 instead of 120 m3/d) [FAIL];
     ZDG slope > 0 [FAIL]; ZDG slope == a land-surface (bottom) gradient into the outlet cell from a higher
     neighbour, within 5 % (DIS2D; along the face the ZDG width names; v2.7) [FAIL]; ZDG/CDB width (after the conversion) == DELR or DELC [WARN] (P9).
  3. IC STRT >= land surface (STRT is a stage, P2) [FAIL].
  4. stress-package and exchange rows have exactly the cellid + value columns (no AUXILIARY/BOUNDNAMES):
     a 3-integer DIS2D cellid in PCP runs silently with the 3rd integer as the rate (P11, x21 rain); an
     extra index in EXCHANGEDATA shifts bedleak/cfact (P16) [FAIL].
  5. Manning n within 0.005-1 s/m^(1/3) [WARN]; PCP <= 2 m/d after converting the model units [WARN] (P4);
     an outlet exists [WARN].
  6. exchange: CFACT == OLF cell area unless FIXED_CONDUCTANCE (P5) [FAIL]; each OLF cell once [FAIL];
     FIXED_CONDUCTANCE [WARN; INFO after a run, check 10 measures it] (P7, P3); GWF top != land surface [WARN] (P6).
  7. OC saves STAGE and BUDGET and prints BUDGET ALL (P14, P15) [INFO: the checks that need a missing
     output are SKIPped].
  8. DIS2D INTERNAL arrays start every grid row on a new line (P12) [FAIL].
  9. OLF and GWF VOLUME BUDGET |%diff| <= --tol for every printed step [0.00] (SKIP without printed tables).
 10. no negative depth: stage >= land - 1e-4 m at every saved time (P3) [min 6e-11 m]; FAIL when the negative
     volume exceeds 0.1 % of the gross inflow volume (water from nothing), else WARN.
 11. surface-water balance from the STAGE file: sum area*(depth_end - depth_0) == cumulative inflow -
     outflow - exchange within --bal-tol % of the gross inflow [<= 1e-6 %].
 12. coupled: cumulative exchange OLF == -GWF (rel 1e-4: list files print 5 digits); total balance
     (OLF + GWF boundary terms, incl. the GWF FLOW-JA-FACE-CHD row, P19) == dS_olf + dS_gwf (--bal-tol).
 13. --plane RAIN S0 N: final outflow == RAIN*area (0.5 %) [2e-11]; depth of every cell vs the steady
     kinematic wave at the DOWNSTREAM face h = (RAIN x_face / alpha)^(3/5) (--kw-tol) [0.74 %] (P17).
 14. --rising RAIN S0 N: time at which outflow reaches 50 % of RAIN*L*W vs KW t50 = 0.5^0.6 t_e
     (--rise-tol) [0.00 % at 5 s steps; 3.9 % at 120 s].
 15. --depression ZSPILL: final ponded volume == volume below ZSPILL (--dep-tol) [0.009 % after 1 d].
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tools_olf as T  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
import mf6_units as U  # noqa: E402

RES = {"FAIL": 0, "PASS": 0, "WARN": 0, "INFO": 0, "SKIP": 0}
NVAL = {"PCP6": 1, "EVP6": 1, "FLW6": 1, "CHD6": 1, "ZDG6": 4, "CDB6": 2}   # values after the cellid


def say(tag: str, text: str) -> None:
    RES[tag] = RES.get(tag, 0) + 1
    print(f"[{tag}] {text}")


def nam_packages(ws: Path, name: str) -> dict:
    out: dict = {}
    for r in T.read_blocks(ws / f"{name}.nam").get("PACKAGES", []):
        out.setdefault(r[0].upper(), []).append(r[1])
    return out


def options(path: Path) -> dict:
    return {r[0].upper(): r[1:] for r in T.read_blocks(path).get("OPTIONS", [])}


def period_rows(path: Path) -> dict:
    return {int(k.split()[1]) - 1: rows for k, rows in T.read_blocks(path).items() if k.startswith("PERIOD ")}


def ncid(grid: dict) -> int:
    return 2 if grid["kind"] == "DIS2D" else 1


def cell_index(tok: list, grid: dict) -> tuple[int, int]:
    if grid["kind"] == "DIS2D":
        return (int(tok[0]) - 1) * grid["ncol"] + int(tok[1]) - 1, 2
    return int(tok[0]) - 1, 1


def sim_models(ws: Path):
    b = T.read_blocks(ws / "mfsim.nam")
    models = {r[2] if len(r) > 2 else Path(r[1]).stem: r[0].upper() for r in b.get("MODELS", [])}
    exch = [r for r in b.get("EXCHANGES", []) if len(r) >= 4]
    tdis = next((r[1] for r in b.get("TIMING", []) if r[0].upper() == "TDIS6"), None)
    return models, exch, tdis


def _isnum(s) -> bool:
    try:
        float(s)
        return True
    except ValueError:
        return False


def _faces(grid, node):
    if grid["kind"] != "DIS2D":
        return None
    i, j = divmod(node, grid["ncol"])
    return grid["delr"][j], grid["delc"][i]


def _outlet_gradients(grid, node, width=None):
    """Bottom gradients from each higher DIS2D neighbour down into the outlet `node`, along the direction the ZDG
    drains when its width tells it (DELC: across a column face, flow in x; DELR: across a row face, flow in y);
    square cells or another width: every direction. [] if no neighbour is higher or not DIS2D."""
    if grid["kind"] != "DIS2D":
        return []
    nr, nc = grid["nrow"], grid["ncol"]
    i, j = divmod(node, nc)
    bot = np.asarray(grid["bottom"], float).ravel()
    dirs = ((-1, 0), (1, 0), (0, -1), (0, 1))
    if width is not None:
        wx = abs(width - grid["delc"][i]) <= 0.01 * width
        wy = abs(width - grid["delr"][j]) <= 0.01 * width
        if wx != wy:
            dirs = ((0, -1), (0, 1)) if wx else ((-1, 0), (1, 0))
    out = []
    for di, dj in dirs:
        ii, jj = i + di, j + dj
        if not (0 <= ii < nr and 0 <= jj < nc):
            continue
        d = 0.5 * (grid["delc"][i] + grid["delc"][ii]) if di else 0.5 * (grid["delr"][j] + grid["delr"][jj])
        g = (bot[ii * nc + jj] - bot[node]) / d
        if g > 0:
            out.append(float(g))
    return out


def _outlet_gradient(grid, node, width=None):
    """The steepest of _outlet_gradients (None if there is none)."""
    g = _outlet_gradients(grid, node, width)
    return max(g) if g else None


# ============================================================================ static checks
def static_checks(ws: Path, olf: str, gwf: str | None, grid: dict, pk: dict, tdis: str | None, ran: bool = False) -> dict:
    st = {}
    # 1 DFW units
    tu = U.time_units(ws)
    st["tu"], st["ulab"] = tu, _unit_label(ws, olf)
    o = options(ws / pk["DFW6"][0])
    tc = float(o["TIME_CONVERSION"][0]) if "TIME_CONVERSION" in o else 1.0
    st["tc"] = tc
    want = T.TIME_CONVERSION.get(tu)
    if want is None:
        say("SKIP", f"DFW TIME_CONVERSION vs TDIS TIME_UNITS: TIME_UNITS {tu}, so the needed TIME_CONVERSION is "
                    f"unknown ({tc:g} given); set TDIS TIME_UNITS to enable the check")
    elif abs(tc - want) > 1e-9 * want and "TIME_CONVERSION" in o and tc > 0:
        # v2.6.3: an explicit TIME_CONVERSION is what MF6 uses; the TDIS TIME_UNITS label is not (INFO)
        known = next((u.lower() for u, v in T.TIME_CONVERSION.items() if abs(tc - v) <= 1e-9 * v), f"{tc:g} s")
        say("INFO", f"DFW TIME_CONVERSION {tc:g}: MF6 treats model time as {known}; the TDIS TIME_UNITS label {tu} is "
                    f"not used by MF6 (give every rate per {known.rstrip('s')}; P1)")
    elif abs(tc - want) > 1e-9 * want:
        say("FAIL", f"DFW TIME_CONVERSION matches TDIS TIME_UNITS: {tu} needs {want:g}, found {tc:g} -> DFW flow "
                    f"x{tc / want:.3g} (plane: outflow 2.6 instead of 120 m3/d after 2 h) (P1)")
    else:
        say("PASS", f"DFW TIME_CONVERSION matches TDIS TIME_UNITS ({tu}, {tc:g})")
    disf = ws / (pk.get("DIS2D6") or pk.get("DISV2D6"))[0]
    lu = (options(disf).get("LENGTH_UNITS") or ["METERS"])[0].upper()
    lc = float(o["LENGTH_CONVERSION"][0]) if "LENGTH_CONVERSION" in o else 1.0
    if lu in T.LENGTH_CONVERSION and abs(lc - T.LENGTH_CONVERSION[lu]) > 1e-3:
        say("FAIL", f"DFW LENGTH_CONVERSION matches LENGTH_UNITS {lu}: need {T.LENGTH_CONVERSION[lu]:g}, found {lc:g} (P1)")
    nn = grid["bottom"].size
    n_arr = T.read_arrays(ws / pk["DFW6"][0], {"MANNINGSN": nn}).get("MANNINGSN")
    st["n"] = n_arr
    # 2 ZDG / CDB conversion (P1, P9, P10)
    zbad, cbad = [], []
    for ftype in ("ZDG6", "CDB6"):
        for f in pk.get(ftype, []):
            if any(k in options(ws / f) for k in ("AUXILIARY", "BOUNDNAMES")):
                continue
            for rows in period_rows(ws / f).values():
                for r in rows:
                    if len(r) != ncid(grid) + NVAL[ftype] or not all(_isnum(x) for x in r):
                        continue                                     # reported by check 4
                    node, k = cell_index(r, grid)
                    width = float(r[k + 1])
                    faces = _faces(grid, node)
                    if ftype == "ZDG6":
                        slope, rough = float(r[k + 2]), float(r[k + 3])
                        if slope <= 0:
                            say("FAIL", f"ZDG slope > 0 at cell {node + 1}: found {slope:g}, no outflow; the outlet "
                                        "ponds without an error (plane: 0.432 m deep) (P9)")
                        gs = _outlet_gradients(grid, node, width)
                        g = max(gs) if gs else None
                        if slope > 0 and gs and all(abs(slope - x) > 0.05 * x for x in gs):
                            # v2.7 (skill gap G8, step 2b ESW02): a template default bound at import kept the land
                            # slope at 0.010 while the outlet slope became 0.015 -> -18 % outflow
                            say("FAIL", f"ZDG slope == land-surface gradient at the outlet cell {node + 1}: ZDG slope "
                                        f"{slope:g}, bottom gradient into the cell {g:.6g}; the outlet's normal depth "
                                        "then belongs to another plane (step 2b ESW02: 0.015 vs 0.010, outflow -18 %). "
                                        "Give the ZDG the slope of the land surface it drains (P9)")
                        if n_arr is not None:
                            want_r = n_arr[node] / tc
                            if abs(rough - want_r) > 1e-6 * want_r:
                                zbad.append((node + 1, rough, want_r, n_arr[node]))
                        if faces and min(abs(width - fw) for fw in faces) > 0.01 * width:
                            say("WARN", f"ZDG width {width:g} at cell {node + 1} is neither DELR {faces[0]:g} nor DELC "
                                        f"{faces[1]:g}: outlet depth scales with width^-0.6 (P9)")
                    else:
                        if faces:
                            w = width / tc
                            if min(abs(w - fw) for fw in faces) > 0.01 * w:
                                cbad.append((node + 1, width, faces))
    if zbad:
        c, r, w, n = zbad[0]
        say("FAIL", f"ZDG rough == DFW n / TIME_CONVERSION (ZDG ignores TIME_CONVERSION and works in seconds): cell {c} "
                    f"rough {r:.4g}, needs {w:.4g} (= {n:g}/{tc:g}); outflow off by x{w / r:.3g} (days model with rough = "
                    "n: 0.82 instead of 120 m3/d, outlet ponds 0.43 m) (P1)")
    elif pk.get("ZDG6") and n_arr is not None:
        say("PASS", "ZDG rough == DFW n / TIME_CONVERSION")
    if cbad:
        c, w, faces = cbad[0]
        say("FAIL", f"CDB width == face width * TIME_CONVERSION (CDB uses g in m/s2): cell {c} width {w:g}, needs "
                    f"{faces[0] * tc:g} or {faces[1] * tc:g}; else the outflow is /{tc:g} (depression never drains "
                    "below the spill: 540 vs 482 m3) (P1, P10)")
    elif pk.get("CDB6") and grid["kind"] == "DIS2D":
        say("PASS", "CDB width == face width * TIME_CONVERSION")
    # 3 strt
    strt = T.read_arrays(ws / pk["IC6"][0], {"STRT": nn}).get("STRT")
    bot = grid["bottom"]
    if strt is None:
        say("SKIP", "IC STRT not readable (not CONSTANT/INTERNAL): STRT >= land surface not checked")
    elif (strt < bot - 1e-9).any():
        below = strt < bot - 1e-9
        say("FAIL", f"STRT is a stage >= land surface: {below.sum()} of {nn} cells below it (min depth "
                    f"{(strt - bot).min():.4g} m); MF6 books it as negative water and rain first fills the hole "
                    "(plane STRT = 0: outflow 12 instead of 120 m3/d) (P2)")
    else:
        say("PASS", f"STRT is a stage >= land surface in all {nn} cells (max initial depth {(strt - bot).max():.4g} m)")
    st["strt"] = strt
    # 4 row token counts (P11, P16)
    bad = []
    for ftype, nv in NVAL.items():
        for f in pk.get(ftype, []):
            if any(k in options(ws / f) for k in ("AUXILIARY", "BOUNDNAMES", "TS6")):
                continue
            for kper, rows in period_rows(ws / f).items():
                for r in rows:
                    if len(r) != ncid(grid) + nv:
                        bad.append(f"{ftype[:-1]} period {kper + 1}: '{' '.join(r)}' has {len(r)} values, needs "
                                   f"{ncid(grid)} cellid + {nv}")
    if bad:
        say("FAIL", f"stress rows have cellid + value columns only: {len(bad)} rows differ, e.g. {bad[0]}; a "
                    "3-integer DIS2D cellid runs silently with the 3rd integer as the rate (P11)")
    else:
        say("PASS", "stress rows have cellid + value columns only")
    for f in pk.get("PCP6", []):
        rates = [float(r[ncid(grid)]) for rows in period_rows(ws / f).values() for r in rows
                 if len(r) > ncid(grid) and _isnum(r[ncid(grid)])]
        dpu, mpu = U.days_per_unit(tu), U.meters_per_unit(U.length_units(ws, olf))
        if rates and dpu is not None and max(rates) * (mpu or 1.0) / dpu > 2.0:
            r = max(rates) * (mpu or 1.0) / dpu
            ul = st['ulab'].replace('3', '')
            say("WARN", f"PCP rate up to {max(rates):g} {ul}" + (f" = {r:g} m/d" if ul != "m/d" else "")
                + " (> 2 m/d = 83 mm/h): mm/h or mm/d typed in the model's length/time units? (P4)")
    # 5 misc
    if n_arr is not None and ((n_arr < 0.005).any() or (n_arr > 1.0).any()):
        say("WARN", f"Manning n {n_arr.min():.3g}-{n_arr.max():.3g} outside 0.005-1 s/m^(1/3): keep n in SI seconds (P1)")
    if not any(pk.get(k) for k in ("ZDG6", "CDB6", "CHD6")):
        say("WARN", "no ZDG/CDB/CHD outlet: closed basin, water leaves only by EVP or the exchange")
    # 6 exchange
    st["exch_file"] = None
    if gwf:
        _, exch, _ = sim_models(ws)
        ef = [r for r in exch if r[0].upper() == "OLF6-GWF6" and r[2].upper() == olf.upper()]
        if not ef:
            say("FAIL", f"--gwf {gwf} given but mfsim.nam has no OLF6-GWF6 exchange with OLF model {olf} first")
        else:
            st["exch_file"] = ef[0][1]
            eo = options(ws / ef[0][1])
            rows = T.read_blocks(ws / ef[0][1]).get("EXCHANGEDATA", [])
            fixed = "FIXED_CONDUCTANCE" in eo
            if fixed:
                # a run is judged by its result (check 10: negative depth); without a run this is the only signal
                say("INFO" if ran else "WARN", "FIXED_CONDUCTANCE: a dry cell keeps losing water to the aquifer and "
                    "its stage falls below land (1 m2 cell over a water table 1 m deep: depth -0.095 m after 0.1 d) "
                    "(P7, P3)" + ("; check 10 below measures it" if ran else ""))
            ntok = ncid(grid) + 3 + 2
            wrong = [r for r in rows if len(r) != ntok]
            if wrong:
                say("FAIL", f"exchange rows have {ntok} values (OLF cellid {ncid(grid)} + GWF cellid 3 + bedleak + "
                            f"cfact): '{' '.join(wrong[0])}' has {len(wrong[0])}; MF6 ignores the extra value and "
                            "shifts bedleak/cfact without an error (P16)")
            seen, cbad2, dz = set(), [], []
            gtop = _gwf_top(ws, gwf)
            for r in rows:
                if len(r) != ntok:
                    continue
                node, k = cell_index(r, grid)
                cf = float(r[-1])
                if node in seen:
                    say("FAIL", f"each OLF cell has one exchange: cell {node + 1} listed twice")
                seen.add(node)
                if not fixed and abs(cf - grid["area"][node]) > 0.01 * grid["area"][node]:
                    cbad2.append((node + 1, cf, grid["area"][node]))
                if gtop is not None:
                    kk, ii, jj = (int(v) - 1 for v in r[k:k + 3])
                    dz.append(abs(gtop[ii, jj] - grid["bottom"][node]))
            if cbad2:
                say("FAIL", f"exchange CFACT = OLF cell area (m2): {len(cbad2)} rows differ, e.g. cell {cbad2[0][0]} "
                            f"cfact {cbad2[0][1]:g} vs area {cbad2[0][2]:g}; for OLF cfact is an AREA (the exchange "
                            "scales with it: cfact 0.5 on 1 m2 halves it) (P5)")
            elif not fixed:
                say("PASS", f"exchange CFACT = OLF cell area in all {len(rows)} rows")
            if dz and max(dz) > 0.01:
                say("WARN", f"GWF top differs from OLF land surface by up to {max(dz):.3g} m: the exchange ignores the "
                            "GWF top (same 5.10 m3/d with the top 2 m below land) (P6)")
    # 7 OC
    ocf = pk.get("OC6", [None])[0]
    oct_ = (ws / ocf).read_text(errors="replace").upper() if ocf else ""
    need = [w for w in ("STAGE FILEOUT", "BUDGET FILEOUT", "SAVE STAGE", "SAVE BUDGET", "PRINT BUDGET") if w not in oct_]
    if need:
        # output requests, not physics: the run checks that need a missing output say SKIP below
        say("INFO", f"OC saves STAGE and BUDGET and prints BUDGET: missing {', '.join(need)} (P14, P15: depth, "
                    "balance and exchange checks need them; without PRINT BUDGET MF6 lists only the last step of "
                    "each period)")
    else:
        say("PASS", "OC saves STAGE and BUDGET and prints BUDGET")
    # 8 row layout
    if grid["kind"] == "DIS2D":
        badl = _row_layout(disf, grid["ncol"], grid["nrow"])
        if badl:
            say("FAIL", f"DIS2D INTERNAL arrays start every grid row on a new line: {', '.join(badl)} do not "
                        "(MF6 reads one row per READ: 'end-of-file during read' or shifted values, P12)")
        else:
            say("PASS", "DIS2D INTERNAL arrays start every grid row on a new line")
    if pk.get("EVP6"):
        say("WARN", "EVP present: on a dried cell EVP keeps ~3.4e-6 m3/d per 2 m2 with no storage behind it (step budget "
                    "-200 %, cumulative -0.39 % after 10 dry days); compare the EVP total with the ponded volume (P22)")
    return st


def _row_layout(path: Path, ncol: int, nrow: int) -> list:
    bad = []
    rows = T.read_blocks(path).get("GRIDDATA", [])
    i = 0
    while i < len(rows):
        name = rows[i][0].upper()
        if name in ("BOTTOM", "IDOMAIN") and i + 1 < len(rows) and rows[i + 1][0].upper() == "INTERNAL":
            j, ok = i + 2, True
            for _ in range(nrow):
                cnt = 0
                while cnt < ncol and j < len(rows):
                    cnt += len(rows[j])
                    j += 1
                if cnt != ncol:
                    ok = False
                    break
            if not ok:
                bad.append(name)
            i = j
            continue
        i += 1
    return bad


def _gwf_top(ws: Path, gwf: str):
    try:
        b = T.read_blocks(ws / f"{gwf}.nam")
        disf = next(r[1] for r in b["PACKAGES"] if r[0].upper() == "DIS6")
        d = {r[0].upper(): int(r[1]) for r in T.read_blocks(ws / disf)["DIMENSIONS"]}
        top = T.read_arrays(ws / disf, {"TOP": d["NROW"] * d["NCOL"]}).get("TOP")
        if top is None:
            import flopy
            top = np.asarray(flopy.mf6.utils.MfGrdFile(str(ws / f"{disf}.grb"), verbose=False).top)
        return np.asarray(top).reshape(d["NROW"], d["NCOL"])
    except Exception:  # noqa: BLE001
        return None


# ============================================================================ run checks
def _exchange_from_heads(ws: Path, olf: str, gwf: str, grid: dict, st: dict) -> None:
    """Last-step exchange recomputed from the OLF stage and GWF head files with the MF6 formula
    q = bedleak * cfact * s(max(h_s, h_g) - land) * (h_g - h_s) vs the rate in the OLF list file."""
    try:
        import flopy
        ef = ws / st["exch_file"]
        fixed = "FIXED_CONDUCTANCE" in options(ef)
        hs = T.olf_stage(ws, name=olf)
        hobj = flopy.utils.HeadFile(str(ws / f"{gwf}.hds"))
        hg3 = hobj.get_data()
        q = 0.0
        for r in T.read_blocks(ef).get("EXCHANGEDATA", []):
            node, k = cell_index(r, grid)
            kk, ii, jj = (int(v) - 1 for v in r[k:k + 3])
            bl, cf = float(r[k + 3]), float(r[k + 4])
            h_s, h_g = hs[node], hg3[kk, ii, jj]
            du = max(h_s, h_g) - grid["bottom"][node]
            s = 1.0 if fixed or du >= 1e-6 else (0.0 if du <= 0 else (du / 1e-6) ** 2 * (3 - 2 * du / 1e-6))
            q += bl * cf * s * (h_g - h_s)
        mf = T.olf_exchange(ws, name=olf)
        # tolerance: 1e-3 of the exchange, but at least 1e-6 of the largest gross flow of either model (a
        # near-zero exchange over dry cells, e.g. 1e-8 m3/s, is noise; the smoothing of nearly dry cells differs)
        scale = _flow_scale(ws, [olf, gwf])
        tol = max(1e-3 * abs(mf), 1e-6 * scale)
        say("PASS" if abs(q - mf) <= tol else "FAIL",
            f"exchange recomputed from the stage and head files (last step) {q:.6g} == MF6 list rate {mf:.6g} "
            f"{st.get('ulab', 'm3/d')} (|diff| {abs(q - mf):.2g}, tol {tol:.2g} = max(1e-3 x rate, 1e-6 x largest "
            f"gross flow {scale:.4g}); + = exfiltration)")
    except Exception as e:  # noqa: BLE001
        say("SKIP", f"exchange not recomputed from heads: {e}")


def _unit_label(ws: Path, olf: str) -> str:
    """'m3/s' etc. from the model's LENGTH_UNITS / TIME_UNITS (labels only: MF6 converts nothing)."""
    lu = {"METERS": "m", "FEET": "ft", "CENTIMETERS": "cm"}.get(U.length_units(ws, olf), "L")
    tu = {"SECONDS": "s", "MINUTES": "min", "HOURS": "h", "DAYS": "d", "YEARS": "yr"}.get(U.time_units(ws), "T")
    return f"{lu}3/{tu}"


def _flow_scale(ws: Path, names) -> float:
    """Largest gross inflow RATE (sum of the IN column) over every printed budget table of these models."""
    big = 0.0
    for n in names:
        if not n or not (ws / f"{n}.lst").exists():
            continue
        for tb in T.list_budgets(ws / f"{n}.lst"):
            big = max(big, sum(abs(v[1]) for v in tb["in"].values()))
    return big


def _is_exchange(k: str) -> bool:
    return k.upper().startswith("OLF-GWF") and not k.upper().endswith("-CHD")


def _is_sto(k: str) -> bool:
    return k.upper().startswith("STO")


def run_checks(ws: Path, a, olf: str, gwf: str | None, grid: dict, pk: dict, st: dict) -> None:
    tabs = T.list_budgets(ws / f"{olf}.lst")
    if not tabs:
        say("SKIP", f"OLF budget tables in {olf}.lst: none found (OC PRINT BUDGET), run checks not made")
        return
    worst = max(tabs, key=lambda t: abs(t["pct"]))
    say("PASS" if abs(worst["pct"]) <= a.tol else "FAIL",
        f"OLF VOLUME BUDGET |%diff| <= {a.tol:g}: max {worst['pct']:.4g} % over {len(tabs)} tables")
    gc = None
    if gwf:
        gt = T.list_budgets(ws / f"{gwf}.lst")
        if gt:
            w = max(gt, key=lambda t: abs(t["pct"]))
            say("PASS" if abs(w["pct"]) <= a.tol else "FAIL", f"GWF VOLUME BUDGET |%diff| <= {a.tol:g}: max {w['pct']:.4g} %")
            gc = T.cumulative(ws / f"{gwf}.lst")
    # 10 negative depth
    try:
        times, dep = T.depth(ws, olf, grid["bottom"])
    except Exception as e:  # noqa: BLE001
        say("SKIP", f"OLF stage file not readable ({e}): depth, balance and analytical checks not made "
                    "(OC STAGE FILEOUT + SAVE STAGE ALL)")
        return
    cum = T.cumulative(ws / f"{olf}.lst")
    area = grid["area"]
    gross_in = sum(max(v, 0.0) for k, v in cum.items() if not _is_sto(k))
    if dep.min() < -1e-4:
        vneg = float(-np.min(np.sum(area[None, :] * np.minimum(dep, 0.0), axis=1)))
        frac = vneg / gross_in if gross_in > 0 else np.inf
        say("FAIL" if frac > 1e-3 else "WARN",
            f"no negative depth (stage >= land - 1e-4 m): min {dep.min():.4g} m; negative volume {vneg:.4g} "
            f"{st.get('ulab', 'm3').split('/')[0]} = {100 * frac:.3g} % of the gross inflow {gross_in:.4g}: storage "
            "below land is water from nothing (P3; FIXED_CONDUCTANCE keeps draining dry cells, P7)")
    else:
        say("PASS", f"no negative depth: min {dep.min():.3g} m over {len(times)} saved times")
    # 11 surface-water balance from the stage file
    strt = st["strt"] if st["strt"] is not None else grid["bottom"]
    dv = float(np.sum(area * (dep[-1] - (strt - grid["bottom"]))))
    net = sum(v for k, v in cum.items() if not _is_sto(k))
    gross = sum(max(v, 0.0) for k, v in cum.items() if not _is_sto(k)) or 1.0
    res = 100.0 * (net - dv) / gross
    say("PASS" if abs(res) <= a.bal_tol else "FAIL",
        f"surface-water balance: rain + inflow - outflow - exchange {net:.6g} == volume change from stage {dv:.6g} m3 "
        f"({res:.2g} % of gross inflow {gross:.6g}, tol {a.bal_tol:g} %)")
    # 12 coupled
    if gwf and st.get("exch_file") and gc is not None:
        eo = sum(v for k, v in cum.items() if _is_exchange(k))
        eg = sum(v for k, v in gc.items() if _is_exchange(k))
        if not any(_is_exchange(k) for k in cum) or not any(_is_exchange(k) for k in gc):
            say("FAIL", "exchange rows OLF-GWF_* in both list files (P15)")
        else:
            scale = max(abs(eo), abs(eg), 1e-9)
            say("PASS" if abs(eo + eg) <= 1e-4 * scale + 1e-6 else "FAIL",
                f"exchange OLF == -GWF: net into OLF {eo:.6g} m3, into GWF {eg:.6g} m3 (+ into OLF = exfiltration)")
            bnd_o = sum(v for k, v in cum.items() if not _is_sto(k) and not _is_exchange(k))
            bnd_g = sum(v for k, v in gc.items() if not _is_sto(k) and not _is_exchange(k))   # incl. OLF-GWF_1-CHD (P19)
            ds = -sum(v for k, v in cum.items() if _is_sto(k)) - sum(v for k, v in gc.items() if _is_sto(k))
            g2 = sum(max(v, 0) for d in (cum, gc) for k, v in d.items() if not _is_sto(k) and not _is_exchange(k)) or 1.0
            r2 = 100 * (bnd_o + bnd_g - ds) / g2
            say("PASS" if abs(r2) <= a.bal_tol else "FAIL",
                f"total water balance: OLF boundaries {bnd_o:.6g} + GWF boundaries {bnd_g:.6g} (incl. FLOW-JA-FACE-CHD) "
                f"== dS_olf + dS_gwf {ds:.6g} m3 ({r2:.2g} %, tol {a.bal_tol:g} %)")
            _exchange_from_heads(ws, olf, gwf, grid, st)
            chdx = sum(v for k, v in gc.items() if k.upper().endswith("-CHD"))
            if abs(chdx) > 1e-9:
                print(f"  NOTE: {chdx:.6g} m3 of the exchange is at GWF constant-head cells (FLOW-JA-FACE-CHD row, P19)")
    # 13-15 analytical
    if a.plane:
        rain, s0, n = a.plane
        q_end = T.olf_outflow(ws, name=olf)
        tot = rain * float(np.sum(area))
        err = abs(q_end - tot) / tot
        say("PASS" if err <= 0.005 else "FAIL", f"plane: final outflow {q_end:.6g} == RAIN*area {tot:.6g} m3/d "
                                                f"({100 * err:.2g} %, tol 0.5 %)")
        if grid["kind"] == "DIS2D" and grid["nrow"] == 1:
            xf = grid["xc"] + grid["delr"] / 2            # upstream depth weighting: compare at the downstream face
            hk = T.kw_steady_depth(xf, rain, n, s0, st["tc"])
            rel = np.abs(dep[-1] - hk) / hk
            j = int(np.argmax(rel))
            say("PASS" if rel.max() <= a.kw_tol else "FAIL",
                f"plane: depth vs steady kinematic wave at the downstream face, all cells: max {100 * rel.max():.3g} % "
                f"(cell {j + 1}), mean {100 * rel.mean():.3g} % (tol {100 * a.kw_tol:g} %) (P17)")
    if a.rising:
        rain, s0, n = a.rising
        t, q = T.olf_outflow(ws, time="all", name=olf)
        if grid["kind"] != "DIS2D":
            say("SKIP", "rising: needs a DIS2D strip (L from DELR, W from DELC): not compared")
        else:
            L, W = float(np.sum(grid["delr"])), float(np.sum(grid["delc"]))
            qeq = rain * L * W
            te = T.kw_equilibrium_time(L, rain, n, s0, st["tc"])
            t50 = 0.5 ** 0.6 * te
            if q.max() < 0.5 * qeq:
                say("FAIL", f"rising: outflow never reached 50 % of RAIN*L*W = {qeq:.4g} m3/d (KW t50 {t50 * 1440:.4g} min)")
            else:
                ts = float(np.interp(0.5 * qeq, q, t))
                err = abs(ts - t50) / t50
                say("PASS" if err <= a.rise_tol else "FAIL",
                    f"rising: t(Q = 50 % of equilibrium) {ts * 1440:.4g} min vs kinematic wave {t50 * 1440:.4g} min "
                    f"({100 * err:.2g} %, tol {100 * a.rise_tol:g} %); KW t_e {te * 1440:.4g} min")
    if a.depression is not None:
        vdep = T.depression_volume(grid["bottom"], area, a.depression)
        vend = float(np.sum(area * np.clip(dep[-1], 0, None)))
        err = abs(vend - vdep) / max(vdep, 1e-12)
        say("PASS" if err <= a.dep_tol else "FAIL",
            f"depression: final ponded volume {vend:.6g} == volume below spill {a.depression:g}: {vdep:.6g} m3 "
            f"({100 * err:.2g} %, tol {100 * a.dep_tol:g} %)")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("ws", type=Path)
    ap.add_argument("--olf", default=None)
    ap.add_argument("--gwf", default=None)
    ap.add_argument("--tol", type=float, default=1.0, help="MF6 budget %% discrepancy tolerance")
    ap.add_argument("--bal-tol", type=float, default=0.1, help="independent water-balance tolerance in %% of inflow")
    ap.add_argument("--parse-only", action="store_true", help="release MF6 build: static checks only")
    ap.add_argument("--plane", nargs=3, type=float, metavar=("RAIN", "S0", "N"))
    ap.add_argument("--rising", nargs=3, type=float, metavar=("RAIN", "S0", "N"))
    ap.add_argument("--depression", type=float, metavar="ZSPILL")
    ap.add_argument("--kw-tol", type=float, default=0.02)
    ap.add_argument("--rise-tol", type=float, default=0.02)
    ap.add_argument("--dep-tol", type=float, default=0.01)
    a = ap.parse_args()
    ws = a.ws
    if not (ws / "mfsim.nam").exists():
        say("FAIL", f"{ws}/mfsim.nam exists")
        return 1
    models, exch, tdis = sim_models(ws)
    olfs = [m for m, t in models.items() if t == "OLF6"]
    olf = a.olf or (olfs[0] if olfs else None)
    if olf is None:
        say("FAIL", "mfsim.nam lists an OLF6 model")
        return 1
    gwf = a.gwf or next((r[3] for r in exch if r[0].upper() == "OLF6-GWF6" and r[2].upper() == olf.upper()), None)
    print(f"check_olf {ws}  (OLF model {olf}" + (f", GWF {gwf}" if gwf else "") + ")  EXPERIMENTAL")

    lst = ws / "mfsim.lst"
    ran = T.normal_termination(ws)
    if ran:
        say("PASS", "OLF ran: Normal termination")
    elif T.develop_gate(ws):
        if T.gate_only(ws):
            say("PASS", "static input parsed by MF6 (only the develop-mode gate stopped the run)")
        else:
            say("FAIL", "static input parsed by MF6: mfsim.lst has input errors besides the develop-mode gate")
        if not a.parse_only:
            say("FAIL", "OLF ran (develop build needed): this MF6 is a release build and refuses OLF "
                        "('OLF is still under development', P13); use the nightly or --parse-only")
    elif lst.exists() and "ERROR REPORT" in lst.read_text(errors="replace"):
        err = re.search(r"ERROR REPORT:\s*\n\s*1\.\s+(.*?)(?:\n\s*\n|$)", lst.read_text(errors="replace"), re.S)
        first = " ".join(err.group(1).split())[:180] if err else "see mfsim.lst"
        say("FAIL", f"OLF ran: {first}" + (" (convergence: ATS / smaller steps, P18, P20)" if "convergence" in first else ""))
    elif lst.exists():
        say("FAIL", "OLF ran: no Normal termination and no ERROR REPORT: MF6 crashed (e.g. 'forrtl: error (72): "
                    "floating overflow' at a dry/wet exchange: ATS, P18)")
    else:
        say("FAIL", "OLF ran: mfsim.lst missing (MF6 not run)")

    pk = nam_packages(ws, olf)
    try:
        grid = T.read_grid(ws, olf)
    except Exception as e:  # noqa: BLE001
        say("FAIL", f"OLF grid readable: {e}")
        return 1
    st = static_checks(ws, olf, gwf, grid, pk, tdis, ran)
    if ran:
        run_checks(ws, a, olf, gwf, grid, pk, st)
    else:
        say("SKIP", "run checks 9-15: no OLF results" + (" (--parse-only)" if a.parse_only else ""))
    print(f"check_olf: {RES['PASS']} PASS, {RES['FAIL']} FAIL, {RES['WARN']} WARN, {RES['INFO']} INFO, "
          f"{RES['SKIP']} SKIP")
    return 1 if RES["FAIL"] else 0


if __name__ == "__main__":
    sys.exit(main())

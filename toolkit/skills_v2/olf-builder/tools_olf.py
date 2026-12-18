"""EXPERIMENTAL helpers for the MODFLOW 6 OLF (overland flow) model: text input writers, output
readers, kinematic-wave solutions and the develop-mode gate test.

flopy 3.11 has no OLF classes, so OLF input is written as text here. Spec: the MF6 6.8.1 definition
files (dfns/olf-*.dfn, exg-olfgwf.dfn) and source (src/Model/SurfaceWaterFlow/*.f90,
src/Model/OverlandFlow/olf.f90, src/Exchange/exg-swfgwf.f90); OLF is not in mf6io.pdf.

STATUS (2026-10-01): writers and readers VERIFIED by runs on the MF6 nightly 6.9.0.dev0+67116fb
($MF6_DEVELOP, scripts/get_mf6_develop.sh): every template mode, readers checked
against flopy HeadFile / CellBudgetFile and the list-file tables. The release MF6 6.8.1 (repo
.bin/mf6) REFUSES OLF ("OLF is still under development", exit 2) after parsing the static input.

Units: meters and DAYS. Manning n stays in s/m^(1/3); DFW TIME_CONVERSION 86400 converts it for
DFW only: ZDG and CDB ignore it (zdg_rough, cdb_width; details.md P1).

Readers (mf6_read style: ws_or_file, time=None = last saved record, a number = nearest saved time,
"all" = (times, values); cell = 1-based node (the old default), or cell0= in the WRITERS' 0-based convention
(int on DISV2D, (row, col) on DIS2D) or cell1= (1-based); v2.7: the cell read and its centroid are printed):
  olf_stage(ws, time, cell)      -> stage (elevation, m)
  olf_depth(ws, time, cell)      -> depth = stage - land surface (m); may be slightly < 0 (P3)
  olf_outflow(ws, time, package) -> outflow through ZDG + CDB + CHD (or one package), POSITIVE out (m3/d)
  olf_exchange(ws, time, into)   -> OLF-GWF exchange from the OLF list file; into="olf": + = exfiltration
                                    (aquifer -> surface), into="aquifer": + = infiltration (m3/d)
  olf_volumes(ws)                -> cumulative volumes of the last list-file table, {key: in - out} (m3)
  list_budgets / cumulative / budget_series / depth / read_stage: lower-level forms
"""

from __future__ import annotations

import re
import struct
from pathlib import Path

import numpy as np

GATE_TEXT = "OLF is still under development"          # mfsim.lst message of a release build
TIME_CONVERSION = {"SECONDS": 1.0, "MINUTES": 60.0, "HOURS": 3600.0, "DAYS": 86400.0, "YEARS": 31557600.0}
LENGTH_CONVERSION = {"METERS": 1.0, "FEET": 3.28081, "CENTIMETERS": 100.0}
G_SI = 9.80665                                         # DGRAVITY in MF6 ConstantsModule (m/s2)


# ================================================================================ text writers
def _fmt(v) -> str:
    return f"{v:.10g}" if isinstance(v, (float, np.floating)) else str(v)


def block(name: str, lines=(), header: str = "") -> str:
    body = "".join(f"  {l}\n" for l in lines)
    return f"BEGIN {name}{(' ' + header) if header else ''}\n{body}END {name}\n\n"


def array_lines(name: str, values, ncol: int | None = None) -> list[str]:
    """READARRAY text: CONSTANT for a uniform array, else INTERNAL, row-major (row 1 west->east,
    then row 2 ...). PITFALL P12: MF6 reads a 2D array ONE GRID ROW PER READ, so every grid row must
    start on a new line: pass ncol for DIS2D arrays (rows wrapped at 10 values per line)."""
    a = np.atleast_1d(np.asarray(values, dtype=float)).ravel()
    if a.size and np.all(a == a[0]):
        return [name, f"  CONSTANT {_fmt(float(a[0]))}"]
    out = [name, "  INTERNAL"]
    step = ncol or a.size
    for r in range(0, a.size, step):
        row = a[r:r + step]
        for i in range(0, row.size, 10):
            out.append("    " + " ".join(_fmt(float(v)) for v in row[i:i + 10]))
    return out


def int_array_lines(name: str, values, ncol: int | None = None) -> list[str]:
    a = np.atleast_1d(np.asarray(values, dtype=int)).ravel()
    if a.size and np.all(a == a[0]):
        return [name, f"  CONSTANT {int(a[0])}"]
    out = [name, "  INTERNAL"]
    step = ncol or a.size
    for r in range(0, a.size, step):
        row = a[r:r + step]
        for i in range(0, row.size, 20):
            out.append("    " + " ".join(str(int(v)) for v in row[i:i + 20]))
    return out


def write(ws: Path, fname: str, text: str) -> Path:
    p = Path(ws) / fname
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)
    return p


def write_mfsim(ws, models, exchanges=(), solutions=(("IMS6", "sim.ims", None),), tdis="sim.tdis"):
    """models: [(mtype, namfile, name)]; exchanges: [(etype, file, model1, model2)] with the OLF model
    FIRST in OLF6-GWF6; solutions: [(stype, file, [model names] or None = all)]. All models coupled
    by an OLF6-GWF6 exchange must be in one solution (numerical exchange)."""
    mrows = [f"{t} {f} {n}" for t, f, n in models]
    srows = [f"{s} {f} {' '.join(ms or [n for _, _, n in models])}" for s, f, ms in solutions]
    text = (block("OPTIONS") + block("TIMING", [f"TDIS6 {tdis}"]) + block("MODELS", mrows)
            + block("EXCHANGES", [f"{t} {f} {a} {b}" for t, f, a, b in exchanges])
            + block("SOLUTIONGROUP", srows, header="1"))
    return write(ws, "mfsim.nam", text)


def write_tdis(ws, perioddata, time_units="DAYS", fname="sim.tdis", ats=None):
    """perioddata: [(perlen, nstp, tsmult)] in model time units. ats: (dt0, dtmin, dtmax, dtadj, dtfailadj)
    applied to every period (writes sim.ats; the step is cut by dtfailadj and retried after a convergence
    failure: the remedy for the stiff wet/dry exchange, details.md P18)."""
    opts = [f"TIME_UNITS {time_units}"] + (["ATS6 FILEIN sim.ats"] if ats else [])
    if ats:
        rows = [f"{k + 1} " + " ".join(_fmt(float(v)) for v in ats) for k in range(len(perioddata))]
        write(ws, "sim.ats", block("DIMENSIONS", [f"MAXATS {len(perioddata)}"]) + block("PERIODDATA", rows))
    return write(ws, fname, block("OPTIONS", opts)
                 + block("DIMENSIONS", [f"NPER {len(perioddata)}"])
                 + block("PERIODDATA", [" ".join(_fmt(v) for v in p) for p in perioddata]))


def write_ims(ws, fname="sim.ims", outer_dvclose=1e-7, outer_maximum=200, inner_maximum=1000,
              inner_dvclose=1e-9, inner_rclose=1e-9, complexity="MODERATE"):
    """PITFALL P20: inner_maximum 1000 (300 fails to drain a flat pond: DFW conductance ~ 1/sqrt(grad) explodes
    on a flat water surface). COMPLEX and ILUT levels 7 were worse (details.md P20)."""
    return write(ws, fname, block("OPTIONS", ["PRINT_OPTION SUMMARY", f"COMPLEXITY {complexity}"])
                 + block("NONLINEAR", [f"OUTER_DVCLOSE {outer_dvclose}", f"OUTER_MAXIMUM {outer_maximum}"])
                 + block("LINEAR", [f"INNER_MAXIMUM {inner_maximum}", f"INNER_DVCLOSE {inner_dvclose}",
                                    f"INNER_RCLOSE {inner_rclose}", "LINEAR_ACCELERATION BICGSTAB"]))


def write_olf_nam(ws, name, packages, save_flows=True, newton=False):
    """packages: [(ftype, fname, pname)], e.g. ("DIS2D6", "olf.dis2d", "dis")."""
    opts = (["SAVE_FLOWS"] if save_flows else []) + (["NEWTON"] if newton else [])
    return write(ws, f"{name}.nam", block("OPTIONS", opts)
                 + block("PACKAGES", [f"{t} {f} {p}" for t, f, p in packages]))


def write_dis2d(ws, fname, nrow, ncol, delr, delc, bottom, idomain=None, length_units="METERS"):
    """bottom = LAND-SURFACE elevation (there is no TOP; details.md P11), shape (nrow, ncol)."""
    g = (array_lines("DELR", np.broadcast_to(delr, (ncol,))) + array_lines("DELC", np.broadcast_to(delc, (nrow,)))
         + array_lines("BOTTOM", np.broadcast_to(bottom, (nrow, ncol)), ncol))
    if idomain is not None:
        g += int_array_lines("IDOMAIN", np.broadcast_to(idomain, (nrow, ncol)), ncol)
    return write(ws, fname, block("OPTIONS", [f"LENGTH_UNITS {length_units}"])
                 + block("DIMENSIONS", [f"NROW {nrow}", f"NCOL {ncol}"]) + block("GRIDDATA", g))


def write_disv2d(ws, fname, vertices, cell2d, bottom, idomain=None, length_units="METERS"):
    """vertices: [(xv, yv)]; cell2d: [(xc, yc, [iv0, iv1, ...])] with 0-based vertex ids listed
    CLOCKWISE (written 1-based). bottom = land surface, one value per cell."""
    g = array_lines("BOTTOM", bottom)
    if idomain is not None:
        g += int_array_lines("IDOMAIN", idomain)
    vrows = [f"{i + 1} {_fmt(float(x))} {_fmt(float(y))}" for i, (x, y) in enumerate(vertices)]
    crows = [f"{i + 1} {_fmt(float(xc))} {_fmt(float(yc))} {len(iv)} " + " ".join(str(v + 1) for v in iv)
             for i, (xc, yc, iv) in enumerate(cell2d)]
    return write(ws, fname, block("OPTIONS", [f"LENGTH_UNITS {length_units}"])
                 + block("DIMENSIONS", [f"NODES {len(cell2d)}", f"NVERT {len(vertices)}"])
                 + block("GRIDDATA", g) + block("VERTICES", vrows) + block("CELL2D", crows))


def write_dfw(ws, fname, manningsn, time_conversion=86400.0, length_conversion=None, central=False, ncol=None):
    """manningsn in s/m^(1/3) (SI). time_conversion: 86400 for DAYS (None = omit = seconds). It converts the
    DFW (cell-to-cell) flow only; ZDG/CDB need zdg_rough / cdb_width (P1)."""
    opts = ["SAVE_FLOWS"]
    if time_conversion is not None:
        opts.append(f"TIME_CONVERSION {_fmt(float(time_conversion))}")
    if length_conversion is not None:
        opts.append(f"LENGTH_CONVERSION {_fmt(float(length_conversion))}")
    if central:
        opts.append("CENTRAL_IN_SPACE")
    return write(ws, fname, block("OPTIONS", opts) + block("GRIDDATA", array_lines("MANNINGSN", manningsn, ncol)))


def write_ic(ws, fname, strt, ncol=None):
    """strt is a STAGE (elevation), not a depth: dry start = land surface (details.md P2).
    ncol: grid columns of a DIS2D model (one grid row per line group, P12)."""
    return write(ws, fname, block("GRIDDATA", array_lines("STRT", strt, ncol)))


def write_sto(ws, fname, transient=(True,)):
    """One flag per stress period that starts a new regime (index 0 = period 1)."""
    text = block("OPTIONS", ["SAVE_FLOWS"])
    last = None
    for k, tr in enumerate(transient):
        if tr != last:
            text += block("PERIOD", ["TRANSIENT" if tr else "STEADY-STATE"], header=str(k + 1))
            last = tr
    return write(ws, fname, text)


def cellid_text(cellid) -> str:
    """DIS2D: (row, col) 0-based -> 'row col' 1-based; DISV2D: int 0-based -> 'icell2d'."""
    if isinstance(cellid, (tuple, list)):
        return " ".join(str(int(c) + 1) for c in cellid)
    return str(int(cellid) + 1)


def write_list_package(ws, fname, periods, options=("SAVE_FLOWS", "PRINT_FLOWS")):
    """Stress package (PCP6 cellid rate / EVP6 cellid rate / FLW6 cellid q / CHD6 cellid stage /
    ZDG6 cellid idcxs width slope rough / CDB6 cellid idcxs width). periods: {kper0: [(cellid, v1, ...)]};
    a period with [] switches the package off. cellid: (row, col) 0-based on DIS2D, int on DISV2D (P11;
    a 3-integer DIS2D cellid runs silently with the 3rd integer as the rate)."""
    nmax = max([len(r) for r in periods.values()] + [1])
    text = block("OPTIONS", list(options)) + block("DIMENSIONS", [f"MAXBOUND {nmax}"])
    for k in sorted(periods):
        rows = [cellid_text(r[0]) + " " + " ".join(_fmt(v) for v in r[1:]) for r in periods[k]]
        text += block("PERIOD", rows, header=str(k + 1))
    return write(ws, fname, text)


def write_oc(ws, fname, name, print_budget="ALL"):
    return write(ws, fname, block("OPTIONS", [f"BUDGET FILEOUT {name}.bud", f"STAGE FILEOUT {name}.stg"])
                 + block("PERIOD", ["SAVE STAGE ALL", "SAVE BUDGET ALL", f"PRINT BUDGET {print_budget}"], header="1"))


def write_olfgwf(ws, fname, rows, fixed_conductance=False):
    """rows: [(olf_cellid, gwf_cellid (k, i, j) 0-based, bedleak 1/d, cfact)].
    cfact = intersection AREA of the OLF and GWF cells (m2) unless FIXED_CONDUCTANCE (P5)."""
    opts = ["PRINT_INPUT", "PRINT_FLOWS"] + (["FIXED_CONDUCTANCE"] if fixed_conductance else [])
    data = [f"{cellid_text(a)} {cellid_text(b)} {_fmt(bl)} {_fmt(cf)}" for a, b, bl, cf in rows]
    return write(ws, fname, block("OPTIONS", opts) + block("DIMENSIONS", [f"NEXG {len(rows)}"])
                 + block("EXCHANGEDATA", data))


# ================================================================================ gate / run
def develop_gate(ws) -> bool:
    """True if mfsim.lst shows that a RELEASE MF6 build refused the OLF model (details.md P13)."""
    p = Path(ws) / "mfsim.lst"
    return p.exists() and GATE_TEXT in p.read_text(errors="replace")


def gate_only(ws) -> bool:
    """True if the develop-mode gate is the ONLY error: the static input parsed (P13)."""
    p = Path(ws) / "mfsim.lst"
    if not p.exists():
        return False
    txt = p.read_text(errors="replace")
    m = re.search(r"ERROR REPORT:(.*)", txt, re.S)
    if not m or GATE_TEXT not in m.group(1):
        return False
    errs = re.findall(r"^\s*\d+\.\s+(.*)$", m.group(1), re.M)
    return len(errs) == 1 and GATE_TEXT in errs[0]


def normal_termination(ws) -> bool:
    p = Path(ws) / "mfsim.lst"
    return p.exists() and "Normal termination" in p.read_text(errors="replace")


# ================================================================================ readers (verified on nightly output)
def read_stage(path):
    """Read an MF6 double-precision dependent-variable file (OLF STAGE FILEOUT).
    Returns (times, list of 1D arrays). Record header: kstp kper pertim totim text(16) n1 n2 ilay."""
    data = Path(path).read_bytes()
    pos, times, arrs = 0, [], []
    hdr = struct.Struct("<ii dd 16s iii")
    while pos + hdr.size <= len(data):
        kstp, kper, pertim, totim, text, n1, n2, ilay = hdr.unpack_from(data, pos)
        pos += hdr.size
        n = n1 * n2
        a = np.frombuffer(data, dtype="<f8", count=n, offset=pos).copy()
        pos += 8 * n
        if times and abs(totim - times[-1]) < 1e-15 * max(1.0, abs(totim)):
            arrs[-1] = np.concatenate([arrs[-1], a])          # further "layers" of the same time
        else:
            times.append(totim)
            arrs.append(a)
    return np.array(times), arrs


def depth(ws, name="olf", bottom=None):
    """Water depth stage - land surface for every saved time: (times, 2D array [ntime, ncell])."""
    t, s = read_stage(_stage_path(Path(ws), name))       # the OC STAGE FILEOUT name (default <name>.stg)
    if bottom is None:
        bottom = read_grid(ws, name)["bottom"]
    return t, np.array(s) - np.ravel(bottom)[None, :]


def budget_series(ws, name="olf", text="ZDG"):
    """Sum over all entries of budget term `text` per saved time (MF6 sign: + into the model).
    Returns (times, rates). Uses flopy CellBudgetFile. Terms: STORAGE, FLOW-JA-FACE, PCP, EVP, FLW,
    CHD, ZDG, CDB (exchange flows are NOT in the budget file: use list_budget, details.md P15)."""
    import flopy
    cbc = flopy.utils.CellBudgetFile(str(Path(ws) / f"{name}.bud"), precision="double")
    times = cbc.get_times()
    out = []
    for t in times:
        recs = cbc.get_data(text=text, totim=t)
        tot = 0.0
        for r in recs:
            tot += float(np.sum(r["q"])) if getattr(r, "dtype", None) is not None and r.dtype.names else float(np.sum(r))
        out.append(tot)
    return np.array(times), np.array(out)


_ROW = re.compile(r"^\s*([A-Z0-9_\-]+(?: [A-Z0-9_\-]+)*)\s*=\s*(-?[\d.]+(?:[EeDd][+-]?\d+)?)"
                  r"\s+([A-Z0-9_\-]+(?: [A-Z0-9_\-]+)*)\s*=\s*(-?[\d.]+(?:[EeDd][+-]?\d+)?)\s*(\S*)\s*$")


def _label(term: str, pkg: str) -> str:
    """Key of a budget row: the term (STO, PCP, ZDG, STO-SY, CHD ...), except the exchange rows, keyed by the
    exchange name: 'OLF-GWF_1' (FLOW-JA-FACE, the exchange flow itself) and 'OLF-GWF_1-CHD' (FLOW-JA-FACE-CHD:
    the part of it at constant-head cells, booked separately; details.md P15)."""
    if term == "FLOW-JA-FACE" and pkg:
        return pkg
    if term == "FLOW-JA-FACE-CHD" and pkg:
        return pkg + "-CHD"
    return term


def list_budgets(lst_path):
    """Every 'BUDGET FOR ENTIRE MODEL' table of a model list file (verified on OLF and GWF list files of
    MF6 6.9.0.dev0+67116fb): [{"kstp", "kper", "in": {key: (cum, rate)}, "out": {...}, "pct": float}].
    Keys: see _label; a repeated key (two packages of one type) becomes 'TERM:PNAME'."""
    txt = Path(lst_path).read_text(errors="replace")
    out = []
    for m in re.finditer(r"BUDGET FOR ENTIRE MODEL AT END OF TIME STEP\s+(\d+), STRESS PERIOD\s*(\d+)(.*?)"
                         r"PERCENT DISCREPANCY\s*=\s*(-?[\d.]+(?:[Ee][+-]?\d+)?)", txt, re.S):
        tab = {"kstp": int(m.group(1)), "kper": int(m.group(2)), "in": {}, "out": {}, "pct": float(m.group(4))}
        side = None
        for line in m.group(3).splitlines():
            st = line.strip()
            if st.startswith("IN:"):
                side = "in"
                continue
            if st.startswith("OUT:"):
                side = "out"
                continue
            r = _ROW.match(line)
            if side and r and not r.group(1).startswith(("TOTAL", "IN - OUT")):
                term, pkg = r.group(1).strip(), r.group(5)
                key = _label(term, pkg)
                if key in tab[side]:
                    key = f"{term}:{pkg}"
                tab[side][key] = (float(r.group(2).replace("D", "E")), float(r.group(4).replace("D", "E")))
        out.append(tab)
    return out


def cumulative(lst_path) -> dict:
    """Last budget table, as {label: cumulative IN - OUT} (positive = net into the model)."""
    tabs = list_budgets(lst_path)
    if not tabs:
        return {}
    t = tabs[-1]
    keys = set(t["in"]) | set(t["out"])
    return {k: t["in"].get(k, (0.0, 0.0))[0] - t["out"].get(k, (0.0, 0.0))[0] for k in keys}


def _ws_name(ws_or_file, name):
    p = Path(ws_or_file)
    if p.is_file():
        return p.parent, p.stem if name is None else name
    if name is None:
        b = read_blocks(p / "mfsim.nam")
        olfs = [r[2] if len(r) > 2 else Path(r[1]).stem for r in b.get("MODELS", []) if r[0].upper() == "OLF6"]
        name = olfs[0] if olfs else "olf"
    return p, name


def _pick_time(times, vals, time):
    if time is None:
        return vals[-1]
    if isinstance(time, str) and time == "all":
        return np.asarray(times), np.asarray(vals)
    return vals[int(np.argmin(np.abs(np.asarray(times) - float(time))))]


def _stage_path(ws, name):
    oc = next((r[1] for r in read_blocks(ws / f"{name}.nam").get("PACKAGES", []) if r[0].upper() == "OC6"), None)
    if oc:
        for r in read_blocks(ws / oc).get("OPTIONS", []):
            if r[0].upper() == "STAGE" and len(r) >= 3:
                return ws / r[2]
    return ws / f"{name}.stg"


def cell_node(ws, name, cell=None, cell0=None, cell1=None, what="read", quiet=False):
    """0-based node of the cell a reader is asked for, or None (all cells). v2.7 (step 2b HSW03: a 0-based index
    passed as the 1-based `cell` read the neighbouring triangle): give cell0= in the WRITERS' convention (0-based
    int on DISV2D, (row, col) 0-based on DIS2D) or cell1= (1-based node, as MF6 prints it); `cell` stays the 1-based
    node (the old default). The cell read and its centroid are printed, so a wrong cell shows."""
    given = [c for c in (cell, cell0, cell1) if c is not None]
    if not given:
        return None
    if len(given) > 1:
        raise ValueError("give one of cell (1-based node), cell0 (0-based, as the writers) or cell1 (1-based)")
    g = read_grid(ws, name)
    if cell0 is not None:
        if isinstance(cell0, (tuple, list)):
            if g["kind"] != "DIS2D" or len(cell0) != 2:
                raise ValueError(f"cell0={cell0!r}: a (row, col) pair is a DIS2D cellid; DISV2D takes an int")
            node = int(cell0[0]) * g["ncol"] + int(cell0[1])
        else:
            node = int(cell0)
        how = f"cell0={cell0!r} (0-based)"
    else:
        c = cell1 if cell1 is not None else cell
        node = int(c) - 1
        how = f"{'cell1' if cell1 is not None else 'cell'}={c} (1-based node)"
    n = g["bottom"].size
    if not 0 <= node < n:
        raise ValueError(f"{how}: node {node + 1} is outside 1..{n}")
    if not quiet:
        x, y = g["xcell"][node], g["ycell"][node]
        print(f"[{what}] {how} = node {node + 1} (1-based), centroid x = {x:.6g}, y = {y:.6g}, "
              f"land surface {g['bottom'][node]:.6g}")
    return node


def olf_stage(ws_or_file, time=None, cell=None, name=None, cell0=None, cell1=None):
    """Stage (elevation, m): all cells (1D, node order) or one cell (cell / cell1: 1-based node; cell0: 0-based, as
    the writers; the cell read and its centroid are printed); time see module doc."""
    ws, name = _ws_name(ws_or_file, name)
    node = cell_node(ws, name, cell, cell0, cell1, "olf_stage")
    t, s = read_stage(_stage_path(ws, name))
    s = np.array(s) if node is None else np.array(s)[:, node]
    return _pick_time(t, s, time)


def olf_depth(ws_or_file, time=None, cell=None, name=None, cell0=None, cell1=None):
    """Water depth = stage - land surface (DIS2D/DISV2D BOTTOM), m; cell as olf_stage. Slightly negative values
    (< 1e-6 m) are the smoothing zone; larger negative values are negative storage (details.md P3)."""
    ws, name = _ws_name(ws_or_file, name)
    node = cell_node(ws, name, cell, cell0, cell1, "olf_depth")
    bot = read_grid(ws, name)["bottom"]
    t, s = read_stage(_stage_path(ws, name))
    d = np.array(s) - bot[None, :]
    d = d if node is None else d[:, node]
    return _pick_time(t, d, time)


def olf_outflow(ws_or_file, time=None, package=None, name=None):
    """Outflow (m3/d, POSITIVE = leaving the surface) through ZDG + CDB + CHD, or one budget text
    ("ZDG", "CDB", "CHD"), from the OLF budget file."""
    ws, name = _ws_name(ws_or_file, name)
    ftypes = {r[0].upper() for r in read_blocks(ws / f"{name}.nam").get("PACKAGES", [])}
    texts = [package.upper()] if package else [t for t in ("ZDG", "CDB", "CHD") if t + "6" in ftypes]
    tt, tot = None, None
    for text in texts:
        t, q = budget_series(ws, name, text)
        tt, tot = (t, -q) if tot is None else (tt, tot - q)
    if tot is None:
        raise ValueError(f"{name}: no ZDG/CDB/CHD package")
    return _pick_time(tt, tot, time)


def olf_exchange(ws_or_file, time=None, into="olf", name=None, exchange="OLF-GWF_1"):
    """OLF-GWF exchange RATE (m3/d) from the OLF list-file budget tables (the budget files do not hold it,
    P15). into="olf": + = exfiltration (aquifer -> surface); into="aquifer": + = infiltration.
    Needs OC PRINT BUDGET ALL for a time series; time=None is the last printed step."""
    ws, name = _ws_name(ws_or_file, name)
    tabs = list_budgets(ws / f"{name}.lst")
    if not tabs:
        raise ValueError(f"{name}.lst has no budget tables (OC PRINT BUDGET)")
    sgn = 1.0 if into == "olf" else -1.0
    vals = [sgn * (tb["in"].get(exchange, (0, 0))[1] - tb["out"].get(exchange, (0, 0))[1]) for tb in tabs]
    if time is None:
        return vals[-1]
    times = budget_times(ws, name)
    if len(times) != len(vals):
        raise ValueError("budget tables are not printed at every saved time: use time=None")
    return _pick_time(times, vals, time)


def olf_volumes(ws_or_file, name=None):
    """Cumulative volumes (m3) of the last list-file budget table, {key: IN - OUT}: PCP, ZDG, CDB, EVP, FLW,
    CHD, STO (-dS), OLF-GWF_1 (+ = net exfiltration), OLF-GWF_1-CHD."""
    ws, name = _ws_name(ws_or_file, name)
    return cumulative(ws / f"{name}.lst")


def budget_times(ws, name="olf"):
    import flopy
    return np.array(flopy.utils.CellBudgetFile(str(Path(ws) / f"{name}.bud"), precision="double").get_times())


def read_grid(ws, name="olf") -> dict:
    """Grid of an OLF model from its DIS2D/DISV2D input: bottom (1D, land surface), area (1D),
    and for DIS2D nrow, ncol, delr, delc, x/y cell centers."""
    from_nam = read_blocks(Path(ws) / f"{name}.nam")
    pk = {r[0].upper(): r[1] for r in from_nam.get("PACKAGES", [])}
    if "DIS2D6" in pk:
        b = read_blocks(Path(ws) / pk["DIS2D6"])
        dims = {r[0].upper(): int(r[1]) for r in b["DIMENSIONS"]}
        nrow, ncol = dims["NROW"], dims["NCOL"]
        arr = read_arrays(Path(ws) / pk["DIS2D6"], {"DELR": ncol, "DELC": nrow, "BOTTOM": nrow * ncol,
                                                     "IDOMAIN": nrow * ncol})
        delr, delc = arr["DELR"], arr["DELC"]
        area = np.outer(delc, delr).ravel()
        xc = np.cumsum(delr) - delr / 2
        yc = np.cumsum(delc[::-1])[::-1] - delc / 2
        return dict(kind="DIS2D", nrow=nrow, ncol=ncol, delr=delr, delc=delc, bottom=arr["BOTTOM"], area=area,
                    xc=xc, yc=yc, idomain=arr.get("IDOMAIN"), xcell=np.tile(xc, nrow), ycell=np.repeat(yc, ncol))
    if "DISV2D6" in pk:
        f = Path(ws) / pk["DISV2D6"]
        b = read_blocks(f)
        dims = {r[0].upper(): int(r[1]) for r in b["DIMENSIONS"]}
        n = dims["NODES"]
        arr = read_arrays(f, {"BOTTOM": n, "IDOMAIN": n})
        verts = {int(r[0]): (float(r[1]), float(r[2])) for r in b["VERTICES"]}
        area, xcell, ycell = np.zeros(n), np.zeros(n), np.zeros(n)
        for i, r in enumerate(b["CELL2D"]):
            iv = [int(v) for v in r[4:4 + int(r[3])]]
            xy = np.array([verts[v] for v in iv])
            area[i] = 0.5 * abs(np.dot(xy[:, 0], np.roll(xy[:, 1], -1)) - np.dot(xy[:, 1], np.roll(xy[:, 0], -1)))
            xcell[i], ycell[i] = float(r[1]), float(r[2])
        return dict(kind="DISV2D", nodes=n, bottom=arr["BOTTOM"], area=area, idomain=arr.get("IDOMAIN"),
                    xcell=xcell, ycell=ycell)
    raise ValueError(f"{name}.nam has no DIS2D6 or DISV2D6 package")


# ================================================================================ input parsing
def read_blocks(path) -> dict:
    """{BLOCKNAME (upper, + ' <header>' for PERIOD n): [token rows]} of an MF6 input file."""
    out: dict = {}
    cur = None
    for line in Path(path).read_text(errors="replace").splitlines():
        s = re.split(r"[#!]", line, 1)[0].strip()
        if not s:
            continue
        t = s.split()
        if t[0].upper() == "BEGIN":
            cur = t[1].upper() + ((" " + t[2]) if len(t) > 2 else "")
            out.setdefault(cur, [])
        elif t[0].upper() == "END":
            cur = None
        elif cur is not None:
            out[cur].append(t)
    return out


def read_arrays(path, sizes: dict) -> dict:
    """GRIDDATA arrays (CONSTANT or INTERNAL [FACTOR f]) of a text input file; sizes {NAME: n}."""
    rows = read_blocks(path).get("GRIDDATA", [])
    out, i = {}, 0
    while i < len(rows):
        name = rows[i][0].upper()
        if name in sizes and i + 1 < len(rows):
            ctl = rows[i + 1]
            n = sizes[name]
            if ctl[0].upper() == "CONSTANT":
                out[name] = np.full(n, float(ctl[1]))
                i += 2
                continue
            if ctl[0].upper() == "INTERNAL":
                fac = float(ctl[ctl.index("FACTOR") + 1]) if "FACTOR" in [c.upper() for c in ctl] else 1.0
                vals, j = [], i + 2
                while len(vals) < n and j < len(rows):
                    vals += [float(v) for v in rows[j]]
                    j += 1
                out[name] = np.array(vals[:n]) * fac
                i = j
                continue
        i += 1
    return out


# ================================================================================ analytical (kinematic wave)
def kw_alpha(n, s0, time_conversion=86400.0, length_conversion=1.0):
    """q = alpha * h^(5/3) per unit width (Manning, wide sheet), in model units: the same factor
    MF6 DFW applies (unitconv = length_conversion^(1/3) * time_conversion)."""
    return np.sqrt(s0) / n * length_conversion ** (1.0 / 3.0) * time_conversion


def kw_steady_depth(x, rain, n, s0, time_conversion=86400.0):
    """Steady kinematic-wave depth at distance x (m) from the upstream divide under rain (m/d)."""
    return (rain * np.asarray(x, float) / kw_alpha(n, s0, time_conversion)) ** 0.6


def kw_equilibrium_time(length, rain, n, s0, time_conversion=86400.0):
    """Time (d) for the outlet of a plane of length L to reach equilibrium (Q = rain*L*W)."""
    a = kw_alpha(n, s0, time_conversion)
    return (length / (a * rain ** (2.0 / 3.0))) ** 0.6


def kw_rising_outflow(t, length, width, rain, n, s0, time_conversion=86400.0):
    """Outflow (m3/d) of a plane initially dry under constant rain from t = 0 (rising limb)."""
    a = kw_alpha(n, s0, time_conversion)
    t = np.asarray(t, float)
    return width * np.minimum(a * (rain * t) ** (5.0 / 3.0), rain * length)


def zdg_rough(n, time_conversion=86400.0):
    """ZDG 'rough' to write for Manning n (s/m^(1/3)): n / TIME_CONVERSION. ZDG copies the DFW unit factor
    before DFW reads TIME_CONVERSION, so it always works in SECONDS (nightly 6.9.0.dev0+67116fb; P1)."""
    return n / time_conversion


def cdb_width(width, time_conversion=86400.0):
    """CDB 'width' to write: face width * TIME_CONVERSION. CDB uses g = 9.80665 m/s2 whatever TIME_UNITS
    (same creation-order bug as ZDG, P1); Q = width d sqrt(g d) is linear in width, so this compensates."""
    return width * time_conversion


def zdg_q(depth_m, width, slope, rough, time_conversion=86400.0):
    """ZDG outflow (m3/d) for a hydraulically wide boundary (idcxs 0)."""
    d = max(depth_m, 0.0)
    return width * d ** (5.0 / 3.0) / rough * np.sqrt(slope) * time_conversion


def cdb_q(depth_m, width, time_conversion=86400.0):
    """CDB critical-depth outflow (m3/d), wide boundary: width * d * sqrt(g d)."""
    d = max(depth_m, 0.0)
    return width * d * np.sqrt(G_SI * time_conversion ** 2 * d)


def depression_volume(bottom, area, z_spill):
    """Water held below the spill elevation (m3), all cells below it assumed connected."""
    b = np.ravel(bottom)
    return float(np.sum(np.ravel(area) * np.clip(z_spill - b, 0.0, None)))

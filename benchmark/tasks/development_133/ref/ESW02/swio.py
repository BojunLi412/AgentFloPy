"""Minimal writers for MF6 CHF / OLF / GWF input files (flopy 3.11 has no CHF/OLF classes).

All files are plain MF6 text input; formats were checked against the develop build
/opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0+67116fb).
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

import numpy as np

MF6DEV = "/opt/agentflopy/envs/mf6-develop/mf6"


def _w(path, text):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(text.strip() + "\n")


def block(name, lines, suffix=""):
    body = "\n".join("  " + l for l in lines)
    return f"BEGIN {name}{(' ' + suffix) if suffix else ''}\n{body}\nEND {name}{(' ' + suffix) if suffix else ''}\n"


def arr(name, values, fmt="{:.10g}"):
    """Array input; multi-dimensional arrays are written row by row (each row starts on a new line),
    which the DIS2D reader in the develop build requires."""
    a = np.atleast_1d(np.asarray(values, dtype=float))
    v = a.ravel()
    if np.all(v == v[0]):
        return [f"{name}", f"  CONSTANT {fmt.format(v[0])}"]
    out = [f"{name}", "  INTERNAL"]
    rows = a.reshape(-1, a.shape[-1]) if a.ndim > 1 else a.reshape(1, -1)
    for r in rows:
        for i in range(0, len(r), 10):
            out.append("    " + " ".join(fmt.format(x) for x in r[i:i + 10]))
    return out


def iarr(name, values):
    v = np.atleast_1d(np.asarray(values, dtype=int)).ravel()
    if np.all(v == v[0]):
        return [f"{name}", f"  CONSTANT {v[0]}"]
    out = [f"{name}", "  INTERNAL"]
    for i in range(0, len(v), 20):
        out.append("    " + " ".join(str(x) for x in v[i:i + 20]))
    return out


# ---------------------------------------------------------------- simulation level
def write_sim(ws, models, exchanges=(), solutions=None, tdis="sim.tdis", time_units="SECONDS",
              perioddata=((1.0, 1, 1.0),), ims_files=None, continue_=False):
    """models: list of (mtype, fname, mname); exchanges: list of (etype, fname, m1, m2);
    solutions: list of (ims_fname, [mnames]); ims_files: dict fname -> ims text."""
    ws = Path(ws)
    ws.mkdir(parents=True, exist_ok=True)
    opts = ["CONTINUE"] if continue_ else []
    txt = block("OPTIONS", opts)
    txt += block("TIMING", [f"TDIS6 {tdis}"])
    txt += block("MODELS", [f"{t} {f} {n}" for t, f, n in models])
    txt += block("EXCHANGES", [f"{t} {f} {a} {b}" for t, f, a, b in exchanges])
    txt += block("SOLUTIONGROUP", [f"IMS6 {f} {' '.join(ms)}" for f, ms in solutions], suffix="1")
    _w(ws / "mfsim.nam", txt)
    t = block("OPTIONS", [f"TIME_UNITS {time_units}"])
    t += block("DIMENSIONS", [f"NPER {len(perioddata)}"])
    t += block("PERIODDATA", [f"{p:.10g} {n} {m:.10g}" for p, n, m in perioddata])
    _w(ws / tdis, t)
    for f, text in (ims_files or {}).items():
        _w(ws / f, text)



def ims_text(outer_dvclose=1e-8, outer_maximum=200, inner_maximum=300, inner_dvclose=1e-10,
             rclose=1e-8, linear="BICGSTAB", complexity="COMPLEX", extra_nonlinear=(), under_relaxation=None,
             backtracking=None, scaling=None, csv_outer=None):
    o = [f"COMPLEXITY {complexity}", "PRINT_OPTION SUMMARY"]
    if csv_outer:
        o.append(f"CSV_OUTER_OUTPUT FILEOUT {csv_outer}")
    nl = [f"OUTER_DVCLOSE {outer_dvclose:g}", f"OUTER_MAXIMUM {outer_maximum}"]
    if under_relaxation:
        nl.append(f"UNDER_RELAXATION {under_relaxation}")
    if backtracking:
        nl.append(f"BACKTRACKING_NUMBER {backtracking}")
    nl += list(extra_nonlinear)
    li = [f"INNER_MAXIMUM {inner_maximum}", f"INNER_DVCLOSE {inner_dvclose:g}",
          f"INNER_RCLOSE {rclose:g}", f"LINEAR_ACCELERATION {linear}"]
    if scaling:
        li.append(f"SCALING_METHOD {scaling}")
    return block("OPTIONS", o) + block("NONLINEAR", nl) + block("LINEAR", li)


# ---------------------------------------------------------------- surface-water model
def write_swf_nam(ws, mname, pkgs, newton=False, kind="CHF"):
    o = ["SAVE_FLOWS"]
    if newton:
        o.append("NEWTON")
    _w(Path(ws) / f"{mname}.nam", block("OPTIONS", o) + block("PACKAGES", [f"{t} {f} {n}" for t, f, n in pkgs]))


def write_disv1d(ws, fname, verts, cells, width, bottom, length_units="METERS", idomain=None):
    """verts: list of (x, y); cells: list of (fdc, [iv1, iv2, ...]) with 1-based vertex ids."""
    t = block("OPTIONS", [f"LENGTH_UNITS {length_units}"])
    t += block("DIMENSIONS", [f"NODES {len(cells)}", f"NVERT {len(verts)}"])
    g = arr("WIDTH", width) + arr("BOTTOM", bottom)
    if idomain is not None:
        g += iarr("IDOMAIN", idomain)
    t += block("GRIDDATA", g)
    t += block("VERTICES", [f"{i + 1} {x:.10g} {y:.10g}" for i, (x, y) in enumerate(verts)])
    t += block("CELL1D", [f"{i + 1} {fdc:.6g} {len(iv)} " + " ".join(str(v) for v in iv)
                          for i, (fdc, iv) in enumerate(cells)])
    _w(Path(ws) / fname, t)


def write_dis2d(ws, fname, nrow, ncol, delr, delc, bottom, length_units="METERS", idomain=None):
    t = block("OPTIONS", [f"LENGTH_UNITS {length_units}"])
    t += block("DIMENSIONS", [f"NROW {nrow}", f"NCOL {ncol}"])
    g = arr("DELR", delr) + arr("DELC", delc) + arr("BOTTOM", bottom)
    if idomain is not None:
        g += iarr("IDOMAIN", idomain)
    t += block("GRIDDATA", g)
    _w(Path(ws) / fname, t)


def write_disv2d(ws, fname, verts, cell2d, bottom, length_units="METERS", idomain=None):
    """cell2d: list of (xc, yc, [iv...]) clockwise, 1-based."""
    t = block("OPTIONS", [f"LENGTH_UNITS {length_units}"])
    t += block("DIMENSIONS", [f"NODES {len(cell2d)}", f"NVERT {len(verts)}"])
    g = arr("BOTTOM", bottom)
    if idomain is not None:
        g += iarr("IDOMAIN", idomain)
    t += block("GRIDDATA", g)
    t += block("VERTICES", [f"{i + 1} {x:.10g} {y:.10g}" for i, (x, y) in enumerate(verts)])
    t += block("CELL2D", [f"{i + 1} {xc:.10g} {yc:.10g} {len(iv)} " + " ".join(str(v) for v in iv)
                          for i, (xc, yc, iv) in enumerate(cell2d)])
    _w(Path(ws) / fname, t)


def write_dfw(ws, fname, manningsn, idcxs=None, length_conversion=None, time_conversion=None,
              central=False, extra=()):
    o = ["SAVE_FLOWS", "PRINT_FLOWS"]
    if length_conversion is not None:
        o.append(f"LENGTH_CONVERSION {length_conversion:.10g}")
    if time_conversion is not None:
        o.append(f"TIME_CONVERSION {time_conversion:.10g}")
    if central:
        o.append("CENTRAL_IN_SPACE")
    o += list(extra)
    g = arr("MANNINGSN", manningsn)
    if idcxs is not None:
        g += iarr("IDCXS", idcxs)
    _w(Path(ws) / fname, block("OPTIONS", o) + block("GRIDDATA", g))


def write_cxs(ws, fname, sections):
    """sections: list of lists of (xfraction, height, manfraction)."""
    npts = sum(len(s) for s in sections)
    t = block("DIMENSIONS", [f"NSECTIONS {len(sections)}", f"NPOINTS {npts}"])
    t += block("PACKAGEDATA", [f"{i + 1} {len(s)}" for i, s in enumerate(sections)])
    rows = []
    for i, s in enumerate(sections):
        for xf, h, mf in s:
            rows.append(f"{i + 1} {xf:.10g} {h:.10g} {mf:.10g}")
    t += block("CROSSSECTIONDATA", rows)
    _w(Path(ws) / fname, t)


def write_ic(ws, fname, strt):
    _w(Path(ws) / fname, block("GRIDDATA", arr("STRT", strt)))


def write_sto_swf(ws, fname, periods):
    """periods: dict iper -> 'STEADY-STATE' | 'TRANSIENT'."""
    t = block("OPTIONS", ["SAVE_FLOWS"])
    for k, v in periods.items():
        t += block("PERIOD", [v], suffix=str(k))
    _w(Path(ws) / fname, t)


def write_swf_oc(ws, fname, mname, save="ALL"):
    t = block("OPTIONS", [f"BUDGET FILEOUT {mname}.bud", f"STAGE FILEOUT {mname}.stg",
                          f"QOUTFLOW FILEOUT {mname}.qoutflow"])
    t += block("PERIOD", [f"SAVE BUDGET {save}", f"SAVE STAGE {save}", f"SAVE QOUTFLOW {save}",
                          "PRINT BUDGET LAST"], suffix="1")
    _w(Path(ws) / fname, t)


def write_list_pkg(ws, fname, periods, maxbound=None, options=("PRINT_FLOWS", "SAVE_FLOWS"), extra_opts=()):
    """periods: dict iper -> list of row strings (cellid ... values)."""
    if maxbound is None:
        maxbound = max(len(v) for v in periods.values()) if periods else 1
    t = block("OPTIONS", list(options) + list(extra_opts))
    t += block("DIMENSIONS", [f"MAXBOUND {maxbound}"])
    for k, rows in periods.items():
        t += block("PERIOD", rows, suffix=str(k))
    _w(Path(ws) / fname, t)


def write_ts(ws, fname, names, times, values, method="LINEAR"):
    t = block("ATTRIBUTES", ["NAMES " + " ".join(names), "METHODS " + " ".join([method] * len(names))])
    rows = []
    for i, tt in enumerate(times):
        rows.append(f"{tt:.10g} " + " ".join(f"{values[j][i]:.10g}" for j in range(len(names))))
    t += block("TIMESERIES", rows)
    _w(Path(ws) / fname, t)


# ---------------------------------------------------------------- groundwater model (plain text)
def write_gwf(ws, mname, nlay, nrow, ncol, delr, delc, top, botm, k, k33=None, icelltype=0, strt=0.0,
              chd=None, rch=None, wel=None, sto=None, newton=False, length_units="METERS", idomain=None,
              extra_pkgs=()):
    ws = Path(ws)
    pk = [("DIS6", f"{mname}.dis", "dis"), ("NPF6", f"{mname}.npf", "npf"), ("IC6", f"{mname}.ic", "ic"),
          ("OC6", f"{mname}.oc", "oc")]
    t = block("OPTIONS", [f"LENGTH_UNITS {length_units}"])
    t += block("DIMENSIONS", [f"NLAY {nlay}", f"NROW {nrow}", f"NCOL {ncol}"])
    g = arr("DELR", delr) + arr("DELC", delc) + arr("TOP", top)
    botm = np.asarray(botm, dtype=float)
    g += ["BOTM LAYERED"] if False else []
    g += arr("BOTM", botm)
    if idomain is not None:
        g += iarr("IDOMAIN", idomain)
    t += block("GRIDDATA", g)
    _w(ws / f"{mname}.dis", t)
    g = iarr("ICELLTYPE", np.broadcast_to(icelltype, (nlay, nrow, ncol))) + arr("K", np.broadcast_to(k, (nlay, nrow, ncol)))
    if k33 is not None:
        g += arr("K33", np.broadcast_to(k33, (nlay, nrow, ncol)))
    _w(ws / f"{mname}.npf", block("OPTIONS", ["SAVE_FLOWS"]) + block("GRIDDATA", g))
    _w(ws / f"{mname}.ic", block("GRIDDATA", arr("STRT", np.broadcast_to(strt, (nlay, nrow, ncol)))))
    oc = block("OPTIONS", [f"BUDGET FILEOUT {mname}.cbc", f"HEAD FILEOUT {mname}.hds"])
    oc += block("PERIOD", ["SAVE HEAD ALL", "SAVE BUDGET ALL", "PRINT BUDGET LAST"], suffix="1")
    _w(ws / f"{mname}.oc", oc)
    if sto is not None:
        pk.append(("STO6", f"{mname}.sto", "sto"))
        g = iarr("ICONVERT", np.broadcast_to(sto.get("iconvert", 0), (nlay, nrow, ncol)))
        g += arr("SS", np.broadcast_to(sto["ss"], (nlay, nrow, ncol))) + arr("SY", np.broadcast_to(sto["sy"], (nlay, nrow, ncol)))
        t = block("OPTIONS", ["SAVE_FLOWS"]) + block("GRIDDATA", g)
        for kper, v in sto["periods"].items():
            t += block("PERIOD", [v], suffix=str(kper))
        _w(ws / f"{mname}.sto", t)
    for name, ftype, data in (("chd", "CHD6", chd), ("rch", "RCH6", rch), ("wel", "WEL6", wel)):
        if data:
            pk.append((ftype, f"{mname}.{name}", name))
            write_list_pkg(ws, f"{mname}.{name}", data)
    pk += list(extra_pkgs)
    o = ["SAVE_FLOWS"] + (["NEWTON"] if newton else [])
    _w(ws / f"{mname}.nam", block("OPTIONS", o) + block("PACKAGES", [f"{a} {b} {c}" for a, b, c in pk]))


def write_exg(ws, fname, rows, fixed_conductance=False):
    """rows: list of strings 'cellidm1 cellidm2 bedleak cfact'."""
    o = ["PRINT_INPUT", "PRINT_FLOWS"] + (["FIXED_CONDUCTANCE"] if fixed_conductance else [])
    t = block("OPTIONS", o) + block("DIMENSIONS", [f"NEXG {len(rows)}"]) + block("EXCHANGEDATA", rows)
    _w(Path(ws) / fname, t)


# ---------------------------------------------------------------- run / read
def run(ws, exe=MF6DEV, check=True):
    p = subprocess.run([exe], cwd=ws, capture_output=True, text=True)
    ok = "Normal termination" in p.stdout
    if check and not ok:
        raise RuntimeError(f"MF6 failed in {ws}:\n{p.stdout[-3000:]}")
    return ok, p.stdout


def read_stage(path):
    """Read a MF6 dependent-variable binary file (STAGE / HEAD). Returns (times, list of 1-D arrays)."""
    import flopy
    hf = flopy.utils.HeadFile(str(path), text=None, precision="double")
    times = hf.get_times()
    return np.array(times), [np.asarray(hf.get_data(totim=t)).ravel() for t in times]


def read_dv(path):
    """Generic reader of MF6 binary dependent-variable file without relying on flopy's grid logic."""
    out_t, out_v = [], []
    with open(path, "rb") as f:
        while True:
            hdr = f.read(4 + 4 + 8 + 8 + 16 + 4 + 4 + 4)
            if len(hdr) < 52:
                break
            kstp, kper = np.frombuffer(hdr[0:8], dtype=np.int32)
            pertim, totim = np.frombuffer(hdr[8:24], dtype=np.float64)
            text = hdr[24:40].decode()
            ncol, nrow, ilay = np.frombuffer(hdr[40:52], dtype=np.int32)
            n = int(ncol) * int(nrow)
            v = np.frombuffer(f.read(8 * n), dtype=np.float64)
            out_t.append(totim)
            out_v.append((text.strip(), int(ilay), v.copy()))
    return out_t, out_v


def read_budget(path, text, totim=None, full3D=False):
    import flopy
    cb = flopy.utils.CellBudgetFile(str(path), precision="double")
    return cb


def list_budget_lines(lst_path):
    return Path(lst_path).read_text()

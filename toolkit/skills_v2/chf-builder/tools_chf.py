"""EXPERIMENTAL. Write MODFLOW 6 CHF (channel flow, diffusive wave) input as text, read its output, and compute
the analytical references used by check_chf.py.

STATUS (2026-10-01): verified on MF6 nightly 6.9.0.dev0+67116fb (NIGHTLY_EXE below) with flopy 3.11.0.
The MF6 6.8.1 RELEASE build (.bin/mf6) refuses every CHF model ("CHF is still under development", details.md
P10); with it only the input can be checked (run_mf6 -> "release-gate"). flopy 3.11 has no CHF classes, cannot
read the DISV1D .grb (MfGrdFile IndexError) and has no CHF output helpers: everything is here.

Numbering: cell (node), vertex and cross-section numbers are 1-BASED everywhere in this module (MF6 file
convention). GWF cellids passed to the exchange writer are 0-based flopy tuples and are written +1.
Signs: face flows + = from -> to; exchange + = channel -> aquifer (losing) unless into="channel".

Index: function -> returns
  Writers (return the text; write_* also write files):
  nam_text(name, packages, options)             -> CHF name file; packages = [(ftype, fname, pname)]
  disv1d_text(vertices, cells, bottom, width, fdc=0.5, idomain=None)  -> DISV1D; cells [(iv_up, iv_down)]
  dfw_text(manningsn, n, idcxs=None, time_conversion=86400, central_in_space=False, ...)
  ic_text(strt, n), sto_text({kper: "steady"|"transient"}), cxs_text(sections), oc_text(name, ...)
  list_text(ftype, periods)                     -> FLW/CHD/ZDG/CDB/PCP/EVP; periods = {kper: [(cell, v...)]}
  zdg_row(cell, width, slope, n, idcxs=0, time_conversion=86400) -> ZDG row with ROUGH = n / time_conversion (P12)
  cdb_row(cell, width, idcxs=0, time_conversion=86400) -> CDB row with WIDTH x time_conversion (P12)
  exchange_text(rows, fixed_conductance=True)   -> CHF6-GWF6; rows = (chf_cell, gwf_cellid0, bedleak, cfact)
  write_chf_model(ws, name, pkgs), write_sim(ws, chf_name, perioddata, ims), tdis_text, ims_text
  add_chf_to_mfsim(ws, chf_name, gwf_name, exchange_file) -> CHF6 + exchange into a flopy mfsim.nam, ONE IMS line
  line_geometry(n, dx, x0=0, y0=0)              -> vertices, cells of a straight channel (flow in +x)
  Running:
  default_exe()                                 -> NIGHTLY_EXE if it exists, else the repo .bin/mf6
  chf_supported(exe)                            -> True if exe RUNS a 2-cell CHF model (False: release gate)
  run_mf6(ws, exe)                              -> ("normal" | "release-gate" | "error", message)
  Analytical references (q in m3/d, n in s/m^(1/3), conv = 86400 for days):
  normal_depth(q, n, w, s, conv, shape="wide"|"rect") -> wide R = d (CHF without CXS, verified 1e-11);
                                                   rect R = A/P (CHF with a walled CXS, verified 1e-11)
  critical_depth(q, w, g=9.81, conv=86400)      -> ((q/conv)^2 / (g w^2))^(1/3) (CDB outlet, verified 0.012 %)
  celerity(q, n, w, s, conv), diffusivity(q, w, s), hayami_outflow(t, qin, x, c, d)
  Readers (verified on nightly CHF output):
  read_grb(ws_or_file)                          -> dict of the DISV1D .grb arrays (IA, JA 1-based, BOTM, ...)
  chf_stage(ws_or_file, cell=None, time=None)   -> stage (m); time None = last, number = nearest, "all"; cell 1-based
                                                   (or cell0= 0-based / cell1=; v2.7: prints the cell and its centroid)
  chf_depth(ws, cell=None, time=None)           -> stage - BOTTOM
  chf_face_flow(ws, cell_from, cell_to, time=None) -> flow across that face, + = from -> to ("all": times, q)
  chf_qoutflow(ws_or_file, cell=None, time=None) -> the OC QOUTFLOW record. PITFALL: in 6.9.0.dev0+67116fb it
                                                   holds the STAGE values, not a flow (P8); use chf_face_flow
  chf_budget(ws, time=None)                     -> {term: (in, out)} of the CHF budget file (FLW, ZDG, STORAGE ...)
  chf_percent_discrepancy(lst)                  -> PERCENT DISCREPANCY values of a listing file
  exchange_flow(ws, model="gwf", into="aquifer") -> net CHF-GWF exchange from the CHF-GWF_1 rows of <model>.lst
                                                   (+ = channel -> aquifer; into="channel" flips it)

Usage:
    import sys; sys.path.insert(0, "<repo>/skills_v2/chf-builder"); from tools_chf import *
Command line:
    python tools_chf.py WS      (prints the run status, stage at the last time and the budget)
"""
from __future__ import annotations

import math
import os
import re
import subprocess
from pathlib import Path

import numpy as np

DEV_GATE = "CHF is still under development"
NIGHTLY_EXE = os.environ.get("MF6_DEVELOP", str(Path("/opt/agentflopy/envs/mf6-develop/mf6")))     # MF6 6.9.0.dev0+67116fb
RELEASE_EXE = str(Path(__file__).resolve().parents[2] / ".bin" / "mf6")     # MF6 6.8.1: refuses CHF


# ================================================================================================ writers
def _fmt(v) -> str:
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    return f"{float(v):.10g}"


def _array(name: str, vals, n: int | None = None) -> str:
    a = np.atleast_1d(np.asarray(vals, dtype=float))
    if n is not None and a.size == 1:
        return f"  {name}\n    CONSTANT {_fmt(float(a[0]))}\n"
    if n is not None and a.size != n:
        raise ValueError(f"{name}: {a.size} values, expected {n}")
    body = "\n".join("      " + " ".join(_fmt(x) for x in a[i:i + 10]) for i in range(0, a.size, 10))
    return f"  {name}\n    INTERNAL\n{body}\n"


def _iarray(name: str, vals, n: int) -> str:
    a = np.atleast_1d(np.asarray(vals, dtype=int))
    if a.size == 1:
        return f"  {name}\n    CONSTANT {int(a[0])}\n"
    if a.size != n:
        raise ValueError(f"{name}: {a.size} values, expected {n}")
    body = "\n".join("      " + " ".join(str(int(x)) for x in a[i:i + 20]) for i in range(0, a.size, 20))
    return f"  {name}\n    INTERNAL\n{body}\n"


def _block(name: str, lines) -> str:
    body = "".join(f"  {l}\n" for l in lines)
    return f"BEGIN {name}\n{body}END {name.split()[0]}\n\n"


def nam_text(name: str, packages, options=("SAVE_FLOWS",)) -> str:
    """CHF name file. packages = [(ftype, fname, pname)], ftype e.g. "DISV1D6"."""
    return (_block("options", list(options) + [f"LIST {name}.lst"]) +
            _block("packages", [f"{ft} {fn} {pn}" for ft, fn, pn in packages]))


def disv1d_text(vertices, cells, bottom, width, fdc=0.5, idomain=None, length_units="meters") -> str:
    """DISV1D. vertices = [(x, y)] (vertex k+1 = vertices[k]); cells = [(iv1, iv2)] 1-based vertex numbers.
    PITFALL: cells are joined ONLY through shared vertex numbers (two vertices at the same x, y but with
    different numbers are NOT connected; details.md P2). Write each cell upstream -> downstream."""
    n = len(cells)
    fd = np.broadcast_to(np.asarray(fdc, dtype=float), (n,))
    s = _block("options", [f"LENGTH_UNITS {length_units}"])
    s += _block("dimensions", [f"NODES {n}", f"NVERT {len(vertices)}"])
    g = _array("WIDTH", width, n) + _array("BOTTOM", bottom, n)
    if idomain is not None:
        g += _iarray("IDOMAIN", idomain, n)
    s += f"BEGIN griddata\n{g}END griddata\n\n"
    s += _block("vertices", [f"{k + 1} {_fmt(x)} {_fmt(y)}" for k, (x, y) in enumerate(vertices)])
    s += _block("cell1d", [f"{i + 1} {_fmt(fd[i])} {len(c)} " + " ".join(str(int(v)) for v in c)
                           for i, c in enumerate(cells)])
    return s


def dfw_text(manningsn, n: int, idcxs=None, time_conversion: float | None = 86400.0,
             length_conversion: float | None = 1.0, central_in_space=False, save_flows=True,
             print_flows=False, save_velocity=False) -> str:
    """DFW (diffusive wave). PITFALL: n in s/m^(1/3) with model time in DAYS needs TIME_CONVERSION 86400
    (by analogy with SFR P1: depth x 86400^0.6 = 920 if omitted; CHF value not run, details.md P1)."""
    opts = []
    if length_conversion is not None:
        opts.append(f"LENGTH_CONVERSION {_fmt(length_conversion)}")
    if time_conversion is not None:
        opts.append(f"TIME_CONVERSION {_fmt(time_conversion)}")
    if central_in_space:
        opts.append("CENTRAL_IN_SPACE")
    if save_flows:
        opts.append("SAVE_FLOWS")
    if print_flows:
        opts.append("PRINT_FLOWS")
    if save_velocity:
        opts.append("SAVE_VELOCITY")
    g = _array("MANNINGSN", manningsn, n)
    if idcxs is not None:
        g += _iarray("IDCXS", idcxs, n)
    return _block("options", opts) + f"BEGIN griddata\n{g}END griddata\n"


def ic_text(strt, n: int) -> str:
    return f"BEGIN griddata\n{_array('STRT', strt, n)}END griddata\n"


def sto_text(periods: dict) -> str:
    """periods = {kper (1-based): "steady" | "transient"}; carries over like GWF STO."""
    s = _block("options", ["SAVE_FLOWS"])
    for k in sorted(periods):
        s += _block(f"period {k}", ["STEADY-STATE" if periods[k].lower().startswith("s") else "TRANSIENT"])
    return s


def cxs_text(sections, print_input=False) -> str:
    """CXS. sections = [[(xfraction, height, manfraction), ...], ...]; section k+1 = sections[k].
    xfraction: station as a fraction of the DISV1D WIDTH; height: above the cell BOTTOM; manfraction:
    multiplier of MANNINGSN (semantics as SFR cross-section tables; layout from the IDM table: PACKAGEDATA
    ifno nxspoints, CROSSSECTIONDATA ifno xfraction height manfraction)."""
    npts = sum(len(s) for s in sections)
    out = _block("options", ["PRINT_INPUT"] if print_input else [])
    out += _block("dimensions", [f"NSECTIONS {len(sections)}", f"NPOINTS {npts}"])
    out += _block("packagedata", [f"{k + 1} {len(s)}" for k, s in enumerate(sections)])
    out += _block("crosssectiondata", [f"{k + 1} {_fmt(x)} {_fmt(h)} {_fmt(m)}"
                                       for k, s in enumerate(sections) for x, h, m in s])
    return out


def list_text(ftype: str, periods: dict, options=("PRINT_INPUT", "PRINT_FLOWS", "SAVE_FLOWS"),
              extra_options=()) -> str:
    """FLW6 (cell q), CHD6 (cell head), ZDG6 (cell idcxs width slope rough), CDB6 (cell idcxs width),
    PCP6 (cell precipitation), EVP6 (cell evaporation). periods = {kper: [(cell1based, v1, ...), ...]}.
    PITFALL: these PERIOD rows are read at run time; the release binary does NOT validate them (P9)."""
    maxb = max((len(r) for r in periods.values()), default=1)
    s = _block("options", list(options) + list(extra_options))
    s += _block("dimensions", [f"MAXBOUND {max(maxb, 1)}"])
    for k in sorted(periods):
        s += _block(f"period {k}", [" ".join(_fmt(v) for v in row) for row in periods[k]])
    return s


def oc_text(name: str, budget=True, stage=True, qoutflow=False, steps="ALL") -> str:
    """OC. PITFALL: the CHF keywords are STAGE (not HEAD) and QOUTFLOW; HEAD is rejected (P11)."""
    o, p = [], []
    if budget:
        o.append(f"BUDGET FILEOUT {name}.bud")
        p += [f"SAVE BUDGET {steps}", f"PRINT BUDGET {steps}"]
    if stage:
        o.append(f"STAGE FILEOUT {name}.stg")
        p.append(f"SAVE STAGE {steps}")
    if qoutflow:
        o.append(f"QOUTFLOW FILEOUT {name}.qoutflow")
        p.append(f"SAVE QOUTFLOW {steps}")
    return _block("options", o) + _block("period 1", p)


def exchange_text(rows, fixed_conductance=True, print_flows=True) -> str:
    """CHF6-GWF6 exchange. rows = [(chf_cell1based, gwf_cellid0based_tuple, bedleak, cfact)].
    Tested (nightly, P6): FIXED_CONDUCTANCE -> C = BEDLEAK*CFACT (use cfact = width*length, m2); without it
    C = BEDLEAK*CFACT*WIDTH (cfact = length, m). Flow into the channel = C*(h - stage) with NO bottom cap."""
    o = ["PRINT_INPUT"] + (["PRINT_FLOWS"] if print_flows else []) + (["FIXED_CONDUCTANCE"] if fixed_conductance else [])
    s = _block("options", o) + _block("dimensions", [f"NEXG {len(rows)}"])
    s += _block("exchangedata", [f"{int(c)} " + " ".join(str(int(i) + 1) for i in g) + f" {_fmt(b)} {_fmt(f)}"
                                 for c, g, b, f in rows])
    return s


def zdg_row(cell: int, width: float, slope: float, n: float, idcxs: int = 0, time_conversion: float = 86400.0):
    """ZDG (normal-depth outflow) row. PITFALL P12: ZDG ignores DFW TIME_CONVERSION, so ROUGH = n / time_conversion
    (tested: ROUGH = n -> convergence failure; n/86400 -> outlet depth = normal depth to 1e-11). IDCXS = the cell's
    DFW IDCXS (P4)."""
    return (cell, idcxs, width, slope, n / time_conversion)


def cdb_row(cell: int, width: float, idcxs: int = 0, time_conversion: float = 86400.0):
    """CDB (critical-depth outflow) row. PITFALL P12: CDB uses g = 9.81 with no time conversion, so WIDTH is
    multiplied by time_conversion (tested: outlet depth 0.100653 vs critical 0.100641 m; plain width -> 196.7 m)."""
    return (cell, idcxs, width * time_conversion)


def write_chf_model(ws, name: str, pkgs: dict) -> list:
    """pkgs = {fname: text}; returns the written paths."""
    ws = Path(ws)
    ws.mkdir(parents=True, exist_ok=True)
    out = []
    for fn, txt in pkgs.items():
        p = ws / fn
        p.write_text(txt)
        out.append(p)
    return out


def tdis_text(perioddata, time_units="days") -> str:
    """perioddata = [(perlen, nstp, tsmult)]."""
    return (_block("options", [f"TIME_UNITS {time_units}"]) + _block("dimensions", [f"NPER {len(perioddata)}"]) +
            _block("perioddata", [" ".join(_fmt(v) for v in p) for p in perioddata]))


def ims_text(outer_dvclose=1e-6, outer_maximum=100, inner_maximum=300, inner_dvclose=1e-8, inner_rclose=1e-6,
             under_relaxation="DBD", backtracking=0) -> str:
    """IMS for a nonlinear diffusive-wave model (BICGSTAB; DBD under-relaxation). Not run with CHF (P10)."""
    nl = [f"OUTER_DVCLOSE {outer_dvclose}", f"OUTER_MAXIMUM {outer_maximum}"]
    if under_relaxation:
        nl.append(f"UNDER_RELAXATION {under_relaxation}")
    if backtracking:
        nl.append(f"BACKTRACKING_NUMBER {backtracking}")
    return (_block("options", ["PRINT_OPTION SUMMARY", "COMPLEXITY COMPLEX"]) + _block("nonlinear", nl) +
            _block("linear", [f"INNER_MAXIMUM {inner_maximum}", f"INNER_DVCLOSE {inner_dvclose}",
                              f"INNER_RCLOSE {inner_rclose}", "LINEAR_ACCELERATION BICGSTAB"]))


def write_sim(ws, chf_name: str, perioddata, ims: str | None = None) -> None:
    """Stand-alone CHF simulation: mfsim.nam, sim.tdis, sim.ims (CHF only)."""
    ws = Path(ws)
    ws.mkdir(parents=True, exist_ok=True)
    (ws / "sim.tdis").write_text(tdis_text(perioddata))
    (ws / "sim.ims").write_text(ims or ims_text())
    (ws / "mfsim.nam").write_text(
        _block("options", []) + _block("timing", ["TDIS6 sim.tdis"]) +
        _block("models", [f"CHF6 {chf_name}.nam {chf_name}"]) + _block("exchanges", []) +
        _block("solutiongroup 1", [f"IMS6 sim.ims {chf_name}"]))


def add_chf_to_mfsim(ws, chf_name: str, gwf_name: str = "gwf", exchange_file: str | None = None) -> None:
    """Patch a flopy-written mfsim.nam: add `CHF6 <chf>.nam <chf>`, the CHF6-GWF6 exchange, and the CHF model to
    the solution group line that holds the GWF model. PITFALL: CHF and GWF must be in the SAME solution
    ("Models must be in same solution", binary string; P6). Call AFTER sim.write_simulation() (flopy rewrites
    mfsim.nam on every write)."""
    p = Path(ws) / "mfsim.nam"
    t = p.read_text()
    t = re.sub(r"(BEGIN\s+models\s*\n)", rf"\1  CHF6  {chf_name}.nam  {chf_name}\n", t, count=1, flags=re.I)
    if exchange_file:
        t = re.sub(r"(BEGIN\s+exchanges\s*\n)", rf"\1  CHF6-GWF6  {exchange_file}  {chf_name}  {gwf_name}\n",
                   t, count=1, flags=re.I)
    lines = t.splitlines()
    in_sg, done = False, False
    for i, l in enumerate(lines):
        if re.match(r"\s*BEGIN\s+solutiongroup", l, re.I):
            in_sg = True
        elif re.match(r"\s*END\s+solutiongroup", l, re.I):
            in_sg = False
        elif in_sg and not done and re.search(rf"\b{gwf_name}\b", l, re.I) and l.split()[0].upper().startswith("IMS"):
            lines[i] = l.rstrip() + f"  {chf_name}"
            done = True
    if not done:
        raise ValueError(f"no IMS solution line with model {gwf_name} in {p}")
    p.write_text("\n".join(lines) + "\n")


def line_geometry(n: int, dx: float, x0: float = 0.0, y0: float = 0.0, start_vertex: int = 1):
    """Straight channel along +x: n + 1 vertices, cell i = (vertex i, vertex i+1) (1-based)."""
    verts = [(x0 + k * dx, y0) for k in range(n + 1)]
    cells = [(start_vertex + i, start_vertex + i + 1) for i in range(n)]
    return verts, cells


# ================================================================================================ running
def _exe(exe: str) -> str:
    """Absolute path of exe (a relative path would break with cwd=ws); a bare name is looked up on PATH."""
    import shutil
    if "/" in str(exe):
        return str(Path(exe).expanduser().resolve())
    return shutil.which(exe) or exe


def default_exe() -> str:
    """NIGHTLY_EXE (runs CHF) if it exists, else the release .bin/mf6 (input checks only)."""
    return NIGHTLY_EXE if Path(NIGHTLY_EXE).exists() else RELEASE_EXE


def chf_supported(exe: str) -> bool:
    """True if exe runs a 2-cell CHF model to Normal termination. `mf6 -dev` cannot tell: the nightly prints
    "develop version F" too, yet it has no CHF gate (tested)."""
    import tempfile
    with tempfile.TemporaryDirectory(prefix="chf_probe_") as d:
        v, c = line_geometry(2, 10.0)
        pk = {"p.disv1d": disv1d_text(v, c, [1.0, 0.99], 1.0), "p.dfw": dfw_text(0.03, 2),
              "p.ic": ic_text([1.1, 1.09], 2), "p.sto": sto_text({1: "steady"}),
              "p.chd": list_text("CHD6", {1: [(2, 1.09)]}), "p.flw": list_text("FLW6", {1: [(1, 100.0)]}),
              "p.oc": oc_text("p")}
        pk["p.nam"] = nam_text("p", [("DISV1D6", "p.disv1d", "dis"), ("DFW6", "p.dfw", "dfw"), ("IC6", "p.ic", "ic"),
                                     ("STO6", "p.sto", "sto"), ("CHD6", "p.chd", "chd"), ("FLW6", "p.flw", "flw"),
                                     ("OC6", "p.oc", "oc")])
        write_chf_model(d, "p", pk)
        write_sim(d, "p", [(1.0, 1, 1.0)])
        try:
            st, _ = run_mf6(d, exe, timeout=120)
        except Exception:                                   # noqa: BLE001
            return False
    return st == "normal"


def mf6_is_develop(exe: str) -> bool:
    """Deprecated: `-dev` reports F for the nightly as well. Use chf_supported(exe)."""
    return chf_supported(exe)


def run_mf6(ws, exe: str, timeout: float = 1800) -> tuple[str, str]:
    """Run MF6 in ws. Returns ("normal", "") | ("release-gate", msg) | ("error", error report).
    "release-gate": the ONLY error is the CHF develop gate of a release build: every file read before it was
    accepted, nothing was computed (details.md P10). Use the nightly (NIGHTLY_EXE) to run CHF."""
    ws = Path(ws)
    for f in ("mfsim.lst",):
        (ws / f).unlink(missing_ok=True)
    pr = subprocess.run([_exe(exe)], cwd=ws, capture_output=True, text=True, timeout=timeout)
    lst = (ws / "mfsim.lst").read_text(errors="replace") if (ws / "mfsim.lst").exists() else ""
    if "Normal termination" not in lst and "ERROR REPORT" not in lst:
        # a crash leaves no error report (e.g. "forrtl: error (72): floating overflow", exit 134: P2)
        return "error", f"MF6 exit code {pr.returncode}; " + (pr.stderr.strip().splitlines() or ["(no stderr)"])[0] + \
            "\n" + "\n".join(lst.splitlines()[-6:])
    if "Normal termination" in lst:
        return "normal", ""
    rep = lst[lst.find("ERROR REPORT"):] if "ERROR REPORT" in lst else lst[-2000:]
    errs = [m.group(1) for m in re.finditer(r"^\s*\d+\.\s+(.*)$", rep, re.M)]
    if errs and all(DEV_GATE in e for e in errs) and "UNIT ERROR" not in rep:
        return "release-gate", errs[0] + " (a develop/nightly MF6 is needed, e.g. " + NIGHTLY_EXE + ")"
    return "error", rep.strip()


# ================================================================================================ analytical
def normal_depth(q: float, n: float, w: float, s: float, conv: float = 86400.0, shape: str = "wide") -> float:
    """Manning normal depth for flow q (m3/d). wide: q = conv/n * w * d^(5/3) * s^0.5;
    rect: A = w d, R = w d / (w + 2 d) (Newton on d)."""
    d = (q * n / (conv * w * math.sqrt(s))) ** 0.6
    if shape == "wide":
        return d
    for _ in range(100):
        a, p = w * d, w + 2 * d
        f = conv / n * a * (a / p) ** (2 / 3) * math.sqrt(s) - q
        dd = d * 1e-6
        a2, p2 = w * (d + dd), w + 2 * (d + dd)
        f2 = conv / n * a2 * (a2 / p2) ** (2 / 3) * math.sqrt(s) - q
        step = f / ((f2 - f) / dd)
        d -= step
        if abs(step) < 1e-12:
            break
    return d


def critical_depth(q: float, w: float, g: float = 9.81, conv: float = 86400.0) -> float:
    """Rectangular critical depth (m); q in m3/d converted to m3/s with conv."""
    return ((q / conv) ** 2 / (g * w * w)) ** (1 / 3)


def celerity(q: float, n: float, w: float, s: float, conv: float = 86400.0) -> float:
    """Kinematic-wave celerity dQ/dA = 5/3 V for a wide channel (m/d)."""
    d = normal_depth(q, n, w, s, conv)
    return 5.0 / 3.0 * q / (w * d)


def diffusivity(q: float, w: float, s: float) -> float:
    """Hydraulic diffusivity of the linearised diffusive wave D = q / (2 w s) (m2/d)."""
    return q / (2.0 * w * s)


def hayami_outflow(t, qin, x: float, c: float, d: float):
    """Route qin(t) (uniform t spacing, qin[0] = base flow) a distance x with the Hayami kernel
    k(tau) = x / (2 sqrt(pi D tau^3)) exp(-(x - c tau)^2 / (4 D tau)). Returns q(x, t)."""
    t = np.asarray(t, float)
    qin = np.asarray(qin, float)
    dt = t[1] - t[0]
    tau = t[1:] - t[0]
    k = x / (2 * np.sqrt(np.pi * d * tau ** 3)) * np.exp(-(x - c * tau) ** 2 / (4 * d * tau))
    k = np.concatenate([[0.0], k]) * dt
    pert = qin - qin[0]
    out = np.convolve(pert, k)[: t.size]
    return qin[0] + out


# ================================================================================================ readers
def _chf_name(ws: Path) -> str:
    t = (ws / "mfsim.nam").read_text()
    m = re.search(r"^\s*CHF6\s+\S+\s+(\S+)", t, re.I | re.M)
    if not m:
        raise FileNotFoundError(f"no CHF6 model in {ws / 'mfsim.nam'}")
    return m.group(1)


def _oc_file(ws: Path, name: str, key: str) -> Path:
    oc = next((ws / r.split()[1] for r in (ws / f"{name}.nam").read_text().splitlines()
               if r.strip().upper().startswith("OC6")), None)
    if oc is not None and oc.exists():
        m = re.search(rf"^\s*{key}\s+FILEOUT\s+(\S+)", oc.read_text(), re.I | re.M)
        if m:
            return ws / m.group(1).strip("'\"")
    raise FileNotFoundError(f"OC of {name} saves no {key} file")


def _ws_file(ws_or_file, key):
    p = Path(ws_or_file)
    if p.is_dir():
        return _oc_file(p, _chf_name(p), key)
    return p


def _pick_time(times, time):
    if time is None:
        return times[-1]
    return min(times, key=lambda t: abs(t - time))


def _hf(path, text):
    import flopy
    return flopy.utils.HeadFile(str(path), text=text)


def _select(f, cell, time):
    times = f.get_times()
    if isinstance(time, str) and time == "all":
        a = np.array([f.get_data(totim=t).ravel() for t in times])
        return np.array(times), (a if cell is None else a[:, cell - 1])
    a = f.get_data(totim=_pick_time(times, time)).ravel()
    return a if cell is None else float(a[cell - 1])


def cell_1based(ws_or_file, cell=None, cell0=None, cell1=None, what="read"):
    """The 1-based cell a reader is asked for, or None (all cells). v2.7 (step 2b HSW03: a 0-based index given as the
    1-based `cell`): cell / cell1 = 1-based (as MF6 and the old default), cell0 = 0-based (a Python index). The cell
    read and its centroid (from the .grb, when there is one) are printed, so a wrong cell shows."""
    given = [c for c in (cell, cell0, cell1) if c is not None]
    if not given:
        return None
    if len(given) > 1:
        raise ValueError("give one of cell (1-based), cell0 (0-based) or cell1 (1-based)")
    c = int(cell0) + 1 if cell0 is not None else int(cell1 if cell1 is not None else cell)
    how = f"cell0={cell0}" if cell0 is not None else f"{'cell1' if cell1 is not None else 'cell'}={c}"
    xy = ""
    try:
        p = Path(ws_or_file)
        ws = p if p.is_dir() else p.parent
        g = read_grb(ws)
        xy = f", centroid x = {float(g['CELLX'][c - 1]):.6g}, y = {float(g['CELLY'][c - 1]):.6g}"
    except Exception:  # noqa: BLE001   (no grb: no centroid)
        pass
    print(f"[{what}] {how} = cell {c} (1-based){xy}")
    return c


def chf_stage(ws_or_file, cell=None, time=None, cell0=None, cell1=None):
    """Stage (m, an ELEVATION) from the OC STAGE file; cell / cell1 1-based, cell0 0-based, or None (all cells; the
    cell read and its centroid are printed); time "all" -> (t, values). Verified: uniform mode stage - BOTTOM =
    normal depth to 1.1e-11."""
    c = cell_1based(ws_or_file, cell, cell0, cell1, "chf_stage")
    return _select(_hf(_ws_file(ws_or_file, "STAGE"), "STAGE"), c, time)


def _bottom(ws: Path, name: str) -> np.ndarray:
    dis = next(ws / r.split()[1] for r in (ws / f"{name}.nam").read_text().splitlines()
               if r.strip().upper().startswith("DISV1D6"))
    return read_array(dis, "BOTTOM")


def chf_depth(ws, cell=None, time=None, cell0=None, cell1=None):
    """stage - BOTTOM (negative = stage below the bed: a symptom of P13); cell as chf_stage."""
    ws = Path(ws)
    cell = cell_1based(ws, cell, cell0, cell1, "chf_depth")
    b = _bottom(ws, _chf_name(ws))
    r = chf_stage(ws, None, time)
    if isinstance(time, str) and time == "all":
        t, a = r
        d = a - b
        return t, (d if cell is None else d[:, cell - 1])
    d = r - b
    return d if cell is None else float(d[cell - 1])


def chf_qoutflow(ws_or_file, cell=None, time=None):
    """The OC QOUTFLOW record. PITFALL P8: in MF6 6.9.0.dev0+67116fb this file holds the STAGE values (identical
    to the STAGE file at every saved time, tested); it is NOT an outflow. Use chf_face_flow / chf_budget."""
    return _select(_hf(_ws_file(ws_or_file, "QOUTFLOW"), "QOUTFLOW"), cell, time)


def read_grb(ws_or_file) -> dict:
    """Arrays of a DISV1D binary grid file: NCELLS, NJA, BOTM, IA, JA (1-based as in the file), ICELLTYPE,
    IDOMAIN, VERTICES (nvert, 2), CELLX, CELLY, IAVERT, JAVERT. flopy 3.11 MfGrdFile raises IndexError on it."""
    p = Path(ws_or_file)
    if p.is_dir():
        p = p / f"{_chf_name(p)}.disv1d.grb"
    b = p.read_bytes()
    hdr = [b[i * 50:(i + 1) * 50].decode().strip() for i in range(4)]
    ntxt, lentxt = int(hdr[2].split()[1]), int(hdr[3].split()[1])
    off, out = 200 + ntxt * lentxt, {"GRID": hdr[0].split()[1]}
    for k in range(ntxt):
        d = b[200 + k * lentxt:200 + (k + 1) * lentxt].decode().split("#")[0].split()
        dt = np.int32 if d[1] == "INTEGER" else np.float64
        nd = int(d[3])
        shp = [int(x) for x in d[4:4 + nd]]
        n = int(np.prod(shp)) if nd else 1
        a = np.frombuffer(b, dtype=dt, count=n, offset=off)
        off += n * a.itemsize
        out[d[0]] = a[0].item() if nd == 0 else (a.reshape(shp[::-1]).copy() if nd > 1 else a.copy())
    return out


def _cbc(ws: Path):
    import flopy
    ws = Path(ws)
    return flopy.utils.CellBudgetFile(str(_oc_file(ws, _chf_name(ws), "BUDGET")))


def chf_face_flow(ws, cell_from: int, cell_to: int, time=None):
    """Flow across the face between two connected cells (1-based), + = from -> to. MF6 FLOW-JA-FACE is + = INTO
    cell n from m (tested: cell 1 -> 2 is stored as -86400 in row 1). time "all" -> (times, q).
    At a junction vertex ALL cells that share it are connected to each other (P2): a tributary's flow is the
    face flow upstream of the junction, not the face into the main stem."""
    ws = Path(ws)
    g = read_grb(ws)
    ia, ja = g["IA"] - 1, g["JA"] - 1
    n, m = cell_from - 1, cell_to - 1
    k = next((k for k in range(ia[n] + 1, ia[n + 1]) if ja[k] == m), None)
    if k is None:
        raise ValueError(f"cells {cell_from} and {cell_to} are not connected")
    cbc = _cbc(ws)
    times = cbc.get_times()
    if isinstance(time, str) and time == "all":
        recs = cbc.get_data(text="FLOW-JA-FACE")
        return np.array(times), np.array([-np.asarray(r).ravel()[k] for r in recs])
    return float(-np.asarray(cbc.get_data(text="FLOW-JA-FACE", totim=_pick_time(times, time))[0]).ravel()[k])


def chf_budget(ws, time=None) -> dict:
    """{term: (in, out)} of the CHF budget file at `time` (last if None): STORAGE, FLW, ZDG, CDB, CHD, PCP, EVP.
    Verified: uniform FLW (86400, 0), ZDG (0, 86400). The CHF-GWF exchange is NOT in this file: exchange_flow."""
    cbc = _cbc(Path(ws))
    t = _pick_time(cbc.get_times(), time)
    out = {}
    for txt in cbc.get_unique_record_names():
        name = txt.decode().strip() if isinstance(txt, bytes) else str(txt).strip()
        if name.startswith("DATA-") or name == "FLOW-JA-FACE":
            continue
        d = cbc.get_data(text=name, totim=t)[0]
        q = np.asarray(d["q"] if getattr(d, "dtype", None) is not None and d.dtype.names else d, float).ravel()
        out[name] = (float(q[q > 0].sum()), float(-q[q < 0].sum()))
    return out


def chf_percent_discrepancy(lst) -> list:
    t = Path(lst).read_text(errors="replace")
    return [float(x) for x in re.findall(r"PERCENT DISCREPANCY\s*=\s*([-+.\dEe]+)", t)]


def exchange_flow(ws, model: str = "gwf", into: str = "aquifer", time="last") -> float | None:
    """Net CHF-GWF exchange RATE from the `FLOW-JA-FACE ... CHF-GWF_1` rows of <model>.lst (the exchange is in
    neither budget file, P8). + = channel -> aquifer (into="aquifer") or aquifer -> channel (into="channel").
    Works with model = the GWF or the CHF name (the CHF listing has the opposite IN/OUT). Verified: equals
    BEDLEAK*CFACT*(stage - h) summed over the cells to 5e-8. time "last" or "all" (list per budget table)."""
    t = (Path(ws) / f"{model}.lst").read_text(errors="replace")
    rows = re.findall(r"^\s*FLOW-JA-FACE\s*=\s*\S+\s+FLOW-JA-FACE\s*=\s*([-+.\dEe]+)\s+CHF-GWF", t, re.M)
    if len(rows) < 2:
        return None
    vals = [float(x) for x in rows]
    nets = [vals[i] - vals[i + 1] for i in range(0, len(vals) - 1, 2)]   # IN - OUT per budget table
    nam = Path(ws) / f"{model}.nam"
    is_chf = nam.exists() and any(l.strip().upper().startswith("DFW6") for l in nam.read_text().splitlines())
    if is_chf:                      # CHF IN = aquifer -> channel; GWF IN = channel -> aquifer
        nets = [-x for x in nets]
    if into == "channel":
        nets = [-x for x in nets]
    return nets if time == "all" else nets[-1]


# ================================================================================================ parsing (input)
def read_array(path, name: str, n: int | None = None) -> np.ndarray:
    """A GRIDDATA array (CONSTANT or INTERNAL) from a text input file written by this module; a CONSTANT is
    expanded to n values (n None: NODES of the same file, else 1)."""
    lines = [l.split("#")[0].strip() for l in Path(path).read_text().splitlines()]
    num = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")
    for k, l in enumerate(lines):
        if l.split()[:1] and l.split()[0].upper() == name.upper():
            h = lines[k + 1].split()
            if h[0].upper() == "CONSTANT":
                if n is None:
                    mn = re.search(r"NODES\s+(\d+)", Path(path).read_text(), re.I)
                    n = int(mn.group(1)) if mn else 1
                return np.full(n, float(h[1]))
            vals = []
            for l2 in lines[k + 2:]:
                tok = l2.split()
                if not tok or not all(num.match(t) for t in tok):
                    break
                vals += [float(t) for t in tok]
            return np.array(vals)
    raise KeyError(f"{name} not in {path}")


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(description="Print the CHF run status, last stage and budget")
    ap.add_argument("ws", type=Path)
    a = ap.parse_args(argv)
    lst = (a.ws / "mfsim.lst").read_text(errors="replace") if (a.ws / "mfsim.lst").exists() else ""
    print("normal termination" if "Normal termination" in lst else
          ("release gate (CHF not run)" if DEV_GATE in lst else "not run / error"))
    if "Normal termination" in lst:
        print("stage:", np.round(chf_stage(a.ws), 4))
        for k, v in chf_budget(a.ws).items():
            print(f"  {k:<16} in {v[0]:.6g}  out {v[1]:.6g}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

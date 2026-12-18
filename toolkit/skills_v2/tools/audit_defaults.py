"""MF6 default auditor: list physics-relevant options a simulation left at an MF6 default, or set in a way that
commonly signals a mistake, each with its consequence and the fix. Exit code 1 if any rule FAILs.

Usage:
  python skills_v2/tools/audit_defaults.py WS [--sim-only] [--json OUT] [--no-info]

WS is a simulation folder (mfsim.nam) or a folder holding several (searched 3 levels deep, as check_all).
--sim-only audits WS itself only (check_all calls it this way, once per simulation). The auditor reads the MF6
input files the simulation actually wrote (any model, built with or without the toolkit); where a rule needs
the state of the model it also reads the head file and the .lst budget tables (never required).

Tags: [FAIL] near-certain error (exit 1); [WARN] likely error, look at it; [INFO] a default in effect or a
convention note; [SKIP] the rule could not be evaluated (what is missing is named).

Rules (id: what is flagged -> evidence; every number below is from skills_v2/tools/audit_evidence/, MF6 6.8.1,
re-run with audit_evidence/run_all.py; "bench3" = Agent-FloPy-bench/bench3/review):
  dsp-ath2        DSP/CND ATV given, ATH2 not (or = ATH1), ATV != ATH1: ATH2 defaults to ATH1 and ATV acts only on
                  vertical flow -> WARN (gwt P12, gwe P18). exp_dsp_ath2: ath2 unset == ath2 = ath1; C 5 m above a
                  source 0.324 vs 0.150 with ath2 = atv = 0.1; atv 0.1 vs 1 identical; GWE T rise 3.61 vs 0.89 C.
                  bench3 MTR01 (both arms), HPK08 agent.
  sto-iconvert    NPF ICELLTYPE != 0 with STO ICONVERT 0 (MF6 default) in a transient model: Sy is never used ->
                  FAIL if the head fell below the cell top, else WARN (gwf P2). exp_sto A: drawdown at r = 100 m
                  after 1 d 0.877 vs 0.0096 m (x91), day 30 0.926 vs 0.459. The reverse (ICELLTYPE 0, ICONVERT 1:
                  Sy storage, constant T) -> INFO, WARN if the head fell below the top (day 30: 0.395 vs 0.459).
                  bench3: 4 haiku_agent runs (MFL01, MSP08, HFL08, HSP02), all wrong.
  sto-transient   STO present and a period not marked STEADY-STATE: MF6 runs it TRANSIENT (default ISS = 0) ->
                  FAIL for an EMPTY STO PERIOD block (what flopy writes for transient={0: False}: meant steady,
                  runs transient); WARN for no PERIOD block with a 1-step first period, or a first PERIOD block
                  after period 1; else INFO (gwf P18). exp_sto A: transient={0: False}, steady_state={0: False},
                  no PERIOD block and 'PERIOD 2 TRANSIENT' only all gave the transient 0.0096 m at day 1, not the
                  steady 0.925 m. bench3: 9 haiku_agent runs with transient={0: False}, all wrong.
  sto-ss          confined storage S = SS x thickness above 5e-3 (or SS >= 1e-3 1/m) without STORAGECOEFFICIENT:
                  a storativity typed as SS -> WARN (gwf P17); STORAGECOEFFICIENT with S < 1e-6 -> WARN; the S per
                  layer -> INFO. check_gwf --theis also compares its S and T with the model. exp_sto B (Theis,
                  b 25 m, S 3e-4): SS = S gave s(1 d) 0.977 vs 2.040 m (Theis 2.041), s(10 d) 1.74 vs 2.86;
                  STORAGECOEFFICIENT SS = S == SS = S/b. bench3 ESP04 (haiku_bare, qwen_agent), ESP06 haiku_agent.
  ssm-missing     a GWF package that brings water into a GWT/GWE model is in neither SSM (SOURCES/FILEINPUT) nor an
                  advanced transport package: its water enters at C = 0 / T = 0 C, with no MF6 message -> FAIL
                  when the package carries an auxiliary no transport model uses (it was meant for SSM); else GWE
                  FAIL / GWT WARN when >= 5 % of the inflow enters a model whose IC is > 0; else INFO (clean water
                  assumed) (gwt P1, gwe P2). exp_ssm: RCH left out C(81 m) 3.37 -> 0.39, GWE 10.09 -> 5.62 C; the
                  omitted package still appears in the budget with 0 in. bench3 ETR06 trap (missing_ssm).
  ssm-ledger      >= 10 % of the GWF inflow enters through CHD/GHB/RIV cells whose SSM aux C is 0, while other cells
                  of that package carry > 0 and the transport IC there is > 0 (an outlet that became an inlet?) ->
                  WARN (gwt P13). bench3 HTR07 (east CHD = 40 % of the pumped water at C 0 vs 3.0: 12.47 vs 17.81
                  mg/L).
  prt-iflowface   PRT release point on the top face / water table of a cell with RCH, RIV, GHB, UZF, SFR or LAK
                  flow and no IFLOWFACE auxiliary: PRT spreads that flow through the cell, the vertical velocity at
                  the release point is 0 -> FAIL when an active layer lies below; near the top (LOCAL_Z >= 0.9 or
                  within 10 % of the saturated thickness) -> WARN; one layer -> INFO (prt P17). exp_prt_iflowface
                  (recharge, 29 particles): IFLOWFACE -1: 29/29 captured by a deep well, median 12 526 d, same at
                  z_local 1.0 / 0.99; without: 0/29, 36 482 d at 1.0 and 10/29, 31 482 d at 0.99. RIV: 3 vs 0
                  captured. One layer: 29/29, 12 506 d with or without, at any depth. bench3 HPT02, HPT05 (both
                  arms); MPT01, HPT01 (one layer) were right without it.
  lak-sfr-units   LAK WEIR/MANNING outlets and SFR Manning use SECONDS and METERS unless TIME_CONVERSION /
                  LENGTH_CONVERSION (or SFR UNIT_CONVERSION) say otherwise; the TDIS / DIS labels are not used ->
                  FAIL on a mismatch with TDIS TIME_UNITS / DIS LENGTH_UNITS, WARN when the units are undefined or
                  every SFR reach has rhk 0 (no exchange: only the stage is wrong; bench3 EPK07) (lak P11/P21, sfr
                  P1/P16). exp_lak_sfr_units: no TIME_CONVERSION in days: lake 3.98 m over the weir after 20 d (still rising,
                  57 of 2000 m3/d out) vs 0.0218 m (hand weir 2000.3 m3/d); SFR depth 222.9 vs 0.243 m (hand
                  0.243). Feet without LENGTH_CONVERSION 3.28081: weir head +49 %, SFR depth +27 %. bench3 HHT05
                  reference.
  mst-keywords    MST/IST DISTCOEF / BULK_DENSITY / SP2 without SORPTION, or DECAY / DECAY_SORBED without
                  FIRST_ORDER_DECAY / ZERO_ORDER_DECAY: MF6 ignores the array silently -> FAIL (reactive P8).
                  exp_mst_ist: Kd without SORPTION and DECAY without the keyword both gave the no-reaction result
                  exactly.
  mst-decay-sorbed SORPTION + decay with DECAY_SORBED = 0 and DECAY > 0: only the dissolved phase decays -> INFO
                  (reactive P5; 6 correct bench3 runs meant it). exp_mst_ist: steady C(59 m) 0.412 (DECAY_SORBED 0)
                  vs 0.0053 (= DECAY); omitting DECAY_SORBED is a loud MF6 error. bench3 ETR03 trap.
  mst-kd-units    retardation R = 1 + rho_b Kd / n above 1000, or R - 1 below 1e-3 with Kd > 0: Kd in L/kg with
                  rho_b in kg/m3, or Kd in m3/kg with rho_b in g/cm3? -> WARN (reactive P1); R -> INFO. exp_mst_ist:
                  Kd 1e-3 m3/kg, rho_b 1600 kg/m3, n 0.3 -> R 6.33 (front at 59 m: C 0.637 -> 8e-11 at 200 d).
  ist-cim         IST without CIM (MF6 default 0) while the mobile IC is > 0: the immobile zone soaks up solute
                  at t = 0 -> WARN (ist P6). exp_mst_ist (closed cell, mobile IC 10, volfrac 0.2): mobile C 10 -> 8.0;
                  with CIM 10 it stays 10.
  buy-species     BUY auxspeciesname not an AUXILIARY (nor DENSITY) of a GHB/RIV/DRN package whose water carries
                  concentration through SSM: BUY treats that boundary water as fresh -> FAIL (buy P4). exp_buy_vsc
                  (Henry): aux SALINITY vs CONCENTRATION: toe 0.025 vs 1.405 m, GHB inflow 0 vs 1.76 m3/d. A wrong
                  BUY/VSC modelname is a loud MF6 error (INFO only).
  csub-pcs0       CSUB HEAD_BASED (or INITIAL_PRECONSOLIDATION_HEAD) without SPECIFIED_INITIAL_* and pcs0 > 0:
                  a positive offset is a no-op -> FAIL (csub P1). exp_csub: pcs0 +5 and 0 identical to 8 digits (head
                  -19.5267 m), -5 gives -24.3365 m. bench3 MSP02 bare (+21 % / +104 % subsidence).
  oc-saves        GWF OC saves neither heads nor budget, or GWT/GWE OC saves no concentration/temperature -> WARN
                  (the checks, FMI/PRT and the result readers need them); one of the two missing, SAVE ... LAST only
                  in a multi-step run, or no PRINT BUDGET -> INFO. exp_oc: no BUDGET record -> no .cbc; no
                  CONCENTRATION save -> a 0-byte .ucn.
  maw-skin        MAW CONDEQN SKIN: skin loss only, the formation (Thiem) loss to the cell is dropped, so the
                  well-bore head depends on the grid -> WARN (maw P2). bench3 HPK02 bare (73.2 / 66.8 / 61.6 L/s on
                  5 / 2.5 / 1.25 m cells; CUMULATIVE 58.1 / 58.0 / 58.0).
  wel-afr         WEL AUTO_FLOW_REDUCE: the prescribed rate can be cut -> INFO (bench3 HSP06 agent: 600 -> 60 m3/d).
  dsp-xt3d-off    (v2.7) DSP / CND XT3D_OFF in a 2-D or 3-D model (more than one cell in two directions) whose ALH !=
                  ATH1: the cross-dispersion terms of oblique flow are dropped -> WARN (gwt section 1). Step 2b: the
                  templates' xt3d_off reproduced HTR01 (+13 %), HTR02 (+18 %), MTR05 (-6 %) exactly.
  npf-angle-xt3d  (v2.7) NPF ANGLE1 off the grid axes with K22 != K (or ANGLE2 / ANGLE3 with anisotropic K) and no
                  XT3D: the rotated tensor loses its cross terms -> FAIL (gwf section 1). Step 2b MFL05 Haiku: +7 /
                  +34 % drawdown.
  list-persist    (v2.7) RCH / EVT / WEL rows only in a steady period 1 of a run with later
                  transient periods: they persist into every later period -> WARN (gwf section 1; step 2b HSP03 v25).
  Candidate (v2.7, $AGENT_FLOPY_CANDIDATES=ath2 or all; evaluated offline before it becomes the default): dsp-ath2
  as a FAIL.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shlex
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

SEC = {"SECONDS": 1.0, "MINUTES": 60.0, "HOURS": 3600.0, "DAYS": 86400.0, "YEARS": 31557600.0}
LEN = {"METERS": 1.0, "FEET": 3.28081, "CENTIMETERS": 100.0}
GRIDS = ("DIS6", "DISV6", "DISU6")


# ================================================================================================
# MF6 text input
# ================================================================================================
def _strip(line: str) -> str:
    return re.split(r"[#!]", line, maxsplit=1)[0].rstrip()


def _tok(line: str) -> list[str]:
    s = _strip(line).strip()
    if not s:
        return []
    if "'" in s or '"' in s:
        try:
            return [t for t in shlex.split(s, posix=True)]
        except ValueError:
            pass
    return s.replace(",", " ").split()


def _num(s):
    try:
        return float(s.replace("d", "e").replace("D", "e"))
    except (ValueError, AttributeError):
        return None


class Text:
    """BEGIN/END blocks of one MF6 input file: [(NAME, header tokens, raw lines)]."""

    def __init__(self, path: Path):
        self.path = Path(path)
        try:
            lines = self.path.read_text(errors="replace").splitlines()
        except OSError:
            lines = []
        self.blocks = []
        cur = None
        for l in lines:
            t = _strip(l).split()
            if t and t[0].upper() == "BEGIN" and len(t) > 1:
                cur = (t[1].upper(), t[2:], [])
                continue
            if t and t[0].upper() == "END" and cur is not None:
                self.blocks.append(cur)
                cur = None
                continue
            if cur is not None:
                cur[2].append(l)

    def block(self, name: str) -> list:
        return [b for b in self.blocks if b[0] == name.upper()]

    def rows(self, name: str) -> list[list[str]]:
        out = []
        for _, _, lines in self.block(name):
            out += [t for t in (_tok(l) for l in lines) if t]
        return out

    def options(self) -> dict:
        o = {}
        for t in self.rows("OPTIONS"):
            o.setdefault(t[0].upper(), t[1:])
        return o

    def aux(self) -> list[str]:
        out = []
        for t in self.rows("OPTIONS"):
            if t[0].upper() in ("AUXILIARY", "AUX"):
                out += [x.upper() for x in t[1:]]
        return out


@dataclass
class Grid:
    kind: str                       # DIS6, DISV6, DISU6
    nlay: int
    ncpl: int                       # cells per layer (DISU: nodes, nlay 1)
    nrow: int = 0
    ncol: int = 0
    top: np.ndarray | None = None   # (nodes,) cell top
    bot: np.ndarray | None = None   # (nodes,)
    idomain: np.ndarray | None = None
    length_units: str = "UNDEFINED"

    @property
    def nodes(self) -> int:
        return self.nlay * self.ncpl

    def ncid(self) -> int:
        return {"DIS6": 3, "DISV6": 2, "DISU6": 1}[self.kind]

    def node(self, cid) -> int | None:
        """0-based node of a 1-based cellid tuple."""
        try:
            c = [int(x) for x in cid]
        except ValueError:
            return None
        if self.kind == "DIS6":
            k, i, j = c
            return (k - 1) * self.ncpl + (i - 1) * self.ncol + (j - 1)
        if self.kind == "DISV6":
            k, j = c
            return (k - 1) * self.ncpl + (j - 1)
        return c[0] - 1

    def layer(self, node: int) -> int:
        return node // self.ncpl


def read_array(lines: list[str], i: int, n: int, ws: Path, layered: bool, nlay: int):
    """One MF6 array whose control record is lines[i] (CONSTANT, INTERNAL [FACTOR f], OPEN/CLOSE text).
    Returns (array or None, next line index). None: binary or unreadable (the rule then SKIPs)."""
    nl = nlay if layered else 1
    per = n // nl if nl else n
    parts, ok = [], True
    for _ in range(nl):
        while i < len(lines) and not _tok(lines[i]):
            i += 1
        if i >= len(lines):
            return None, i
        t = _tok(lines[i])
        up = [x.upper() for x in t]
        fac = _num(t[up.index("FACTOR") + 1]) if "FACTOR" in up and up.index("FACTOR") + 1 < len(t) else 1.0
        fac = 1.0 if fac is None else fac
        i += 1
        kind = up[0]
        if kind == "CONSTANT":
            v = _num(t[1]) if len(t) > 1 else None
            parts.append(np.full(per, v if v is not None else np.nan))
        elif kind == "INTERNAL":
            vals = []
            while len(vals) < per and i < len(lines):
                tt = _tok(lines[i])
                if tt and tt[0].upper() in ("CONSTANT", "INTERNAL", "OPEN/CLOSE", "END"):
                    break
                vals += [_num(x) for x in tt]
                i += 1
            vals = [np.nan if v is None else v for v in vals]
            if len(vals) < per:
                ok = False
                vals += [np.nan] * (per - len(vals))
            parts.append(np.array(vals[:per], float) * fac)
        elif kind in ("OPEN/CLOSE", "OPEN_CLOSE"):
            if "BINARY" in up or len(t) < 2:
                ok = False
                parts.append(np.full(per, np.nan))
                continue
            try:
                vals = [_num(x) for x in (ws / t[1]).read_text().replace(",", " ").split()]
                vals = [np.nan if v is None else v for v in vals][:per]
                vals += [np.nan] * (per - len(vals))
                parts.append(np.array(vals, float) * fac)
            except OSError:
                ok = False
                parts.append(np.full(per, np.nan))
        else:
            return None, i
    arr = np.concatenate(parts) if parts else None
    return (arr if ok else arr), i


def griddata(pkg_text: Text, names, grid: Grid | None, ws: Path, n2d: tuple = ()) -> dict:
    """{name: array} of 'name [LAYERED]' arrays in GRIDDATA (n2d: names with one value per column/cell2d)."""
    out = {}
    for _, _, lines in pkg_text.block("GRIDDATA"):
        i = 0
        while i < len(lines):
            t = _tok(lines[i])
            if t and t[0].lower() in names:
                nm = t[0].lower()
                lay = len(t) > 1 and t[1].upper() == "LAYERED"
                if grid is None:
                    out[nm] = None
                    i += 1
                    continue
                n = grid.ncpl if nm in n2d else grid.nodes
                arr, i = read_array(lines, i + 1, n, ws, lay and nm not in n2d, grid.nlay)
                out[nm] = arr
                continue
            i += 1
    return out


def period_rows(pkg_text: Text, ws: Path) -> dict:
    """{iper (1-based): [token rows]} of PERIOD blocks (list input; OPEN/CLOSE lines are expanded)."""
    out = {}
    for _, hdr, lines in pkg_text.block("PERIOD"):
        if not hdr:
            continue
        try:
            kper = int(hdr[0])
        except ValueError:
            continue
        rows = []
        for l in lines:
            t = _tok(l)
            if not t:
                continue
            if t[0].upper() in ("OPEN/CLOSE", "OPEN_CLOSE") and len(t) > 1:
                try:
                    rows += [x for x in (_tok(y) for y in (ws / t[1]).read_text().splitlines()) if x]
                except OSError:
                    pass
                continue
            rows.append(t)
        out[kper] = rows
    return out


# ================================================================================================
# simulation layout
# ================================================================================================
@dataclass
class Pkg:
    ftype: str
    path: Path
    pname: str
    _text: Text | None = None

    @property
    def text(self) -> Text:
        if self._text is None:
            self._text = Text(self.path)
        return self._text


@dataclass
class Model:
    mtype: str
    name: str
    nam: Path
    packages: list
    sim: "Sim" = None
    _grid: Grid | None = None

    def pkgs(self, *ftypes) -> list:
        return [p for p in self.packages if p.ftype in {f.upper() for f in ftypes}]

    def pkg(self, ftype):
        p = self.pkgs(ftype)
        return p[0] if p else None

    @property
    def ws(self) -> Path:
        return self.nam.parent

    @property
    def grid(self) -> Grid | None:
        if self._grid is None:
            self._grid = read_grid(self)
        return self._grid

    def lst(self) -> Path | None:
        o = Text(self.nam).options()
        f = o.get("LIST")
        p = self.ws / f[0] if f else self.ws / f"{self.name}.lst"
        return p if p.exists() else None


@dataclass
class Sim:
    ws: Path
    models: dict = field(default_factory=dict)
    exchanges: list = field(default_factory=list)     # (etype, file, m1, m2)
    tdis: dict = field(default_factory=dict)

    def coupled(self, gwf: Model, mtype: str) -> list:
        me = gwf.name.upper()
        return [self.models[m2] for et, _, m1, m2 in self.exchanges
                if et == f"GWF6-{mtype}" and m1 == me and m2 in self.models]

    def flow_of(self, m: Model) -> Model | None:
        for et, _, m1, m2 in self.exchanges:
            if et == f"GWF6-{m.mtype}" and m2 == m.name.upper() and m1 in self.models:
                return self.models[m1]
        return None


def read_grid(m: Model) -> Grid | None:
    p = next((x for x in m.packages if x.ftype in GRIDS), None)
    if p is None:
        return None
    t = p.text
    dims = {r[0].upper(): r[1] for r in t.rows("DIMENSIONS") if len(r) > 1}
    lu = (t.options().get("LENGTH_UNITS") or ["UNDEFINED"])[0].upper()
    try:
        if p.ftype == "DIS6":
            nl, nr, nc = int(dims["NLAY"]), int(dims["NROW"]), int(dims["NCOL"])
            g = Grid("DIS6", nl, nr * nc, nr, nc, length_units=lu)
        elif p.ftype == "DISV6":
            g = Grid("DISV6", int(dims["NLAY"]), int(dims["NCPL"]), length_units=lu)
        else:
            g = Grid("DISU6", 1, int(dims["NODES"]), length_units=lu)
    except (KeyError, ValueError):
        return None
    if g.kind == "DISU6":
        a = griddata(t, ("top", "bot", "idomain"), g, m.ws)
        g.top, g.bot = a.get("top"), a.get("bot")
    else:
        a = griddata(t, ("top", "botm", "idomain"), g, m.ws, n2d=("top",))
        top2, botm = a.get("top"), a.get("botm")
        if top2 is not None and botm is not None:
            g.bot = botm
            g.top = np.concatenate([top2, botm[:-g.ncpl]]) if g.nlay > 1 else top2.copy()
    g.idomain = a.get("idomain")
    return g


def load_sim(ws: Path) -> Sim:
    nam = Text(ws / "mfsim.nam")
    sim = Sim(ws)
    for r in nam.rows("MODELS"):
        if len(r) < 2:
            continue
        mtype, mfile = r[0].upper(), r[1]
        mname = r[2] if len(r) > 2 else Path(mfile).stem
        mt = Text(ws / mfile)
        pk, cnt = [], {}
        for x in mt.rows("PACKAGES"):
            if len(x) < 2:
                continue
            ft = x[0].upper()
            cnt[ft] = cnt.get(ft, 0) + 1
            pn = (x[2] if len(x) > 2 else f"{ft[:-1] if ft.endswith('6') else ft}-{cnt[ft]}").upper()
            pk.append(Pkg(ft, ws / x[1], pn))
        sim.models[mname.upper()] = Model(mtype, mname, ws / mfile, pk, sim)
    sim.exchanges = [(t[0].upper(), t[1], t[2].upper(), t[3].upper()) for t in nam.rows("EXCHANGES") if len(t) >= 4]
    for r in nam.rows("TIMING"):
        if len(r) >= 2 and r[0].upper() == "TDIS6":
            td = Text(ws / r[1])
            per = [[_num(x) for x in row[:3]] for row in td.rows("PERIODDATA")]
            sim.tdis = {"units": (td.options().get("TIME_UNITS") or ["UNDEFINED"])[0].upper(), "periods": per,
                        "file": ws / r[1]}
    return sim


def find_sims(root: Path, depth: int = 3) -> list[Path]:
    out = []

    def walk(d: Path, level: int):
        if (d / "mfsim.nam").is_file():
            out.append(d)
        if level >= depth:
            return
        try:
            subs = sorted(p for p in d.iterdir() if p.is_dir() and not p.name.startswith((".", "__")))
        except OSError:
            return
        for s in subs:
            walk(s, level + 1)

    walk(root, 0)
    return out


# ================================================================================================
# outputs used to condition some rules (optional)
# ================================================================================================
def lst_budgets(lst: Path | None, kind: str = "VOLUME") -> list[dict]:
    """IN rates by package name ({PNAME: rate}, plus '_TOTAL_IN') of every '<kind> BUDGET FOR ENTIRE MODEL' table."""
    if lst is None:
        return []
    try:
        txt = lst.read_text(errors="replace")
    except OSError:
        return []
    out = []
    for m in re.finditer(rf"{kind} BUDGET FOR ENTIRE MODEL", txt):
        blk = txt[m.end(): m.end() + 20000]
        e = blk.find("TOTAL IN")
        if e < 0:
            continue
        d = {}
        for line in blk[:e].splitlines():
            mm = re.match(r"\s*(\S+)\s*=\s*[-+0-9.Ee]+\s+\S+\s*=\s*([-+0-9.Ee]+)\s+(\S+)", line)
            if mm:
                v = _num(mm.group(2))
                d[mm.group(3).upper()] = d.get(mm.group(3).upper(), 0.0) + (v or 0.0)
        tin = re.search(r"TOTAL IN =\s*[-+0-9.Ee]+\s+TOTAL IN =\s*([-+0-9.Ee]+)", blk)
        d["_TOTAL_IN"] = _num(tin.group(1)) if tin else sum(d.values())
        out.append(d)
    return out


def oc_file(m: Model, key: str) -> Path | None:
    p = m.pkg("OC6")
    if p is None:
        return None
    for r in p.text.rows("OPTIONS"):
        if len(r) >= 3 and r[0].upper() == key.upper() and r[1].upper() == "FILEOUT":
            f = m.ws / r[2]
            return f if f.exists() and f.stat().st_size > 0 else None
    return None


def head_extremes(m: Model):
    """(min over saved times, last) heads by node, or None (no head file / unreadable)."""
    f = oc_file(m, "HEAD")
    if f is None or m.grid is None or f.stat().st_size > 2e9:          # very large files: not worth the time
        return None
    try:
        import flopy
        hf = flopy.utils.HeadFile(str(f), precision="double")
        times = hf.get_times()
        sel = times if len(times) <= 60 else [times[k] for k in np.linspace(0, len(times) - 1, 60).astype(int)]
        hmin = None
        for t in sel:
            h = np.asarray(hf.get_data(totim=t), float).ravel()
            h = np.where(np.abs(h) > 1e29, -np.inf, h)          # HDRY: the cell went dry (below its top)
            hmin = h if hmin is None else np.minimum(hmin, h)
        last = np.asarray(hf.get_data(totim=times[-1]), float).ravel()
        if hmin.size != m.grid.nodes:
            return None
        return hmin, last
    except Exception:          # noqa: BLE001  an unreadable output never breaks the audit
        return None


# ================================================================================================
# findings
# ================================================================================================
@dataclass
class Finding:
    tag: str
    rule: str
    where: str
    text: str

    def line(self) -> str:
        return f"[{self.tag}] {self.rule} {self.where}: {self.text}"


class Audit:
    def __init__(self):
        self.found: list[Finding] = []

    def add(self, tag, rule, where, text):
        self.found.append(Finding(tag, rule, where, text))


def _w(m: Model, p: Pkg | None = None) -> str:
    return f"{m.name}" + (f"/{p.pname}" if p is not None else "")


def _fmt(x) -> str:
    return f"{x:.4g}" if isinstance(x, (float, np.floating)) else str(x)


def _rng(a) -> str:
    a = np.asarray(a, float)
    a = a[np.isfinite(a)]
    if a.size == 0:
        return "?"
    lo, hi = float(a.min()), float(a.max())
    return _fmt(lo) if np.isclose(lo, hi, rtol=1e-9, atol=0) else f"{_fmt(lo)}..{_fmt(hi)}"


def _active(m: Model) -> np.ndarray | None:
    g = m.grid
    if g is None:
        return None
    if g.idomain is None:
        return np.ones(g.nodes, bool)
    return np.asarray(g.idomain) > 0


# ================================================================================================
# rules
# ================================================================================================
def rule_dsp_ath2(a: Audit, m: Model):
    for p in m.pkgs("DSP6", "CND6"):
        d = griddata(p.text, ("alh", "alv", "ath1", "ath2", "atv"), m.grid, m.ws)
        skill = "gwt P12" if m.mtype == "GWT6" else "gwe P18"
        if "atv" not in d or "ath1" not in d:
            continue
        ath1, atv = d["ath1"], d["atv"]
        ath2 = d.get("ath2")
        if ath1 is None or atv is None:
            a.add("SKIP", "dsp-ath2", _w(m, p), "ATH1/ATV arrays unreadable (binary or external)")
            continue
        eff2 = ath1 if ath2 is None else ath2
        differs = ~np.isclose(atv, ath1, rtol=1e-6, atol=0)
        same2 = np.isclose(eff2, ath1, rtol=1e-6, atol=0)
        if np.any(differs & same2):
            how = "not set, so MF6 uses ATH2 = ATH1" if ath2 is None else "set equal to ATH1"
            a.add("FAIL" if "ath2" in candidates() else "WARN", "dsp-ath2", _w(m, p),
                  f"ATH2 {how} = {_rng(eff2)} m while ATV = {_rng(atv)} m. ATH2 is the vertical spreading of "
                  f"HORIZONTAL flow; ATV acts only where flow is vertical. If {_rng(atv)} m is the 'vertical "
                  f"transverse dispersivity' of a plume that moves horizontally, set ath2 = {_rng(atv)} (and keep "
                  f"atv) ({skill}; exp_dsp_ath2: C 5 m above the source 0.324 vs 0.150)")


def _sto_blocks(sto: Pkg) -> list:
    """[(iper, [keywords])] of the STO PERIOD blocks, sorted."""
    blocks = []
    for _, hdr, lines in sto.text.block("PERIOD"):
        kw = [t[0].upper() for t in (_tok(l) for l in lines) if t]
        try:
            blocks.append((int(hdr[0]), kw))
        except (ValueError, IndexError):
            pass
    return sorted(blocks)


def _transient_info(m: Model):
    """(any transient period, period-1 transient, how period 1 was decided). MF6 starts TRANSIENT (ISS = 0) and a
    PERIOD block changes the state only with a STEADY-STATE or TRANSIENT keyword (exp_sto)."""
    sto = m.pkg("STO6")
    if sto is None:
        return False, False, "no STO"
    blocks = _sto_blocks(sto)
    nper = len(m.sim.tdis.get("periods") or [1])
    state, p1, how, anyt = "TRANSIENT", None, "", False
    bi = 0
    for kper in range(1, nper + 1):
        while bi < len(blocks) and blocks[bi][0] == kper:
            if "STEADY-STATE" in blocks[bi][1]:
                state = "STEADY"
            if "TRANSIENT" in blocks[bi][1]:
                state = "TRANSIENT"
            bi += 1
        if kper == 1:
            p1 = state
            how = "explicit" if blocks and blocks[0][0] == 1 and blocks[0][1] else (
                "no PERIOD block" if not blocks else "an empty PERIOD 1 block" if blocks[0][0] == 1
                else f"first PERIOD block is {blocks[0][0]}")
        anyt = anyt or state == "TRANSIENT"
    return anyt, p1 == "TRANSIENT", how


def rule_sto(a: Audit, m: Model):
    sto = m.pkg("STO6")
    if sto is None:
        return
    anyt, p1t, how = _transient_info(m)
    per = m.sim.tdis.get("periods") or []
    nstp1 = int(per[0][1]) if per and per[0][1] else 1
    empty = [k for k, kw in _sto_blocks(sto) if not kw]
    ev = ("gwf P18; exp_sto: transient={0: False}, no PERIOD block and 'PERIOD 2 TRANSIENT' only all gave the "
          "transient 0.0096 m instead of the steady 0.925 m")
    if empty:
        a.add("FAIL", "sto-transient", _w(m, sto),
              f"empty STO PERIOD block{'s' if len(empty) > 1 else ''} {', '.join(map(str, empty))}: an empty block "
              "changes nothing, so the period keeps the previous state (period 1: TRANSIENT, the MF6 default). This is "
              "what flopy writes for transient={k: False}; that does NOT make a period steady. Write "
              f"steady_state={{{empty[0] - 1}: True}} (and transient={{k: True}} where storage should act) ({ev}; "
              "bench3: 9 haiku_agent runs with transient={0: False}, all wrong)")
    elif how != "explicit":
        txt = (f"period 1 has no STEADY-STATE/TRANSIENT keyword ({how}): MF6 runs it TRANSIENT (default). If period "
               f"1 is meant to be steady, write steady_state={{0: True}} ({ev})")
        if how.startswith("first PERIOD block") or nstp1 == 1:
            a.add("WARN", "sto-transient", _w(m, sto), txt + (" -- a single 1-step first period looks steady"
                                                               if how == "no PERIOD block" else ""))
        else:
            a.add("INFO", "sto-transient", _w(m, sto), txt)
    if not anyt or m.grid is None:
        return
    g = m.grid
    d = griddata(sto.text, ("iconvert", "ss", "sy"), g, m.ws)
    npf = m.pkg("NPF6")
    ict = griddata(npf.text, ("icelltype",), g, m.ws).get("icelltype") if npf else None
    act = _active(m)
    icv = d.get("iconvert")
    if icv is None:
        icv = np.zeros(g.nodes)
    if ict is None:
        ict = np.zeros(g.nodes)
    he = None
    # --- iconvert vs icelltype
    conv_npf = (ict != 0) & (icv == 0) & act
    if np.any(conv_npf):
        sy = d.get("sy")
        he = head_extremes(m)
        below = None
        if he is not None and g.top is not None:
            below = conv_npf & (he[0] < g.top - 1e-6)
        n = int(conv_npf.sum())
        base = (f"{n} cells convertible in NPF (ICELLTYPE != 0) but ICONVERT 0 in STO "
                f"(the flopy and MF6 default): their storage stays confined SS*b and "
                f"SY ({_rng(sy[conv_npf]) if sy is not None else '?'}) is never used. Set iconvert=1 where the "
                "water table can be in the cell (gwf P2; exp_sto: drawdown after 1 d 0.877 vs 0.0096 m)")
        if below is not None and below.any():
            a.add("FAIL", "sto-iconvert", _w(m, sto),
                  f"{base}; the head fell below the cell top in {int(below.sum())} of them")
        elif below is not None:
            a.add("INFO", "sto-iconvert", _w(m, sto), base + "; the head stayed above the cell top (no effect here)")
        else:
            a.add("WARN", "sto-iconvert", _w(m, sto), base + " (no head file: cannot tell if it mattered)")
    conv_sto = (ict == 0) & (icv != 0) & act
    if np.any(conv_sto):
        he = he if he is not None else head_extremes(m)
        below = conv_sto & (he[0] < g.top - 1e-6) if he is not None and g.top is not None else None
        txt = (f"{int(conv_sto.sum())} cells with ICONVERT != 0 but ICELLTYPE 0: storage switches to SY when the "
               "head drops below the top while the transmissivity stays constant (a MODFLOW-2005 LAYCON 2 "
               "layer). If the layer is unconfined set icelltype=1 too (exp_sto: day-30 drawdown 0.395 vs 0.459 m)")
        a.add("WARN" if below is not None and below.any() else "INFO", "sto-iconvert", _w(m, sto),
              txt + ("" if below is None else f"; head below top in {int(below.sum())} of them"))
    # --- storage magnitude (confined cells)
    ss = d.get("ss")
    if ss is None or g.top is None or g.bot is None:
        return
    sc = "STORAGECOEFFICIENT" in sto.text.options()
    thk = np.maximum(g.top - g.bot, 0.0)
    conf = act & (icv == 0) & (thk > 0)
    if not conf.any():
        return
    S = ss if sc else ss * thk
    Ss = ss / np.where(thk > 0, thk, np.nan) if sc else ss
    lay = [g.layer(n) for n in np.nonzero(conf)[0]]
    summ = []
    for k in sorted(set(lay)):
        sel = conf & (np.arange(g.nodes) // g.ncpl == k)
        summ.append(f"L{k + 1}: SS {_rng(Ss[sel])} 1/m, b {_rng(thk[sel])} m, S {_rng(S[sel])}")
    a.add("INFO", "sto-ss", _w(m, sto), ("STORAGECOEFFICIENT: SS holds S. " if sc else "") + "; ".join(summ[:6]) +
          (" ..." if len(summ) > 6 else ""))
    if not sc:
        bad = conf & ((S > 5e-3) | (Ss >= 1e-3))
        if bad.any():
            k = g.layer(int(np.nonzero(bad)[0][0]))
            sel = bad & (np.arange(g.nodes) // g.ncpl == k)
            a.add("WARN", "sto-ss", _w(m, sto),
                  f"confined storage S = SS*b = {_rng(S[sel])} (SS {_rng(ss[sel])} 1/m, b {_rng(thk[sel])} m, layer "
                  f"{k + 1}) is above the usual confined range 5e-5..5e-3: if {_rng(ss[sel])} is a storativity S, "
                  f"enter SS = S/b = {_rng(ss[sel] / thk[sel])} or STORAGECOEFFICIENT (gwf P17; exp_sto: SS = S "
                  "halved the Theis drawdown, 0.977 vs 2.040 m at 1 d)")
    else:
        bad = conf & (S < 1e-6) & (S > 0)
        if bad.any():
            a.add("WARN", "sto-ss", _w(m, sto),
                  f"STORAGECOEFFICIENT with S = {_rng(S[bad])}: below 1e-6, a specific storage typed as S? "
                  "(gwf P17)")


# ---------------------------------------------------------------- SSM
FLOW_IN = ("CHD6", "GHB6", "RIV6", "WEL6", "RCH6", "MAW6", "SFR6", "LAK6", "UZF6", "CHDG6", "GHBG6", "RIVG6",
           "WELG6", "DRN6", "EVT6", "DRNG6")
APT = {"GWT6": ("SFT6", "LKT6", "MWT6", "UZT6"), "GWE6": ("SFE6", "LKE6", "MWE6", "UZE6")}


def _ssm_entries(t: Model) -> dict:
    """{flow pname: (how, aux name or None)} handled by SSM or an advanced transport package of t."""
    out = {}
    ssm = t.pkg("SSM6")
    if ssm is not None:
        for r in ssm.text.rows("SOURCES"):
            if r:
                out[r[0].upper()] = ("SSM " + (r[1].upper() if len(r) > 1 else ""), r[2].upper() if len(r) > 2 else None)
        for r in ssm.text.rows("FILEINPUT"):
            if r:
                out[r[0].upper()] = ("SPC", None)
    for p in t.pkgs(*APT[t.mtype]):
        o = p.text.options()
        fp = o.get("FLOW_PACKAGE_NAME")
        out[(fp[0] if fp else p.pname).upper()] = (p.ftype[:-1], None)
    return out


def _input_inflow(gwf: Model, p: Pkg) -> bool | None:
    """From the input only: can package p bring water in? True / False for WEL and RCH (a positive rate in any
    period), None (depends on heads) for the others."""
    g = gwf.grid
    if g is None:
        return None
    if p.ftype in ("WEL6", "RCH6"):
        if "READASARRAYS" in p.text.options():
            for _, _, lines in p.text.block("PERIOD"):
                i = 0
                while i < len(lines):
                    tt = _tok(lines[i])
                    if tt and tt[0].lower() == "recharge":
                        arr, i = read_array(lines, i + 1, g.ncpl, gwf.ws, False, 1)
                        if arr is None or np.nanmax(arr) > 0:
                            return True
                        continue
                    i += 1
            return False
        nc = g.ncid()
        for rows in period_rows(p.text, gwf.ws).values():
            for r in rows:
                v = _num(r[nc]) if len(r) > nc else None
                if v is None or v > 0:                     # a time-series name counts as possible inflow
                    return True
        return False
    return None


def rule_ssm(a: Audit, gwf: Model):
    trans = gwf.sim.coupled(gwf, "GWT6") + gwf.sim.coupled(gwf, "GWE6")
    entries = {t.name: _ssm_entries(t) for t in trans}
    buds = lst_budgets(gwf.lst())
    for t in trans:
        handled = entries[t.name]
        what = "C = 0" if t.mtype == "GWT6" else "T = 0 C"
        quant = "concentration" if t.mtype == "GWT6" else "temperature"
        ic = None
        icp = t.pkg("IC6")
        if icp is not None and t.grid is not None:
            ic = griddata(icp.text, ("strt",), t.grid, t.ws).get("strt")
        icmax = float(np.nanmax(ic)) if ic is not None and ic.size else 0.0
        skill = "gwt P1" if t.mtype == "GWT6" else "gwe P2"
        for p in gwf.packages:
            if p.ftype not in FLOW_IN or p.pname in handled or p.ftype in ("DRN6", "DRNG6", "EVT6"):
                continue                                   # handled, or outflow only
            share = None
            if buds:
                share = max(((b.get(p.pname, 0.0) / b["_TOTAL_IN"]) if b.get("_TOTAL_IN") else 0.0) for b in buds)
                if share <= 1e-3:
                    continue
            elif _input_inflow(gwf, p) is False:
                continue
            # aux columns this package carries that no other transport model uses for it
            used = {e[p.pname][1] for n, e in entries.items() if n != t.name and p.pname in e and e[p.pname][1]}
            spare = [x for x in p.text.aux() if x not in used and x not in ("IFLOWFACE", "DENSITY", "VISCOSITY")]
            sh = f"{100 * share:.1f} % of the GWF inflow" if share is not None else "inflow possible (no budget table)"
            base = (f"{p.ftype[:-1]} package {p.pname} ({sh}) is not in {t.name}'s SSM nor in an advanced transport "
                    f"package: its water enters at {what}, with no MF6 message")
            ev = f"({skill}; exp_ssm: RCH left out: C 3.37 -> 0.39, GWE 10.09 -> 5.62 C; bench3 ETR06)"
            if spare:
                a.add("FAIL", "ssm-missing", _w(t),
                      f"{base}, although it carries the auxiliary {'/'.join(spare)}. Add (\"{p.pname}\", \"AUX\", "
                      f"\"{spare[0]}\") to SSM {ev}")
                continue
            fix = (f"If that water carries {quant}, give {p.pname} an auxiliary and add (\"{p.pname}\", \"AUX\", "
                   f"aux) to SSM; if it is clean, say so {ev}")
            big = share is None or share >= 0.05
            if icmax > 0 and big:
                tag = "FAIL" if t.mtype == "GWE6" else "WARN"
                a.add(tag, "ssm-missing", _w(t), f"{base} while the initial {quant} is up to {icmax:.4g}. {fix}")
            else:
                a.add("INFO", "ssm-missing", _w(t), f"{base} (initial {quant} {_fmt(icmax)}: clean inflow "
                      f"assumed?). {fix}")
        _ssm_ledger(a, gwf, t, handled, ic)


def _pkg_aux_by_node(gwf: Model, p: Pkg, aux: str, kper: int) -> dict:
    """{node: aux value} of the rows active in stress period kper (list input only)."""
    g = gwf.grid
    names = p.text.aux()
    if g is None or aux.upper() not in names:
        return {}
    rows = period_rows(p.text, gwf.ws)
    ks = [k for k in sorted(rows) if k <= kper]
    if not ks:
        return {}
    nc = g.ncid()
    nval = {"CHD6": 1, "WEL6": 1, "RCH6": 1, "GHB6": 2, "RIV6": 3, "DRN6": 2}.get(p.ftype)
    if nval is None:
        return {}
    out = {}
    j = names.index(aux.upper())
    for r in rows[ks[-1]]:
        if len(r) < nc + nval + j + 1:
            continue
        n = g.node(r[:nc])
        v = _num(r[nc + nval + j])
        if n is not None and v is not None:
            out[n] = v
    return out


def _ssm_ledger(a: Audit, gwf: Model, t: Model, handled: dict, ic):
    """Share of the GWF inflow that enters at aux C = 0 into cells whose transport IC is > 0 (HTR07)."""
    cbc = oc_file(gwf, "BUDGET")
    if cbc is None or ic is None or gwf.grid is None or cbc.stat().st_size > 1e9:
        return
    try:
        import flopy
        cb = flopy.utils.CellBudgetFile(str(cbc), precision="double")
        kstpkper = cb.get_kstpkper()[-1]
        texts = [x.decode().strip().upper() if isinstance(x, bytes) else str(x).strip().upper()
                 for x in cb.get_unique_record_names()]
    except Exception:          # noqa: BLE001
        return
    total_in, zero_in, parts = 0.0, 0.0, []
    for p in gwf.packages:
        if p.ftype not in ("CHD6", "GHB6", "RIV6"):
            continue
        tx = p.ftype[:-1]
        if tx not in texts:
            continue
        try:
            recs = cb.get_data(text=tx, kstpkper=kstpkper, full3D=False)
        except Exception:      # noqa: BLE001
            continue
        rec = [r for r in recs if not hasattr(r, "dtype") or "q" in (r.dtype.names or ())]
        q_in = 0.0
        zq = 0.0
        hv = handled.get(p.pname)
        auxv = _pkg_aux_by_node(gwf, p, hv[1], kstpkper[1] + 1) if hv and hv[1] else {}
        if not any(v > 0 for v in auxv.values()):
            auxv = {}          # all inflow at 0 (a fresh / clean boundary): deliberate; only mixed packages count
        for r in rec:
            if not hasattr(r, "dtype") or r.dtype.names is None:
                continue
            for node, q in zip(r["node"], r["q"]):
                if q <= 0:
                    continue
                q_in += q
                n = int(node) - 1
                if auxv and auxv.get(n, None) == 0.0 and 0 <= n < ic.size and ic[n] > 0:
                    zq += q
        total_in += q_in
        if zq > 0:
            parts.append((p.pname, zq))
        zero_in += zq
    if total_in <= 0:
        return
    for pn, zq in parts:
        if zq / total_in >= 0.10:
            a.add("WARN", "ssm-ledger", _w(t),
                  f"{100 * zq / total_in:.0f} % of the boundary inflow enters through {pn} cells whose SSM aux "
                  f"value is 0 (other {pn} cells carry > 0) while the initial "
                  f"{'concentration' if t.mtype == 'GWT6' else 'temperature'} there "
                  f"is > 0: an outlet that became an inlet (wells nearby, reversed gradient)? Set that inflow "
                  "value on purpose and state it (gwt P13; bench3 HTR07: east CHD 40 % of the pumped water, "
                  "12.47 vs 17.81 mg/L)")


# ---------------------------------------------------------------- PRT
FACE_PKGS = ("RCH6", "RIV6", "GHB6", "UZF6", "SFR6", "LAK6", "RIVG6", "GHBG6", "EVT6", "DRN6")


def _flow_for_prt(prt: Model) -> Model | None:
    f = prt.sim.flow_of(prt)
    if f is not None:
        return f
    for p in prt.pkgs("FMI6"):
        for r in p.text.rows("PACKAGEDATA"):
            if len(r) >= 3 and r[0].upper() in ("GWFBUDGET", "GWFHEAD"):
                fp = (prt.ws / r[2]).resolve()
                if (fp.parent / "mfsim.nam").exists():
                    fs = load_sim(fp.parent)
                    gw = [m for m in fs.models.values() if m.mtype == "GWF6"]
                    hit = [m for m in gw if m.name.upper() == fp.stem.upper()]
                    return (hit or gw or [None])[0]
    return None


def _face_cells(gwf: Model) -> dict:
    """{node: [(ftype, pname, has IFLOWFACE)]} of boundary packages that can sit on a cell face."""
    g = gwf.grid
    out = {}
    if g is None:
        return out
    for p in gwf.pkgs(*FACE_PKGS):
        aux = p.text.aux()
        has = "IFLOWFACE" in aux
        nodes = set()
        o = p.text.options()
        if p.ftype in ("RCH6", "EVT6") and "READASARRAYS" in o:
            rows = {}
            for _, hdr, lines in p.text.block("PERIOD"):
                rows = lines
            irch = None
            i = 0
            while i < len(rows):
                tt = _tok(rows[i])
                if tt and tt[0].lower() in ("irch", "ievt"):
                    irch, i = read_array(rows, i + 1, g.ncpl, gwf.ws, False, 1)
                    continue
                i += 1
            lay = np.ones(g.ncpl, int) if irch is None else np.nan_to_num(irch, nan=1).astype(int)
            nodes = {(int(l) - 1) * g.ncpl + c for c, l in enumerate(lay) if l >= 1}
        elif p.ftype in ("UZF6", "SFR6", "LAK6"):
            blk = "PACKAGEDATA" if p.ftype in ("UZF6", "SFR6") else "CONNECTIONDATA"
            nc = g.ncid()
            off = 1 if p.ftype in ("UZF6", "SFR6") else 2
            for r in p.text.rows(blk):
                if len(r) >= off + nc and not r[off].upper().startswith("NONE"):
                    n = g.node(r[off:off + nc])
                    if n is not None:
                        nodes.add(n)
        else:
            nc = g.ncid()
            for rows in period_rows(p.text, gwf.ws).values():
                for r in rows:
                    if len(r) >= nc:
                        n = g.node(r[:nc])
                        if n is not None:
                            nodes.add(n)
        for n in nodes:
            out.setdefault(n, []).append((p.ftype[:-1], p.pname, has))
    return out


def rule_prt(a: Audit, prt: Model):
    gwf = _flow_for_prt(prt)
    g = prt.grid
    if gwf is None or g is None or gwf.grid is None:
        a.add("SKIP", "prt-iflowface", _w(prt), "flow model not found (FMI path) or grid unreadable")
        return
    faces = _face_cells(gwf)
    if not faces:
        return
    he = head_extremes(gwf)
    npf = gwf.pkg("NPF6")
    ict = griddata(npf.text, ("icelltype",), gwf.grid, gwf.ws).get("icelltype") if npf else None
    nc = g.ncid()
    act = _active(prt) if prt.grid is not None else None

    def below(n: int) -> bool | None:
        """An active cell under node n (the particle can leave the release cell vertically)? None: DISU."""
        if g.kind == "DISU6":
            return None
        k = g.layer(n)
        return any(act is None or act[n + d * g.ncpl] for d in range(1, g.nlay - k))

    for p in prt.pkgs("PRP6"):
        local = "LOCAL_Z" in p.text.options()
        top_hits, near_hits, pk_hit, single = 0, 0, {}, 0
        nrel = 0
        for r in p.text.rows("PACKAGEDATA"):
            if len(r) < 1 + nc + 3:
                continue
            nrel += 1
            n = g.node(r[1:1 + nc])
            z = _num(r[1 + nc + 2])
            if n is None or z is None or n not in faces:
                continue
            bad = [(ft, pn) for ft, pn, has in faces[n] if not has]
            if not bad:
                continue
            if local:
                at_top, near = z >= 0.999, z >= 0.9
            else:
                top, bot = float(g.top[n]), float(g.bot[n])
                wt = top
                if he is not None and ict is not None and ict[n] != 0:
                    if abs(float(he[1][n])) > 1e29:
                        continue                         # dry / inactive cell: nothing is released there
                    wt = min(top, float(he[1][n]))
                sat = max(wt - bot, 1e-9)
                at_top = z >= wt - 1e-3 * sat
                near = z >= wt - 0.1 * sat
            if not (at_top or near):
                continue
            if below(n) is False:
                single += 1                     # one active layer: z cannot change the path (exp: 29/29 either way)
                continue
            if at_top and below(n) is not None:
                top_hits += 1
            else:
                near_hits += 1
            for ft, pn in bad:
                pk_hit[pn] = ft
        if single and not (top_hits or near_hits):
            pks = ", ".join(sorted({ft for v in faces.values() for ft, _, has in v if not has}))
            a.add("INFO", "prt-iflowface", _w(prt, p),
                  f"{single} release points at the top of cells fed by {pks} without IFLOWFACE, but no active layer "
                  "lies below them: in one layer the release depth does not change the path (exp_prt_iflowface "
                  "rch_1layer: 29/29 captured, 12 506 d with or without IFLOWFACE, z_local 1.0 or 0.5)")
            continue
        if not (top_hits or near_hits):
            if any(not has for v in faces.values() for _, _, has in v):
                a.add("INFO", "prt-iflowface", _w(prt, p),
                      "GWF " + ", ".join(sorted({f"{ft} {pn}" for v in faces.values() for ft, pn, has in v
                                                 if not has})) + " has no IFLOWFACE auxiliary: PRT spreads that "
                      "flow through the cell volume (MODPATH puts recharge on the top face); releases here are not "
                      "on such faces")
            continue
        pk = ", ".join(f"{ft} {pn}" for pn, ft in sorted(pk_hit.items()))
        fix = (f"add auxiliary=['IFLOWFACE'] with value -1 (top face) to {pk} so its water enters through the "
               "top face (prt P17; exp_prt_iflowface: 29/29 vs 0/29 particles captured, median 12 526 vs 36 482 d; "
               "bench3 HPT02, HPT05)")
        if top_hits:
            a.add("FAIL", "prt-iflowface", _w(prt, p),
                  f"{top_hits} of {nrel} release points sit on the top face / water table of cells fed by {pk} "
                  f"without IFLOWFACE: PRT treats that flow as a source spread through the cell, so the vertical "
                  f"velocity at the release point is 0 and the path is set by round-off. Fix: {fix}")
        if near_hits:
            a.add("WARN", "prt-iflowface", _w(prt, p),
                  f"{near_hits} of {nrel} release points are at or within 10 % of the saturated thickness below the "
                  f"top of cells fed by {pk} without IFLOWFACE{' (DISU: layers not checked)' if g.kind == 'DISU6' else ''}"
                  ": the result depends on the exact release depth "
                  f"(0.99 vs 1.0: 10/29 vs 0/29 captured). Fix: {fix}")


# ---------------------------------------------------------------- LAK / SFR units
def rule_lak_sfr_units(a: Audit, m: Model):
    tu = m.sim.tdis.get("units", "UNDEFINED")
    lu = m.grid.length_units if m.grid is not None else "UNDEFINED"
    for p in m.pkgs("LAK6", "SFR6"):
        o = p.text.options()
        tc = _num(o["TIME_CONVERSION"][0]) if "TIME_CONVERSION" in o and o["TIME_CONVERSION"] else None
        lc = _num(o["LENGTH_CONVERSION"][0]) if "LENGTH_CONVERSION" in o and o["LENGTH_CONVERSION"] else None
        uc = _num(o["UNIT_CONVERSION"][0]) if "UNIT_CONVERSION" in o and o["UNIT_CONVERSION"] else None
        if p.ftype == "LAK6":
            types = sorted({r[3].upper() for r in p.text.rows("OUTLETS") if len(r) > 3})
            uses = [x for x in types if x in ("WEIR", "MANNING")]
            if not uses:
                continue
            what = f"LAK {'/'.join(uses)} outlet"
            skill = "lak P11"
        else:
            what, skill = "SFR Manning depth", "sfr P1"
            uses = ["MANNING"]
            nc = m.grid.ncid() if m.grid is not None else 3
            rhk = []
            for r in p.text.rows("PACKAGEDATA"):
                off = 2 if len(r) > 1 and r[1].upper() == "NONE" else 1 + nc
                if len(r) > off + 5:
                    rhk.append(_num(r[off + 5]))
            sealed = bool(rhk) and all(v is not None and v == 0 for v in rhk)
        if p.ftype == "SFR6" and uc is not None and tc is None and lc is None:
            want = SEC.get(tu, None)
            conv = uc
            msg = f"UNIT_CONVERSION {uc:g} (deprecated)"
            if want is not None and lu in LEN:
                need = want * (1.486 if lu == "FEET" else 1.0)     # mf6io: 1.0 m3/s, 1.486 ft3/s, x 86400 for days
                if not np.isclose(conv, need, rtol=2e-3):
                    a.add("FAIL", "lak-sfr-units", _w(m, p), f"{what}: {msg} but TDIS {tu}, DIS {lu} need {need:g} "
                          f"({skill})")
            continue
        tcv = 1.0 if tc is None else tc
        lcv = 1.0 if lc is None else lc
        want_t = SEC.get(tu)
        want_l = LEN.get(lu)
        consq = ("exp_lak_sfr_units: no TIME_CONVERSION in days: lake 3.98 m over the weir (still rising) vs "
                 "0.022 m; SFR depth 222.9 vs 0.243 m")
        if want_t is not None:
            if not np.isclose(tcv, want_t, rtol=1e-4):
                sealed_sfr = p.ftype == "SFR6" and sealed
                a.add("WARN" if sealed_sfr else "FAIL", "lak-sfr-units", _w(m, p),
                      f"{what} is evaluated with TIME_CONVERSION {tcv:g}{' (default)' if tc is None else ''} but "
                      f"TDIS TIME_UNITS is {tu} (needs {want_t:g}): g / Manning n run in the wrong time unit. Set "
                      f"time_conversion={want_t:g} ({skill}; {consq})" + ("; every reach has rhk 0 (no "
                      "stream-aquifer exchange), so only the stage/depth is wrong, not the flows (bench3 EPK07)"
                      if sealed_sfr else ""))
        elif tc is None:
            a.add("WARN", "lak-sfr-units", _w(m, p),
                  f"{what}: TDIS has no TIME_UNITS and TIME_CONVERSION is not set, so MF6 uses SECONDS. If the "
                  f"model's times are days set time_conversion=86400 ({skill}; {consq})")
        if want_l is not None:
            if not np.isclose(lcv, want_l, rtol=1e-3):
                a.add("FAIL", "lak-sfr-units", _w(m, p),
                      f"{what} uses LENGTH_CONVERSION {lcv:g}{' (default)' if lc is None else ''} but DIS "
                      f"LENGTH_UNITS is {lu} (needs {want_l:g}). Set length_conversion={want_l:g} "
                      f"({'lak P21' if p.ftype == 'LAK6' else 'sfr P16'}; "
                      "exp_lak_sfr_units: feet without it: weir head +49 %, SFR depth +27 %)")
        elif lu == "UNDEFINED" and lc is None:
            a.add("INFO", "lak-sfr-units", _w(m, p),
                  f"{what}: DIS has no LENGTH_UNITS; MF6 assumes METERS (LENGTH_CONVERSION 1). In feet set "
                  f"length_conversion=3.28081 ({'lak P21' if p.ftype == 'LAK6' else 'sfr P16'})")


# ---------------------------------------------------------------- MST / IST
def rule_mst(a: Audit, m: Model):
    ic = None
    icp = m.pkg("IC6")
    if icp is not None and m.grid is not None:
        ic = griddata(icp.text, ("strt",), m.grid, m.ws).get("strt")
    for p in m.pkgs("MST6", "IST6"):
        o = p.text.options()
        names = ("porosity", "distcoef", "bulk_density", "sp2", "decay", "decay_sorbed", "cim", "volfrac", "zetaim")
        d = griddata(p.text, names, m.grid, m.ws)
        sorb = "SORPTION" in o
        decay = "FIRST_ORDER_DECAY" in o or "ZERO_ORDER_DECAY" in o
        given = [k for k in d if k in ("distcoef", "bulk_density", "sp2") and d[k] is not None and np.nanmax(np.abs(d[k])) > 0]
        if given and not sorb:
            a.add("FAIL", "mst-keywords", _w(m, p),
                  f"{', '.join(x.upper() for x in given)} given but no SORPTION option: MF6 ignores them silently, "
                  "sorption is OFF. Add sorption='LINEAR' (or FREUNDLICH/LANGMUIR) (reactive P8; exp_mst_ist: Kd "
                  "without SORPTION = the no-sorption result exactly)")
        dg = [k for k in ("decay", "decay_sorbed") if d.get(k) is not None and np.nanmax(np.abs(d[k])) > 0]
        if dg and not decay:
            a.add("FAIL", "mst-keywords", _w(m, p),
                  f"{', '.join(x.upper() for x in dg)} given but no FIRST_ORDER_DECAY / ZERO_ORDER_DECAY option: MF6 "
                  "ignores them silently, no decay. Add first_order_decay=True (reactive P8; exp_mst_ist: DECAY "
                  "without the keyword = the no-decay result exactly)")
        if sorb and decay and d.get("decay") is not None and d.get("decay_sorbed") is not None:
            if np.nanmax(np.abs(d["decay"])) > 0 and np.nanmax(np.abs(d["decay_sorbed"])) == 0:
                a.add("INFO", "mst-decay-sorbed", _w(m, p),
                      f"DECAY {_rng(d['decay'])} but DECAY_SORBED 0: only the dissolved phase decays. If the "
                      "half-life applies to sorbed solute too set decay_sorbed = decay (reactive P5; exp_mst_ist: steady "
                      "C 0.412 vs 0.0053; bench3 ETR03)")
        if sorb and p.ftype == "MST6" and d.get("distcoef") is not None and d.get("bulk_density") is not None \
                and d.get("porosity") is not None:
            styp = (o["SORPTION"][0].upper() if o["SORPTION"] else "LINEAR")
            if styp == "LINEAR":
                n = np.where(d["porosity"] > 0, d["porosity"], np.nan)
                R = 1 + d["bulk_density"] * d["distcoef"] / n
                kd_pos = d["distcoef"] > 0
                a.add("INFO", "mst-kd-units", _w(m, p), f"linear sorption: R = 1 + rho_b*Kd/n = {_rng(R)}")
                if np.nanmax(R) > 1000:
                    a.add("WARN", "mst-kd-units", _w(m, p),
                          f"retardation R up to {np.nanmax(R):.4g}: Kd {_rng(d['distcoef'])} with rho_b "
                          f"{_rng(d['bulk_density'])}. Kd in L/kg (= 1e-3 m3/kg) with rho_b in kg/m3? Kd and rho_b "
                          "must share the mass and volume units of C (reactive P1)")
                elif np.any(kd_pos) and np.nanmax(R[kd_pos]) - 1 < 1e-3:
                    a.add("WARN", "mst-kd-units", _w(m, p),
                          f"retardation R = {_rng(R)} (R - 1 < 1e-3) although Kd > 0: Kd in m3/kg with rho_b in "
                          "g/cm3 (or kg/L)? (reactive P1)")
        if p.ftype == "IST6" and ic is not None and np.nanmax(ic) > 0:
            cim = d.get("cim")
            if cim is None or np.nanmax(np.abs(cim)) == 0:
                a.add("WARN", "ist-cim", _w(m, p),
                      f"CIM {'not given (MF6 default 0)' if cim is None else '0'} while the mobile IC is up to "
                      f"{np.nanmax(ic):.4g}: the immobile zone starts clean and soaks up solute at t = 0. If the "
                      "aquifer was in equilibrium set cim = the initial concentration (ist P6; exp_mst_ist: mobile C "
                      "10 -> 8.0 vs 10 with CIM 10)")


# ---------------------------------------------------------------- BUY / VSC
def rule_buy(a: Audit, gwf: Model):
    for p in gwf.pkgs("BUY6", "VSC6"):
        species = []
        for r in p.text.rows("PACKAGEDATA"):
            if len(r) >= 5:
                species.append((r[3].upper(), r[4].upper()))
        for mname, aux in species:
            if mname not in gwf.sim.models:
                a.add("INFO", "buy-species", _w(gwf, p),
                      f"species model '{mname}' is not a model of this simulation (MF6 stops: 'does not have a "
                      "concentration set'; exp_buy_vsc)")
        if p.ftype != "BUY6" or not species:
            continue
        trans = [gwf.sim.models[s] for s, _ in species if s in gwf.sim.models]
        handled = {}
        for t in trans:
            handled.update(_ssm_entries(t))
        auxs = {x for _, x in species}
        for q in gwf.pkgs("GHB6", "RIV6", "DRN6", "GHBG6", "RIVG6", "DRNG6"):
            qa = set(q.text.aux())
            if qa & (auxs | {"DENSITY"}):
                continue
            h = handled.get(q.pname)
            if h and h[1]:
                a.add("FAIL", "buy-species", _w(gwf, q),
                      f"{q.ftype[:-1]} water carries {h[1]} into the transport model (SSM) but BUY looks for an "
                      f"auxiliary named {'/'.join(sorted(auxs))} (or DENSITY) on this package and finds none, so the "
                      f"boundary water is treated as FRESH (denseref). Name the BUY auxspeciesname '{h[1]}' (buy P4; "
                      "exp_buy_vsc Henry: toe 0.025 vs 1.405 m, GHB inflow 0 vs 1.76 m3/d)")
            else:
                a.add("INFO", "buy-species", _w(gwf, q),
                      f"{q.ftype[:-1]} has no {'/'.join(sorted(auxs))} or DENSITY auxiliary: BUY treats its water as "
                      "fresh (right for a fresh inland boundary)")


# ---------------------------------------------------------------- CSUB
def rule_csub(a: Audit, gwf: Model):
    for p in gwf.pkgs("CSUB6"):
        o = p.text.options()
        hb = "HEAD_BASED" in o or "INITIAL_PRECONSOLIDATION_HEAD" in o
        absolute = "SPECIFIED_INITIAL_INTERBED_STATE" in o or "SPECIFIED_INITIAL_PRECONSOLIDATION_STRESS" in o
        if not hb or absolute or gwf.grid is None:
            continue
        nc = gwf.grid.ncid()
        pos = []
        for r in p.text.rows("PACKAGEDATA"):
            if len(r) > 2 + nc:
                v = _num(r[1 + nc + 1])
                if v is not None and v > 0:
                    pos.append(v)
        if pos:
            a.add("FAIL", "csub-pcs0", _w(gwf, p),
                  f"HEAD_BASED with pcs0 > 0 in {len(pos)} interbeds ({_rng(pos)}): under HEAD_BASED a positive "
                  "offset is a no-op (identical to 0), the beds are normally consolidated and compact inelastically "
                  f"from the first drawdown. 'Preconsolidated X m below the initial head' is pcs0 = -X (csub P1; "
                  "exp_csub: +5 and 0 identical to 8 digits; bench3 MSP02 bare: +21 % / +104 % subsidence)")


# ---------------------------------------------------------------- OC
def rule_oc(a: Audit, m: Model):
    p = m.pkg("OC6")
    want = {"GWF6": ("HEAD", "BUDGET"), "GWT6": ("CONCENTRATION", "BUDGET"), "GWE6": ("TEMPERATURE", "BUDGET"),
            "PRT6": ()}.get(m.mtype, ())
    if not want:
        return
    if p is None:
        a.add("WARN", "oc-saves", _w(m), "no OC package: MF6 saves no head/concentration and no budget file")
        return
    opts = {r[0].upper(): r for r in p.text.rows("OPTIONS")}
    saved = {}
    for rows in period_rows(p.text, m.ws).values():
        for r in rows:
            if len(r) >= 3 and r[0].upper() == "SAVE":
                saved.setdefault(r[1].upper(), set()).add(r[2].upper())
    per = m.sim.tdis.get("periods") or []
    multi = sum(int(x[1] or 1) for x in per) > 1 if per else False
    miss = []
    for w in want:
        if w not in opts or w not in saved:
            miss.append(w)
    if m.mtype != "GWF6" and miss == ["BUDGET"]:
        a.add("INFO", "oc-saves", _w(m, p), "OC saves no transport budget file (the .lst tables are enough for the "
              "checks)")
        miss = []
    tag = "WARN" if (m.mtype == "GWF6" and len(miss) == 2) or (m.mtype != "GWF6" and want[0] in miss) else "INFO"
    if miss:
        need = "; ".join({"HEAD": "head_filerecord + SAVE HEAD (heads, PRT/GWT via FMI, every head check)",
                          "BUDGET": "budget_filerecord + SAVE BUDGET (flows; FMI/PRT; budget checks crash or SKIP)",
                          "CONCENTRATION": "concentration_filerecord + SAVE CONCENTRATION",
                          "TEMPERATURE": "temperature_filerecord + SAVE TEMPERATURE"}[w] for w in miss)
        a.add(tag, "oc-saves", _w(m, p), f"OC saves no {'/'.join(miss)} file: add {need} (exp_oc: no BUDGET "
              "record -> no .cbc; no CONCENTRATION save -> a 0-byte .ucn)")
    first = want[0]
    if multi and saved.get(first) and saved[first] <= {"LAST"} and m.mtype != "PRT6":
        a.add("INFO", "oc-saves", _w(m, p), f"SAVE {first} LAST only: intermediate time steps are not in the "
              "output (a breakthrough or drawdown history needs SAVE ... ALL)")
    if "PRINT" not in {r[0].upper() for rows in period_rows(p.text, m.ws).values() for r in rows}:
        a.add("INFO", "oc-saves", _w(m, p), "no PRINT BUDGET: the .lst has no budget table, so the budget checks "
              "SKIP (printrecord=[('BUDGET', 'ALL')])")


# ---------------------------------------------------------------- MAW / WEL
def rule_maw_wel(a: Audit, gwf: Model):
    for p in gwf.pkgs("MAW6"):
        skins = [r for r in p.text.rows("PACKAGEDATA") if len(r) > 4 and r[4].upper() == "SKIN"]
        if skins:
            a.add("WARN", "maw-skin", _w(gwf, p),
                  f"{len(skins)} wells with CONDEQN SKIN: only the skin loss is computed, the formation (Thiem) loss "
                  "between the skin and the cell is dropped, so the well-bore head follows the cell head and "
                  "changes with the grid. For a gravel pack / damaged zone use CUMULATIVE with hk_skin and "
                  "radius_skin (maw P2; bench3 HPK02 bare: Qmax 73.2 / 66.8 / 61.6 L/s on 5 / 2.5 / 1.25 m cells, "
                  "CUMULATIVE 58.1 / 58.0 / 58.0)")
    for p in gwf.pkgs("WEL6"):
        if "AUTO_FLOW_REDUCE" in p.text.options():
            a.add("INFO", "wel-afr", _w(gwf, p),
                  f"AUTO_FLOW_REDUCE {p.text.options()['AUTO_FLOW_REDUCE'][0] if p.text.options()['AUTO_FLOW_REDUCE'] else ''}"
                  ": MF6 cuts the rate where the cell dewaters. If the request fixes the rate, keep it and report "
                  "the dewatering instead; report the delivered rate otherwise (bench3 HSP06: 600 -> 60 m3/d)")


def candidates() -> set:
    """v2.7 candidate rules switched on by $AGENT_FLOPY_CANDIDATES ("all" or a comma list, e.g. "ath2"): evaluated
    offline before they become the default (scratch/gate_eval_v27)."""
    v = os.environ.get("AGENT_FLOPY_CANDIDATES", "").strip().lower()
    return {"ath2", "cnc", "trace"} if v in ("1", "all", "yes") else {x.strip() for x in v.split(",") if x.strip()}


def _dims(g: Grid | None) -> int:
    """Number of grid directions with more than one cell (DIS: layers, rows, columns; DISV: layers, cells)."""
    if g is None:
        return 3
    if g.kind == "DIS6":
        return sum(n > 1 for n in (g.nlay, g.nrow, g.ncol))
    return sum(n > 1 for n in (g.nlay, g.ncpl))


def rule_dsp_xt3d(a: Audit, m: Model):
    """v2.7 (skill gap G1): DSP / CND XT3D_OFF in a 2D / 3D model with transverse != longitudinal dispersivity."""
    for p in m.pkgs("DSP6", "CND6"):
        if "XT3D_OFF" not in p.text.options():
            continue
        nd = _dims(m.grid)
        if nd <= 1:
            continue
        d = griddata(p.text, ("alh", "ath1"), m.grid, m.ws)
        alh, ath1 = d.get("alh"), d.get("ath1")
        if alh is None or ath1 is None:
            continue
        if np.allclose(alh, ath1, rtol=1e-6, atol=0):
            continue
        a.add("WARN", "dsp-xt3d-off", _w(m, p),
              f"XT3D_OFF in a {nd}-D model with ALH {_rng(alh)} != ATH1 {_rng(ath1)}: the cross-dispersion terms of "
              "flow oblique to the grid are dropped (no MF6 message). Keep XT3D on (the MF6 default; remove "
              "xt3d_off) unless the flow is 1-D along a grid axis (gwt section 1; bench3 step 2b HTR01 +13 %, HTR02 "
              "+18 %, MTR05 -6 % with the template's xt3d_off)")


def rule_npf_angle(a: Audit, m: Model):
    """v2.7 (skill gap G9): rotated anisotropy (ANGLE1/2/3) without NPF XT3D: MF6 drops the cross terms."""
    p = m.pkg("NPF6")
    if p is None or "XT3D" in p.text.options():
        return
    d = griddata(p.text, ("k", "k22", "k33", "angle1", "angle2", "angle3"), m.grid, m.ws)
    k = d.get("k")
    if k is None:
        return
    k22 = d.get("k22") if d.get("k22") is not None else k
    k33 = d.get("k33") if d.get("k33") is not None else k
    if "K22OVERK" in p.text.options() and d.get("k22") is not None:
        k22 = k * d["k22"]
    if "K33OVERK" in p.text.options() and d.get("k33") is not None:
        k33 = k * d["k33"]
    hits = []
    a1 = d.get("angle1")
    if a1 is not None:
        off = ~np.isclose(np.mod(a1, 90.0), 0.0, atol=1e-6) & ~np.isclose(np.mod(a1, 90.0), 90.0, atol=1e-6)
        aniso = ~np.isclose(k22, k, rtol=1e-9, atol=0)
        n = int(np.sum(off & aniso))
        if n:
            hits.append(f"ANGLE1 {_rng(a1[off & aniso])} deg with K22 != K in {n} cells")
    for nm in ("angle2", "angle3"):
        an = d.get(nm)
        if an is not None and np.any(~np.isclose(np.mod(an, 90.0), 0.0, atol=1e-6)):
            if not (np.allclose(k22, k, rtol=1e-9, atol=0) and np.allclose(k33, k, rtol=1e-9, atol=0)):
                hits.append(f"{nm.upper()} {_rng(an)} deg with anisotropic K")
    if hits:
        a.add("FAIL", "npf-angle-xt3d", _w(m, p),
              "; ".join(hits) + ", but NPF has no XT3D option: the standard formulation drops the off-diagonal terms "
              "of the rotated K tensor, so the heads are those of an un-rotated K (no MF6 message). Add XT3D "
              "(npf xt3doptions=True) (gwf section 1; bench3 step 2b MFL05: drawdowns +7 % / +34 % without it)")


def rule_list_persist(a: Audit, m: Model):
    """v2.7 (skill gap G9): a list package given only in a steady first period of a run with later transient periods:
    MF6 keeps its rows in every later period (list input persists until a new PERIOD block)."""
    per = m.sim.tdis.get("periods") or []
    if len(per) < 2:
        return
    anyt, p1t, _ = _transient_info(m)
    if not anyt or p1t:
        return
    for p in m.pkgs("RCH6", "EVT6", "WEL6"):            # stresses a request switches on and off (not boundaries)
        rows = period_rows(p.text, m.ws)
        if list(rows) == [1] and rows[1]:
            a.add("WARN", "list-persist", _w(m, p),
                  f"{p.ftype[:-1]} rows are given only for the steady period 1; MF6 keeps them in periods 2..{len(per)} "
                  "(list input persists until the next PERIOD block). Intended? If the request switches it off "
                  "later, add an empty PERIOD block there (gwf section 1; bench3 step 2b HSP03 v25: recharge of the "
                  "spin-up kept for the whole year, 45 vs 54 shut-downs)")


# ================================================================================================
# driver
# ================================================================================================
def audit_sim(sim: Sim) -> Audit:
    a = Audit()
    for m in sim.models.values():
        rules = []
        if m.mtype == "GWF6":
            rules = [rule_sto, rule_ssm, rule_lak_sfr_units, rule_buy, rule_csub, rule_oc, rule_maw_wel, rule_npf_angle,
                     rule_list_persist]
        elif m.mtype in ("GWT6", "GWE6"):
            rules = [rule_dsp_ath2, rule_dsp_xt3d, rule_mst, rule_oc]
        elif m.mtype == "PRT6":
            rules = [rule_prt]
        for r in rules:
            try:
                r(a, m)
            except Exception as e:          # noqa: BLE001  one broken rule never hides the others
                a.add("SKIP", r.__name__.replace("rule_", "").replace("_", "-"), _w(m),
                      f"rule crashed ({type(e).__name__}: {e}); the input is unusual: check this rule by hand")
    return a


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ws", type=Path)
    ap.add_argument("--sim-only", action="store_true", help="audit WS itself only (no search below it)")
    ap.add_argument("--json", type=Path, help="also write the findings as JSON")
    ap.add_argument("--no-info", action="store_true", help="do not print INFO lines")
    a = ap.parse_args(argv)
    root = a.ws.resolve()
    sims = [root] if a.sim_only and (root / "mfsim.nam").is_file() else find_sims(root)
    if not sims:
        print(f"[SKIP] audit_defaults: no mfsim.nam in {root} (3 levels)")
        print("audit_defaults: 0 simulations -> NOTHING AUDITED")
        return 2
    allf, n = [], {"FAIL": 0, "WARN": 0, "INFO": 0, "SKIP": 0}
    for s in sims:
        sim = load_sim(s)
        res = audit_sim(sim)
        rel = str(s.relative_to(root)) if s != root else "."
        if len(sims) > 1:
            print(f"== {rel}  ({', '.join(f'{m.mtype[:-1]} {m.name}' for m in sim.models.values())})")
        for f in sorted(res.found, key=lambda f: ("FAIL", "WARN", "SKIP", "INFO").index(f.tag)):
            n[f.tag] += 1
            if f.tag == "INFO" and a.no_info:
                continue
            print(f.line())
            allf.append({"sim": rel, **f.__dict__})
    verdict = "FAIL" if n["FAIL"] else "PASS"
    if not n["FAIL"]:
        print(f"[PASS] audit_defaults: no near-certain default/setting error in {len(sims)} simulation(s)")
    print(f"audit_defaults: {len(sims)} simulation(s): {n['FAIL']} FAIL, {n['WARN']} WARN, {n['INFO']} INFO, "
          f"{n['SKIP']} SKIP -> {verdict}")
    if a.json:
        a.json.write_text(json.dumps(allf, indent=1))
    return 1 if n["FAIL"] else 0


if __name__ == "__main__":
    sys.exit(main())

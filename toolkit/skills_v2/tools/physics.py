"""Physics check of a finished MF6 run: do the results obey the physics, beyond "Normal termination"? Reads the
model's input files and its MF6 output only (never a reference answer). Exit code 1 only if a check FAILs.

Usage:
  python skills_v2/tools/physics.py WS [--sim DIR]... [--max-sims 4] [--all-sims] [--only GROUPS]
                                       [--json OUT] [--no-info]
  import physics; lines, measures, report = physics.check_sim(SIM_DIR); result = physics.check_ws(WS)

WS is a simulation folder (mfsim.nam) or a workspace holding several: then the simulations are chosen as
finish_gate.py chooses its answer sources (the last one run before answer.json, plus every recently run one of
another kind); --all-sims checks all --max-sims candidates, --sim DIR names them. GROUPS (comma separated):
balance, direction, range (default all). Units: the model's own (DIS LENGTH_UNITS, TDIS TIME_UNITS) are converted
to m and d; UNDEFINED is taken as m and d (an [INFO] line says so).

Tags (as check_all / audit_defaults): [FAIL] near-certain error (exit 1); [WARN] likely error, look at it;
[INFO] a measured fact; [SKIP] the check could not be made (what is missing is named).

Checks (id: what -> tag). Thresholds were set on the 798 development runs of benchmark 3 (scratch/physics_eval:
SUMMARY.txt, results); "right" and "wrong" below are runs graded by the benchmark, numbers are runs flagged.
 balance
  balance-pkg     the budget table an advanced package prints itself (SFR-1, LAK-1, MAW-1, UZF-1, SFT, LKT, MWT, UZT,
                  SFE, LKE, MWE, UZE ... "BUDGET FOR ENTIRE MODEL" in the model listing), per stress period: largest
                  |IN - OUT| of a time step divided by the largest TOTAL IN of that package in the run -> WARN >= 1 %,
                  FAIL >= 10 %. (The model tables VOLUME / MASS / ENERGY are judged by check_gwf/gwt/gwe; here they
                  are listed per stress period as [INFO] only, with the same measure.)
  balance-applied what a package applied against what its input specifies, per stress period (last time step,
                  model budget table): WEL (sum of q; not with AUTO_FLOW_REDUCE), RCH (rate x cell area; list or
                  READASARRAYS, IRCH), GWT SRC (smassrate), GWE ESL (senerrate); AUXMULTNAME applied; time-series
                  input is skipped. Less than 99 % applied -> WARN (cells dry or inactive: the water is lost), less
                  than 50 % -> WARN as well, with the period and the share. (bench3 HPK01: dry cells lose recharge.)
                  A run driven through the MF6 API (libmf6 wrote mfsim.stdout with the run's mfsim.lst; e.g. a
                  well shut off by a control rule at run time): the input's rates need not be the applied ones,
                  so the shortfall is an INFO line (v2.6 pilot, HSP03). Recharge on a removed (IDOMAIN <= 0) top
                  cell over a lake (LAK VERTICAL connection below it) is not specified: MF6 applies nothing there
                  (gwf-rch: node 0, no reassignment) and the lake takes its rain through LAK (v2.6.3, step 2b
                  HPK01 / HPK07 / MPK04); a removed top cell elsewhere still counts (P6: the water is lost).
 direction
  drawdown        an extraction well (WEL q < 0, MAW rate < 0) whose cell head ROSE between a reference state without
                  that pumping (the end of an earlier period in which it did not pump, all other stresses unchanged)
                  and the end of a pumping period -> WARN; an answer.json key named *drawdown* with a negative value
                  -> WARN (drawdown = head before - head after, positive around a pumping well).
  head-bounds     maximum principle: with no internal source the heads stay above the lowest boundary head (CHD,
                  GHB, RIV stage, DRN elevation; the initial heads too in a transient run), with no internal sink
                  below the highest. Only for GWF models whose packages are CHD/GHB/RIV/DRN/WEL/RCH/EVT/STO/HFB/
                  TVK/TVS/VSC (advanced packages, BUY, CSUB, a CHF / OLF exchange: not judged; models joined by
                  GWF-GWF exchanges are judged together). Overshoot >= 1 % of the boundary head range
                  -> WARN, >= 10 % -> FAIL; any smaller one -> INFO with its size.
  conc-bounds     the same for concentration / temperature: every cell stays within [lowest, highest] of the
  temp-bounds     initial values, CNC / CTP values, SSM aux or SPC values (0 for an inflow not in SSM), advanced
                  transport package INFLOW values (not EVAPORATION / UZET / WITHDRAWAL: outflows); first-order /
                  zero-order decay lowers the lower bound to 0, a source (SRC, ESL, negative decay) removes the
                  bound on its side; models joined by GWT-GWT / GWE-GWE exchanges share their bounds; cells whose
                  flow cell is dry (HDRY, or a convertible cell with its head below its bottom, as NEWTON keeps it)
                  are left out. Over- or undershoot, in % of that range: >= 1 % -> WARN, >= 10 % -> FAIL (WARN
                  only, for an overshoot where water evaporates: EVT, UZF ET, lake / stream evaporation can
                  concentrate solute - bench3 MPK09, UZET left at its default; the message names central-in-space
                  advection when used); smaller ones -> INFO with their size. A run driven through the MF6 API: an
                  excursion is an INFO line (a source value set at run time, e.g. a reinjection temperature updated
                  daily, is not in the input files; v2.6.3, step 2b HHT02).
  plume-direction the solute (or heat) that entered moves down-gradient: the mass-weighted head of the excess over
                  the initial concentration (temperature), at successive saved times, with the head field of the
                  later time, must not rise. Judged while the plume keeps >= 90 % of its mass and holds <= 5 % of it
                  in sink-boundary cells and the heads over it changed by <= 10 % of its head span; a net rise >= 5 %
                  of the plume's head span (5-95 % mass quantiles), rising in more steps than falling -> WARN. Not
                  judged with MAW / LAK / SFR / UZF or BUY (dense water moves against the freshwater-head gradient:
                  seawater intrusion) in the flow model, SRC / ESL / IST or a transport exchange in the transport
                  model.
 range (after conversion to m and d; outside the cited range -> WARN, outside it by 100 x or more -> FAIL;
        the source of each range is in RANGES below)
  range-k         NPF K, K22, K33 (absolute values; K22OVERK / K33OVERK ratios multiplied out)
  range-ss        STO SS (STORAGECOEFFICIENT: S / cell thickness)        range-sy  STO SY (convertible cells)
  range-porosity  MST / EST / MIP porosity; SY > porosity at the same cell -> WARN
  range-disp      DSP / CND ALH, ATH1 (ALV, ATH2, ATV): ALH above 10 km or above the model length -> WARN;
                  transverse above longitudinal -> WARN;  DSP DIFFC (free-water diffusion) range
  range-decay     MST / IST first-order decay as a half-life: below 1 hour -> WARN (INFO otherwise)
  range-sorption  MST / IST linear Kd in L/kg (from the dimensionless rho_b Kd and a grain density of 2.65 g/cm3)
  range-density   MST / IST bulk density / (1 - porosity) = grain density, in any mass and length unit; BUY: the
                  fluid density over the simulated concentration range relative to DENSEREF
  range-thermal   GWE: thermal diffusivity of water KTW / (rhow cpw) and of the grains KTS / (rhos cps) in m2/s
                  (independent of the energy unit), heat capacity ratio cps / cpw, grain density / water density
  range-recharge  RCH (and UZF FINF) in m/d, per stress period, against the world-record rainfall for the
                  period's duration (Jennings envelope; a steady period: its length, at least a day; longer than a year:
                  the 1-year value): exceeded on >= 25 % of
                  the model's plan area -> WARN; above both that and 1000 m/yr (2 x the loading of infiltration
                  basins) anywhere -> FAIL
  range-manning   SFR man, LAK MANNING outlets, DFW MANNINGSN, ZDG rough: the roughness MF6 actually simulates
                  (after TIME_ / LENGTH_CONVERSION, which ZDG ignores). SFR: UNIT_CONVERSION alone without LENGTH_ /
                  TIME_CONVERSION, else UNIT_CONVERSION x LENGTH_CONVERSION^(1/3) x TIME_CONVERSION, as MF6 6.8.1
                  (gwf-sfr.f90 sfr_check_conversion; v2.6.3: UNIT_CONVERSION 1 with TIME_CONVERSION 86400 was read as
                  1). A CHF / OLF model's time unit is its explicit DFW TIME_CONVERSION where that disagrees with the
                  TDIS TIME_UNITS label (MF6 never uses the label; an INFO line; v2.6.3)
  range-well      MAW radius; skin radius (CONDEQN SKIN / MEAN) larger than the cell's effective radius (Peaceman)

Evidence (scratch/physics_eval/SUMMARY.txt; all 798 bench3 development runs, outputs regenerated with MF6 6.8.1,
693 graded right, 92 wrong; physics.py + placement.py together): WARN or FAIL on 22 right runs (3.2 %), FAIL on 7,
every one of the 7 a real error that did not move the graded answer (thermal conductivity in W/m/K in a model in
days x3, Manning's n read per second x3, a lake budget open by 86 %); on wrong runs 24 / 92 (26 %), FAIL 8.
  - package budgets: right runs >= 0.1 %: 3 of 181, >= 1 %: 2 (both real) -> WARN 1 %, FAIL 10 %.
  - applied < specified: 4 right runs, all dry cells (WEL 50 %, RCH 91-94 %): real losses, WARN only.
  - head bounds: no right run above 0.01 % of the range (231 judged); before joining GWF-GWF exchanges and leaving
    out CHF / OLF couplings, 8 right runs failed (the exchange is a boundary).
  - concentration / temperature bounds (325 judged: 284 TVD, 26 UPSTREAM, 5 CENTRAL): right runs >= 0.1 %: 16,
    >= 1 %: 3 (two CENTRAL, one with conductivity in W) -> WARN 1 %; dry flow cells left out (their GWT cells hold
    0), evaporation turns a FAIL into a WARN; the two wrong MPK09 runs (UZET at its default) are 5.5 % and 32.5 %
    above every source, the four right ones inside.
  - plume direction: 0 of the 76 judged right runs rise >= 1 % of the plume's head span; earlier versions flagged a
    transient MAW / LAK model (HPK06) and a seawater wedge (HSP01, BUY): both are now left out.
  - ranges: water thermal diffusivity outside the CRC band in 10 right runs (KTW holding a bulk value), beyond
    x10 only in the 3 with W/m/K -> flagged beyond x10; K / SS beyond the range only in a radial-flow model
    (K and SS scaled with r: WARN); SY > 0.30 in 7 right runs -> range widened to 0.40 (Morris & Johnson);
    recharge judged against the Jennings envelope for the period's duration (a yearly limit flagged the 1-day
    design storms of EPK07 in 6 right runs).
  - time per run folder (tools only): physics median 2.2 s, p90 4.9 s, max 46 s.

Known limits: one simulation at a time (a transport model run through FMI reads the flow model's head file from
the folder named in its FMI file); DISU geometry only for areas and layer-free checks; only the saved times are
judged (period ends first, at most 40); balances need PRINT BUDGET in OC; time-series input is not expanded; a
range check sees a unit slip only when it moves the value out of the natural range (K spans 13 orders: a K in m/s
typed into a model in days stays inside it), and Kd has no lower bound (bench3 HTR02: audit_defaults judges R).
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
import time
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
import audit_defaults as A  # noqa: E402
import mf6_units as U  # noqa: E402

SEC = {"SECONDS": 1.0, "MINUTES": 60.0, "HOURS": 3600.0, "DAYS": 86400.0, "YEARS": 31557600.0}
DRY = 1e29                         # |value| >= DRY: dry / inactive marker in MF6 binary output
MAX_TIMES = 40                     # saved times read per output file

# ------------------------------------------------------------------------------------------------ thresholds
PKG_BAL_WARN, PKG_BAL_FAIL = 1.0, 10.0          # % of the package's largest TOTAL IN
APPLIED_WARN = 0.99                             # applied / specified below this -> WARN
BOUND_WARN, BOUND_FAIL = 0.01, 0.10             # over/undershoot as a fraction of the bound range
PLUME_RISE = 0.05                               # rise of the plume's mass-weighted head, fraction of its head span
RANGE_FAIL_FACTOR = 100.0                       # outside the cited range by this factor -> FAIL
DENS_FAIL = (0.9, 1.4)                          # fluid density / DENSEREF outside this -> FAIL (no natural water)

# ------------------------------------------------------------------------------------------------ ranges
# name: (low, high, unit, source). The check WARNs outside [low, high] and FAILs outside [low/100, high*100]; for
# arrays over cells (K, SS, SY, porosity) only when >= 5 % of the active cells are outside (fewer: INFO, a lake /
# well / barrier device), and FAIL only when the median is outside the FAIL bounds (a unit slip moves them all).
RANGES = {
    "k": (8.64e-12, 8.64e4, "m/d",
          "Freeze & Cherry (1979) Groundwater, Table 2.2: up to 1 m/s (clean gravel); Neuzil (1994) WRR 30(2): "
          "clays and shales down to ~1e-16 m/s"),
    "ss": (4.6e-8, 2.0e-2, "1/m",
           "Domenico & Mifflin (1965) / Domenico (1972): plastic clay 2.6e-3..2.0e-2 1/m (highest); lowest = water "
           "compressibility alone, rho g n beta = 4.6e-8 1/m for n = 0.01 with beta 4.6512e-10 1/Pa (MF6 mf6io, "
           "CSUB BETA)"),
    "sy": (0.005, 0.40, "-",
           "Freeze & Cherry (1979) p. 61: specific yield of unconfined aquifers 0.01..0.30; Morris & Johnson (1967) "
           "USGS WSP 1839-D: clay ~0.02 (down to ~0), dune sand 0.38"),
    "porosity": (1e-4, 0.70, "-",
                 "Freeze & Cherry (1979) Table 2.4: porosity 0..0.05 (dense crystalline rock) to 0.40..0.70 "
                 "(clay); effective porosity of fractured rock down to ~1e-4"),
    "alh": (1e-3, 1e4, "m",
            "Gelhar, Welty & Rehfeldt (1992) WRR 28(7): field longitudinal dispersivities 1e-2..1e4 m"),
    "diffc": (1e-11, 2e-9, "m2/s",
              "Freeze & Cherry (1979) ch. 2.11: free-water diffusion of major ions 1e-9..2e-9 m2/s; effective "
              "values in clay down to ~1e-11 m2/s"),
    "halflife": (1.0 / 24.0, None, "d",
                 "Howard et al. (1991) Handbook of Environmental Degradation Rates: groundwater half-lives from "
                 "hours to years"),
    "kd": (None, 1e5, "L/kg",
           "US EPA (1999) Understanding Variation in Partition Coefficient Kd Values, EPA 402-R-99-004: from ~0 "
           "(anions) to ~1e5 mL/g (Pu, Pb at high pH); organics Koc x foc stay below that"),
    "grain_density": (2.0, 3.3, "g/cm3",
                      "rock-forming minerals: quartz 2.65, feldspars 2.55-2.76, calcite 2.71, clay minerals 2.6-2.9 "
                      "g/cm3 (Freeze & Cherry 1979 use 2.65)"),
    "density_ratio": (0.95, 1.25, "-",
                      "water 958 kg/m3 at 100 C, seawater 1025, saturated NaCl brine ~1200 kg/m3 (CRC Handbook)"),
    "kappa_w": (1.3e-7, 1.7e-7, "m2/s",
                "water: thermal conductivity 0.56..0.68 W/m/K (0..100 C), rho c 4.18e6 J/m3/K (CRC Handbook; MF6 "
                "EST defaults 4184 J/kg/C, 1000 kg/m3)"),
    "kappa_s": (1.9e-7, 4.3e-6, "m2/s",
                "Clauser & Huenges (1995) AGU Ref. Shelf 3: rock / mineral conductivity 0.5..7.7 W/m/K (quartz "
                "7.7) with rho c 1.8..2.6 MJ/m3/K (Waples & Waples 2004)"),
    "cp_ratio": (0.12, 0.30, "-",
                 "Waples & Waples (2004) Nat. Resour. Res. 13(2): mineral specific heat 0.5..1.0 kJ/kg/K vs water "
                 "4.18 kJ/kg/K"),
    "recharge": (None, None, "m/d",
                 "Jennings (1950) world-record rainfall envelope P = 422 D^0.475 mm, D in hours (WMO 2009, Manual "
                 "on Estimation of Probable Maximum Precipitation, WMO-No. 1045): ~31 m in a year, 1.9 m in a day; "
                 "infiltration basins 30..500 m/yr (Bouwer 2002, Hydrogeol. J. 10)"),
    "manning": (0.008, 0.63, "s/m^(1/3)",
                "Chow (1959) Open-Channel Hydraulics Table 5-6: 0.008 (smooth) .. 0.15+ (weedy, timber); Engman "
                "(1986) overland flow up to 0.63 (bluegrass sod)"),
    "well_radius": (0.025, 0.4, "m",
                    "Driscoll (1986) Groundwater and Wells ch. 13: monitoring wells 2 in, production-well casings "
                    "6..30 in in diameter"),
}


# ================================================================================================
# findings
# ================================================================================================
class Report:
    def __init__(self):
        self.lines: list[tuple] = []          # (tag, check, where, text)
        self.measures: list[dict] = []

    def add(self, tag, check, where, text):
        self.lines.append((tag, check, where, text))

    def measure(self, check, where, **kw):
        d = {"check": check, "where": where}
        d.update(kw)
        self.measures.append(d)

    def text_lines(self, info=True) -> list[str]:
        return [f"[{t}] {c} {w}: {x}" for t, c, w, x in self.lines if info or t != "INFO"]


def _g(x, n=3) -> str:
    try:
        x = float(x)
    except (TypeError, ValueError):
        return str(x)
    if not math.isfinite(x):
        return str(x)
    return f"{x:.{n}g}"


def _pct(x) -> str:
    return f"{100 * x:.3g} %"


# ================================================================================================
# model input: geometry, arrays, period rows
# ================================================================================================
def arr_n(pkg, name: str, n: int, ws: Path, nlay: int = 1, block: str = "GRIDDATA"):
    """Array `name` (n values; LAYERED split in nlay) of a GRIDDATA-like block, or None."""
    for _, _, lines in pkg.text.block(block):
        i = 0
        while i < len(lines):
            t = A._tok(lines[i])
            if t and t[0].lower() == name.lower():
                lay = len(t) > 1 and t[1].upper() == "LAYERED"
                a, _ = A.read_array(lines, i + 1, n, ws, lay, nlay if lay else 1)
                return a
            i += 1
    return None


class Geom:
    """Cell geometry of a model: area and centre per cell2d, top / bottom / idomain per node, horizontal
    neighbours per cell2d (DIS, DISV) or per node (DISU)."""

    def __init__(self, m):
        g = m.grid
        self.ok = g is not None and g.top is not None and g.bot is not None
        if not self.ok:
            return
        self.kind, self.nlay, self.ncpl = g.kind, g.nlay, g.ncpl
        self.nodes = g.nodes
        self.top, self.bot = np.asarray(g.top, float), np.asarray(g.bot, float)
        idm = g.idomain
        self.idomain = np.ones(self.nodes, int) if idm is None else np.nan_to_num(np.asarray(idm)).astype(int)
        self.nrow, self.ncol = g.nrow, g.ncol
        p = next(x for x in m.packages if x.ftype in A.GRIDS)
        self.area = np.ones(self.ncpl)
        self.xc = np.zeros(self.ncpl)
        self.yc = np.zeros(self.ncpl)
        self.nbr: list = [[] for _ in range(self.ncpl)]
        self.size = np.ones(self.ncpl)                # a horizontal cell size (sqrt of area)
        if g.kind == "DIS6":
            dr = arr_n(p, "delr", g.ncol, m.ws)
            dc = arr_n(p, "delc", g.nrow, m.ws)
            if dr is None or dc is None:
                self.ok = False
                return
            self.delr, self.delc = dr, dc
            xe = np.concatenate([[0.0], np.cumsum(dr)])
            ye = np.concatenate([[0.0], np.cumsum(dc[::-1])])[::-1]          # row 0 = north
            X, Y = np.meshgrid(0.5 * (xe[:-1] + xe[1:]), 0.5 * (ye[:-1] + ye[1:]))
            self.xc, self.yc = X.ravel(), Y.ravel()
            self.area = np.outer(dc, dr).ravel()
            nr, nc = g.nrow, g.ncol
            for i in range(nr):
                for j in range(nc):
                    c = i * nc + j
                    if j > 0:
                        self.nbr[c].append(c - 1)
                    if j < nc - 1:
                        self.nbr[c].append(c + 1)
                    if i > 0:
                        self.nbr[c].append(c - nc)
                    if i < nr - 1:
                        self.nbr[c].append(c + nc)
        elif g.kind == "DISV6":
            verts = {}
            for r in p.text.rows("VERTICES"):
                try:
                    verts[int(r[0])] = (float(r[1]), float(r[2]))
                except (ValueError, IndexError):
                    pass
            edges = {}
            for r in p.text.rows("CELL2D"):
                try:
                    ic, xc, yc, nv = int(r[0]) - 1, float(r[1]), float(r[2]), int(r[3])
                    iv = [int(x) for x in r[4:4 + nv]]
                except (ValueError, IndexError):
                    continue
                if not 0 <= ic < self.ncpl:
                    continue
                self.xc[ic], self.yc[ic] = xc, yc
                pts = [verts[v] for v in iv if v in verts]
                if len(pts) >= 3:
                    xs, ys = np.array([q[0] for q in pts]), np.array([q[1] for q in pts])
                    self.area[ic] = 0.5 * abs(np.dot(xs, np.roll(ys, -1)) - np.dot(ys, np.roll(xs, -1)))
                ivc = iv[:-1] if len(iv) > 1 and iv[0] == iv[-1] else iv
                for a, b in zip(ivc, ivc[1:] + ivc[:1]):
                    edges.setdefault((min(a, b), max(a, b)), []).append(ic)
            for cells in edges.values():
                if len(cells) == 2:
                    a, b = cells
                    self.nbr[a].append(b)
                    self.nbr[b].append(a)
        else:                                                  # DISU: nodes, area array, ja/ihc connections
            ar = arr_n(p, "area", self.nodes, m.ws)
            if ar is not None:
                self.area = ar
            iac = arr_n(p, "iac", self.nodes, m.ws, block="CONNECTIONDATA")
            if iac is not None:
                nja = int(np.nansum(iac))
                ja = arr_n(p, "ja", nja, m.ws, block="CONNECTIONDATA")
                ihc = arr_n(p, "ihc", nja, m.ws, block="CONNECTIONDATA")
                if ja is not None and ihc is not None:
                    k = 0
                    for n in range(self.nodes):
                        c = int(iac[n])
                        for q in range(k + 1, k + c):
                            if ihc[q] > 0:
                                self.nbr[n].append(int(ja[q]) - 1)
                        k += c
        self.size = np.sqrt(np.maximum(self.area, 0.0))

    def node2d(self, n: int) -> int:
        return n % self.ncpl

    def layer(self, n: int) -> int:
        return n // self.ncpl

    def active(self) -> np.ndarray:
        return self.idomain > 0


def cellnode(m, row: list[str]):
    """(0-based node, number of cellid tokens) of a list-input row, or (None, n)."""
    g = m.grid
    if g is None:
        return None, 0
    nc = g.ncid()
    if len(row) < nc:
        return None, nc
    return g.node(row[:nc]), nc


def period_lists(p, ws: Path, nper: int) -> dict:
    """{kper (1-based): rows active in that period} for list input; a period without a block keeps the previous
    one, an empty block switches the package off (MF6 semantics)."""
    blocks = A.period_rows(p.text, ws)
    out, cur = {}, []
    for k in range(1, nper + 1):
        if k in blocks:
            cur = blocks[k]
        out[k] = cur
    return out


def period_arrays(p, name: str, ws: Path, n: int, nper: int) -> dict:
    """{kper: array} of a READASARRAYS package variable (e.g. 'recharge', 'irch'); persists between blocks."""
    raw = {}
    for _, hdr, lines in p.text.block("PERIOD"):
        try:
            k = int(hdr[0])
        except (ValueError, IndexError):
            continue
        i = 0
        while i < len(lines):
            t = A._tok(lines[i])
            if t and t[0].lower() == name.lower():
                a, i = A.read_array(lines, i + 1, n, ws, False, 1)
                raw[k] = a
                continue
            i += 1
    out, cur = {}, None
    for k in range(1, nper + 1):
        if k in raw:
            cur = raw[k]
        out[k] = cur
    return out


def is_num(s) -> bool:
    return A._num(s) is not None


def nper_of(sim) -> int:
    return max(1, len(sim.tdis.get("periods") or [1]))


def swf_time_unit(m, label_s):
    """(seconds per model time unit, note) of a CHF / OLF / SWF model whose DFW package gives TIME_CONVERSION: MF6
    uses that factor in Manning's equation and never the TDIS TIME_UNITS label, so an explicit TIME_CONVERSION that
    disagrees with the label is taken as the model's time unit (the label: an INFO note). (None, "") otherwise."""
    if getattr(m, "mtype", "") not in ("CHF6", "OLF6", "SWF6"):
        return None, ""
    d = m.pkg("DFW6") if hasattr(m, "pkg") else None
    if d is None:
        return None, ""
    tc = A._num((d.text.options().get("TIME_CONVERSION") or [None])[0] or "")
    if tc is None or tc <= 0 or (label_s is not None and abs(tc - label_s) <= 1e-9 * label_s):
        return None, ""
    lab = next((k.lower() for k, v in SEC.items() if label_s is not None and abs(v - label_s) < 1e-9 * v), "undefined")
    name = next((k.lower() for k, v in SEC.items() if abs(v - tc) <= 1e-9 * v), f"{_g(tc)} s")
    return tc, (f"model time taken as {name} from DFW TIME_CONVERSION {_g(tc)}: the TDIS TIME_UNITS label ({lab}) is "
                "not used by MF6 when solving")


def units(sim, m) -> tuple:
    """(seconds per model time unit, metres per model length unit, note). The time unit is the TDIS TIME_UNITS label;
    for a CHF / OLF / SWF model with an explicit DFW TIME_CONVERSION, that factor (swf_time_unit, v2.6.3)."""
    tu = (sim.tdis.get("units") or "UNDEFINED").upper()
    tu = U._norm_time(tu) if tu else "UNDEFINED"
    lu = (m.grid.length_units if m.grid is not None else "UNDEFINED") or "UNDEFINED"
    lu = U._norm_length(lu)
    s = SEC.get(tu)
    mm = U.meters_per_unit(lu)
    note = []
    try:
        es, enote = swf_time_unit(m, s)
    except Exception:  # noqa: BLE001
        es, enote = None, ""
    if es is not None:
        s = es
        note.append(enote)
    if s is None:
        note.append("time unit UNDEFINED taken as days")
        s = 86400.0
    if mm is None:
        note.append("length unit UNDEFINED taken as m")
        mm = 1.0
    return s, mm, "; ".join(note)


# ================================================================================================
# model output: listing budget tables, binary files
# ================================================================================================
# MF6 writes 'STRESS PERIOD1000' with no space from period 1000 on (I4 field)
_HDR = re.compile(r"^\s*(\S+)\s+BUDGET FOR ENTIRE MODEL AT END OF TIME STEP\s+(\d+),\s*STRESS PERIOD\s*(\d+)")
_ROW = re.compile(r"^\s*(\S.*?)\s*=\s*(\S+)\s+(\S.*?)\s*=\s*(\S+)\s*(\S*)\s*$")
_LST_MAX = 600 << 20


def _f(s):
    try:
        return float(s.replace("D", "E").replace("d", "e"))
    except (ValueError, AttributeError):
        return None


def lst_tables(lst: Path | None) -> list[dict]:
    """Every '<NAME> BUDGET FOR ENTIRE MODEL AT END OF TIME STEP k, STRESS PERIOD p' table of a listing file:
    {"name", "kstp", "kper", "in": {(term, pname): rate}, "out": {...}, "tin", "tout", "pd"} (rates of the step)."""
    if lst is None or not lst.is_file() or lst.stat().st_size > _LST_MAX:
        return []
    out, cur, sec = [], None, None
    with open(lst, errors="replace") as fh:
        for line in fh:
            if cur is None:
                if "BUDGET FOR ENTIRE MODEL" in line:
                    mm = _HDR.match(line)
                    if mm:
                        cur = {"name": mm.group(1).upper(), "kstp": int(mm.group(2)), "kper": int(mm.group(3)),
                               "in": {}, "out": {}, "tin": None, "tout": None, "pd": None}
                        sec = None
                continue
            s = line.strip()
            if s.startswith("IN:"):
                sec = "in"
                continue
            if s.startswith("OUT:"):
                sec = "out"
                continue
            if "=" not in s:
                continue
            mm = _ROW.match(line)
            if not mm:
                continue
            term, rate, pname = mm.group(3).strip().upper(), _f(mm.group(4)), mm.group(5).upper()
            if term == "TOTAL IN":
                cur["tin"] = rate
            elif term == "TOTAL OUT":
                cur["tout"] = rate
            elif term == "PERCENT DISCREPANCY":
                cur["pd"] = rate
                out.append(cur)
                cur = None
            elif term == "IN - OUT":
                cur["dif"] = rate
            elif sec in ("in", "out") and rate is not None:
                key = (term, pname or term)
                cur[sec][key] = cur[sec].get(key, 0.0) + rate
    return out


def model_lst(m) -> Path | None:
    try:
        return m.lst()
    except Exception:  # noqa: BLE001
        return None


def pkg_rate(tab: dict, pname: str) -> float | None:
    """IN - OUT rate of package pname in a model budget table (None: not in the table)."""
    pn = pname.upper()
    vin = [v for (t, p), v in tab["in"].items() if p == pn]
    vout = [v for (t, p), v in tab["out"].items() if p == pn]
    if not vin and not vout:
        return None
    return sum(vin) - sum(vout)


def last_tables_per_period(tabs: list[dict], name: str) -> dict:
    """{kper: the table of the last printed time step of that period} for table `name`."""
    out = {}
    for t in tabs:
        if t["name"] == name:
            if t["kper"] not in out or t["kstp"] >= out[t["kper"]]["kstp"]:
                out[t["kper"]] = t
    return out


def oc_out(m, key: str) -> Path | None:
    return A.oc_file(m, key)


def open_dv(path: Path, text: str):
    """flopy HeadFile for HEAD / CONCENTRATION / TEMPERATURE, or None."""
    try:
        import flopy
        return flopy.utils.HeadFile(str(path), text=text, precision="double")
    except Exception:  # noqa: BLE001
        try:
            import flopy
            return flopy.utils.HeadFile(str(path), precision="double")
        except Exception:  # noqa: BLE001
            return None


def saved_times(hf) -> list[tuple]:
    """[(totim, kstp, kper)] (kstp, kper 1-based) of a HeadFile, in order, distinct."""
    ra = hf.recordarray
    seen, out = set(), []
    for kstp, kper, t in zip(ra["kstp"].tolist(), ra["kper"].tolist(), ra["totim"].tolist()):
        if (kper, kstp) not in seen:
            seen.add((kper, kstp))
            out.append((float(t), int(kstp), int(kper)))
    return out


def pick_times(times: list[tuple], nmax: int = MAX_TIMES) -> list[tuple]:
    """Period ends first (the last saved step of each period), then evenly spaced others, at most nmax, in order."""
    if len(times) <= nmax:
        return times
    last = {}
    for i, (_, _, kp) in enumerate(times):
        last[kp] = i
    keep = set(sorted(last.values()))
    if len(keep) > nmax:
        idx = np.linspace(0, len(keep) - 1, nmax).astype(int)
        keep = {sorted(keep)[i] for i in idx}
    rest = [i for i in range(len(times)) if i not in keep]
    k = nmax - len(keep)
    if k > 0 and rest:
        keep |= {rest[i] for i in np.linspace(0, len(rest) - 1, min(k, len(rest))).astype(int)}
    keep.add(len(times) - 1)
    return [times[i] for i in sorted(keep)]


def read_field(hf, kstp: int, kper: int, nodes: int) -> np.ndarray | None:
    try:
        a = np.asarray(hf.get_data(kstpkper=(kstp - 1, kper - 1)), float).ravel()
    except Exception:  # noqa: BLE001
        return None
    return a if a.size == nodes else None


def cbc_open(m):
    """flopy CellBudgetFile of a model's OC BUDGET file, or None."""
    f = oc_out(m, "BUDGET")
    if f is None:
        return None
    try:
        import flopy
        return flopy.utils.CellBudgetFile(str(f), precision="double")
    except Exception:  # noqa: BLE001
        return None


def _txt(b) -> str:
    return (b.decode() if isinstance(b, bytes) else str(b)).strip().upper()


NOT_BOUNDARY = ("FLOW-JA-FACE", "DATA-SPDIS", "DATA-SAT", "DATA-STOSS", "DATA-STOSY", "STO-SS", "STO-SY")


def cbc_package_flows(cb, kstpkper: tuple) -> dict:
    """{package name: {node (0-based): q}} of the list records (imeth 6) of one saved time (kstp, kper 1-based);
    q > 0 = into the model."""
    out = {}
    ra = cb.recordarray
    ks, kp = kstpkper
    idx = np.nonzero((ra["kstp"] == ks) & (ra["kper"] == kp))[0]
    for i in idx:
        r = ra[i]
        if int(r["imeth"]) != 6:
            continue
        text = _txt(r["text"])
        if text in NOT_BOUNDARY:
            continue
        pn = _txt(r["paknam2"]) if "paknam2" in ra.dtype.names else text
        try:
            d = cb.get_record(int(i))
        except Exception:  # noqa: BLE001
            continue
        if d is None or not hasattr(d, "dtype") or "q" not in (d.dtype.names or ()):
            continue
        dd = out.setdefault(pn or text, {})
        for node, q in zip(d["node"], d["q"]):
            n = int(node) - 1
            dd[n] = dd.get(n, 0.0) + float(q)
    return out


def cbc_times(cb) -> list[tuple]:
    """[(kstp, kper)] (1-based) of the last saved step of each period, in order."""
    ra = cb.recordarray
    last = {}
    for ks, kp in zip(ra["kstp"].tolist(), ra["kper"].tolist()):
        if ks >= last.get(kp, 0):
            last[kp] = ks
    return [(last[k], k) for k in sorted(last)]


# ================================================================================================
# simulation context
# ================================================================================================
def flow_model_of(sim, m):
    """The GWF model a GWT / GWE model reads its flows from: an exchange in this simulation, or (FMI) the GWF model
    of the simulation whose budget file the FMI file names. Returns (gwf Model, its Sim) or (None, None)."""
    f = sim.flow_of(m)
    if f is not None:
        return f, sim
    fmi = m.pkg("FMI6")
    if fmi is None:
        return None, None
    for r in fmi.text.rows("PACKAGEDATA"):
        if len(r) >= 3 and r[0].upper() in ("GWFBUDGET", "GWFHEAD"):
            p = (m.ws / r[2]).resolve()
            d = p.parent
            for _ in range(3):
                if (d / "mfsim.nam").is_file():
                    try:
                        s2 = A.load_sim(d)
                    except Exception:  # noqa: BLE001
                        return None, None
                    for mm in s2.models.values():
                        if mm.mtype == "GWF6":
                            return mm, s2
                    return None, None
                d = d.parent
    return None, None


def dv_file(m) -> tuple:
    """(path, text) of the dependent-variable output of a model (HEAD / CONCENTRATION / TEMPERATURE)."""
    key = {"GWF6": "HEAD", "GWT6": "CONCENTRATION", "GWE6": "TEMPERATURE"}.get(m.mtype)
    if key is None:
        return None, None
    return oc_out(m, key), key


# ================================================================================================
# 1. balances
# ================================================================================================
MODEL_TABLES = ("VOLUME", "MASS", "ENERGY")


def check_balance(rep: Report, sim):
    for m in sim.models.values():
        if m.mtype not in ("GWF6", "GWT6", "GWE6", "CHF6", "OLF6", "SWF6"):
            continue
        lst = model_lst(m)
        tabs = lst_tables(lst)
        if not tabs:
            rep.add("SKIP", "balance-pkg", m.name, f"no budget table in {lst.name if lst else m.name + '.lst'} "
                    "(OC PRINT BUDGET): balances per period and package not checked")
            continue
        names = sorted({t["name"] for t in tabs})
        for name in names:
            sel = [t for t in tabs if t["name"] == name]
            big = max((abs(t["tin"] or 0.0) for t in sel), default=0.0)
            if big <= 0:
                continue
            per = {}
            for t in sel:
                d = t.get("dif")
                if d is None and t["tin"] is not None and t["tout"] is not None:
                    d = t["tin"] - t["tout"]
                if d is None:
                    continue
                r = abs(d) / big
                if r > per.get(t["kper"], (-1, 0))[0]:
                    per[t["kper"]] = (r, t["kstp"])
            if not per:
                continue
            worst_k = max(per, key=lambda k: per[k][0])
            worst = per[worst_k][0]
            model_table = name in MODEL_TABLES
            rep.measure("balance-pkg" if not model_table else "balance-model", f"{m.name}/{name}", worst=worst,
                        n_periods=len(per), worst_kper=worst_k)
            where = f"{m.name}/{name}"
            if model_table:
                bad = sorted(k for k, (r, _) in per.items() if r * 100 >= PKG_BAL_WARN)
                rep.add("INFO", "balance-model", where,
                        f"{name} budget per stress period: largest |IN - OUT| {_pct(worst)} of the largest TOTAL IN "
                        f"(period {worst_k}, step {per[worst_k][1]}; {len(per)} periods)" +
                        (f"; >= {PKG_BAL_WARN:g} % in periods {_klist(bad)} (check_gwf/gwt/gwe judge the model "
                         "balance)" if bad else ""))
                continue
            bad = sorted(k for k, (r, _) in per.items() if r * 100 >= PKG_BAL_WARN)
            if worst * 100 >= PKG_BAL_FAIL:
                tag = "FAIL"
            elif worst * 100 >= PKG_BAL_WARN:
                tag = "WARN"
            else:
                tag = "INFO"
            txt = (f"package budget: largest |IN - OUT| {_pct(worst)} of its largest TOTAL IN (period {worst_k}, "
                   f"step {per[worst_k][1]})")
            if tag != "INFO":
                txt += (f"; >= {PKG_BAL_WARN:g} % in periods {_klist(bad)}: the {name} water / mass / energy budget "
                        "does not close (solver closure of the package, a feature that went dry, or an inconsistent "
                        "inflow / outflow setting)")
            rep.add(tag, "balance-pkg", where, txt)
        check_applied(rep, sim, m, tabs)


def _klist(ks: list) -> str:
    ks = list(ks)
    return ", ".join(map(str, ks[:8])) + (f" ... ({len(ks)})" if len(ks) > 8 else "")


def _auxmult(p, row: list[str], ncid: int, nval: int):
    o = p.text.options()
    am = o.get("AUXMULTNAME")
    if not am:
        return 1.0
    names = p.text.aux()
    try:
        j = names.index(am[0].upper())
        v = A._num(row[ncid + nval + j])
        return 1.0 if v is None else v
    except (ValueError, IndexError):
        return 1.0


def fixed_nodes(m, nper: int) -> dict:
    """{kper: set of nodes whose value is fixed (GWF CHD, GWT CNC, GWE CTP)}: a stress on such a cell is absorbed
    by the fixed-value cell and does not appear in its own budget term."""
    ft = {"GWF6": ("CHD6",), "GWT6": ("CNC6",), "GWE6": ("CTP6",)}.get(m.mtype, ())
    out = {k: set() for k in range(1, nper + 1)}
    for p in m.pkgs(*ft):
        for k, rows in period_lists(p, m.ws, nper).items():
            for r in rows:
                n, _ = cellnode(m, r)
                if n is not None:
                    out[k].add(n)
    return out


def lake_columns(m) -> set:
    """0-based plan cells (icpl) under a lake of the model's LAK packages: the columns of their VERTICAL connections
    (the lake sits on the cell below a removed top cell)."""
    g = m.grid
    out = set()
    if g is None:
        return out
    nc = g.ncid()
    for p in m.pkgs("LAK6"):
        for r in p.text.rows("CONNECTIONDATA"):
            if len(r) < 3 + nc:
                continue
            if r[2 + nc].upper() != "VERTICAL":
                continue
            n = g.node(r[2:2 + nc])
            if n is not None:
                out.add(int(n) % g.ncpl)
    return out


def specified_rates(sim, m, p) -> tuple[dict | None, str]:
    """{kper: specified total rate (model units, + = into the model)} of a WEL / RCH / SRC / ESL package, or None
    with the reason. Cells held at a fixed value (CHD / CNC / CTP), recharge columns without an active cell and (v2.6.3)
    recharge on a removed top cell over a lake (LAK VERTICAL connection below it) are left out (MF6 applies nothing
    there by design)."""
    nper = nper_of(sim)
    g = m.grid
    geo = Geom(m) if m.mtype == "GWF6" else None
    opts = p.text.options()
    if "TS6" in opts or "TAS6" in opts or any("FILEIN" in " ".join(r) and r[0].upper() in ("TS6", "TAS6")
                                               for r in p.text.rows("OPTIONS")):
        return None, "time-series input"
    fixed = fixed_nodes(m, nper)
    if p.ftype == "RCH6" and "READASARRAYS" in opts:
        if geo is None or not geo.ok:
            return None, "grid not read"
        rec = period_arrays(p, "recharge", m.ws, g.ncpl, nper)
        irch = period_arrays(p, "irch", m.ws, g.ncpl, nper)
        fixed_cell = "FIXED_CELL" in opts
        act = geo.idomain.reshape(geo.nlay, geo.ncpl) > 0
        lake = lake_columns(m)
        out = {}
        for k, a in rec.items():
            if a is None:
                out[k] = 0.0
                continue
            if np.isnan(a).any():
                return None, "recharge array not read (binary or time-array series)"
            ir = irch.get(k)
            lay0 = np.zeros(g.ncpl, int) if ir is None or np.isnan(ir).any() else np.maximum(ir.astype(int) - 1, 0)
            use = np.zeros(g.ncpl, bool)
            for c in range(g.ncpl):
                l0 = min(lay0[c], geo.nlay - 1)
                if not act[l0, c] and c in lake:
                    # v2.6.3: a removed (IDOMAIN <= 0) cell at the IRCH layer gets no recharge in MF6 (gwf-rch:
                    # its node number is 0, no reassignment downwards); over a lake this is by design (the lake
                    # takes rain through LAK): not specified, so not "lost"
                    continue
                cand = [l0] if fixed_cell else [l for l in range(l0, geo.nlay) if act[l, c]][:1]
                if cand and act[cand[0], c] and (cand[0] * g.ncpl + c) not in fixed[k]:
                    use[c] = True
            out[k] = float(np.nansum(np.where(use, a * geo.area, 0.0)))
        return out, ""
    nval = 1
    out = {}
    lists = period_lists(p, m.ws, nper)
    if geo is None and p.ftype == "RCH6":
        return None, "grid not read"
    for k, rows in lists.items():
        tot = 0.0
        for r in rows:
            n, nc = cellnode(m, r)
            if n is None or len(r) <= nc or n in fixed[k]:
                continue
            v = A._num(r[nc])
            if v is None:
                return None, "time-series input"
            v *= _auxmult(p, r, nc, nval)
            if p.ftype == "RCH6":
                v *= geo.area[n % geo.ncpl] if geo is not None and geo.ok else np.nan
            tot += v
        out[k] = tot
    return out, ""


API_LAG_S = 120.0                  # mfsim.stdout written at most this long before mfsim.lst: the same (API) run


def api_run(sim_dir: Path) -> str:
    """Why the output of sim_dir comes from a run driven through the MF6 API (libmf6 through modflowapi / xmipy),
    where a script may set the rates at run time; "" if it does not. libmf6 writes the screen output of a run to
    mfsim.stdout next to mfsim.lst, the mf6 program to the terminal: an mfsim.stdout as recent as mfsim.lst (within
    API_LAG_S) means the last run of the folder was an API run (a later plain mf6 run leaves an older one)."""
    so, lst = Path(sim_dir) / "mfsim.stdout", Path(sim_dir) / "mfsim.lst"
    try:
        t_so, t_lst = so.stat().st_mtime, lst.stat().st_mtime
    except OSError:
        return ""
    if t_so < t_lst - API_LAG_S:
        return ""
    return ("the run was driven through the MF6 API (libmf6 wrote mfsim.stdout with this run's mfsim.lst): rates set "
            "at run time by the driving script are not in the input files")


def check_applied(rep: Report, sim, m, tabs: list[dict]):
    """Specified rate of WEL / RCH / SRC / ESL against the budget, per stress period. A run driven through the MF6
    API (api_run): the input's rates need not be the ones applied, so a shortfall is an [INFO] only."""
    name = {"GWF6": "VOLUME", "GWT6": "MASS", "GWE6": "ENERGY"}.get(m.mtype)
    if name is None:
        return
    last = last_tables_per_period(tabs, name)
    if not last:
        return
    api = api_run(getattr(sim, "ws", "") or "")
    want = {"GWF6": ("WEL6", "RCH6"), "GWT6": ("SRC6",), "GWE6": ("ESL6",)}[m.mtype]
    for p in m.packages:
        if p.ftype not in want:
            continue
        where = f"{m.name}/{p.pname}"
        if p.ftype == "WEL6" and "AUTO_FLOW_REDUCE" in p.text.options():
            rep.add("INFO", "balance-applied", where, "AUTO_FLOW_REDUCE: the applied rate may be smaller than the "
                    "specified one by design (not compared)")
            continue
        spec, why = specified_rates(sim, m, p)
        if spec is None:
            rep.add("SKIP", "balance-applied", where, f"specified rate not compared ({why})")
            continue
        worst, wk, n = None, None, 0
        big = max((abs(t["tin"] or 0.0) for t in tabs if t["name"] == name), default=0.0)
        for k, t in sorted(last.items()):
            s = spec.get(k)
            a = pkg_rate(t, p.pname)
            if s is None or not math.isfinite(s) or abs(s) <= 1e-6 * big or abs(s) <= 0:
                continue                                   # nothing (or a negligible rate) specified
            if a is None:
                a = 0.0
            ratio = a / s
            n += 1
            if worst is None or ratio < worst:
                worst, wk = ratio, k
        if worst is None:
            continue
        rep.measure("balance-applied", where, ratio=worst, kper=wk, n=n)
        sp, ap = spec[wk], pkg_rate(last[wk], p.pname) or 0.0
        if worst < APPLIED_WARN and api:
            rep.add("INFO", "balance-applied", where,
                    f"period {wk}: the budget shows {_g(ap, 4)} where the input specifies {_g(sp, 4)} "
                    f"({_pct(worst)} applied); {api} (not judged)")
        elif worst < APPLIED_WARN:
            what = {"WEL6": "pumping / injection", "RCH6": "recharge", "SRC6": "solute mass", "ESL6": "energy"}[p.ftype]
            rep.add("WARN", "balance-applied", where,
                    f"period {wk}: the budget shows {_g(ap, 4)} where the input specifies {_g(sp, 4)} "
                    f"({_pct(worst)} applied): {what} lost - cells dry (standard formulation: a dry cell takes no "
                    "recharge or pumping; NEWTON keeps them), inactive, or a rate set at run time. If the request "
                    "means the full rate, fix the cause; else state why")
        else:
            rep.add("INFO", "balance-applied", where, f"applied / specified >= {_pct(worst)} in {n} periods")


# ================================================================================================
# 2. directions and bounds
# ================================================================================================
def _ref_period_well(lists: dict, node: int, m) -> dict:
    """{kper: rate of the well at node} (0 when not listed)."""
    out = {}
    for k, rows in lists.items():
        q = 0.0
        for r in rows:
            n, nc = cellnode(m, r)
            if n == node and len(r) > nc:
                v = A._num(r[nc])
                q += v if v is not None else float("nan")
        out[k] = q
    return out


def _period_blocks(p) -> set:
    s = set()
    for _, hdr, _ in p.text.block("PERIOD"):
        try:
            s.add(int(hdr[0]))
        except (ValueError, IndexError):
            pass
    return s


def check_drawdown(rep: Report, sim, ws_answer: Path | None):
    nper = nper_of(sim)
    for m in sim.models.values():
        if m.mtype != "GWF6":
            continue
        f, _ = dv_file(m)
        geo = Geom(m)
        wels = m.pkgs("WEL6")
        if not wels or f is None or not geo.ok:
            continue
        hf = open_dv(f, "HEAD")
        if hf is None:
            continue
        times = saved_times(hf)
        endk = {}
        for t, ks, kp in times:
            endk[kp] = (ks, kp)
        others = [p for p in m.packages if p.ftype in ("CHD6", "GHB6", "RIV6", "DRN6", "RCH6", "EVT6", "MAW6",
                                                        "SFR6", "LAK6", "UZF6", "WEL6")]
        judged, bad = 0, []
        for p in wels:
            lists = period_lists(p, m.ws, nper)
            nodes = sorted({cellnode(m, r)[0] for rows in lists.values() for r in rows} - {None})
            for node in nodes[:50]:
                q = _ref_period_well(lists, node, m)
                for k in range(2, nper + 1):
                    if not (q.get(k, 0) < 0) or k not in endk:
                        continue
                    ref = max((j for j in range(1, k) if q.get(j, 0) == 0 and j in endk), default=None)
                    if ref is None:
                        continue
                    changed = any(any(ref < b <= k for b in _period_blocks(o)) for o in others if o is not p)
                    if changed:
                        continue
                    h0 = read_field(hf, *endk[ref], geo.nodes)
                    h1 = read_field(hf, *endk[k], geo.nodes)
                    if h0 is None or h1 is None or abs(h0[node]) >= DRY or abs(h1[node]) >= DRY:
                        continue
                    judged += 1
                    s = h0[node] - h1[node]
                    act = (np.abs(h0) < DRY) & (np.abs(h1) < DRY)
                    scale = max(float(np.max(np.abs(h0[act] - h1[act]))) if act.any() else 0.0, 1e-6)
                    if s < -0.01 * scale:
                        bad.append((p.pname, node, k, ref, s))
                    break
        if judged:
            rep.measure("drawdown", m.name, judged=judged, bad=len(bad))
        for pn, node, k, ref, s in bad[:3]:
            rep.add("WARN", "drawdown", f"{m.name}/{pn}",
                    f"node {node + 1}: the head ROSE by {_g(-s)} at this extraction well between the end of period "
                    f"{ref} (not pumping) and the end of period {k} (pumping), with every other stress unchanged: "
                    "is the rate sign right (MF6: q < 0 extracts)?")
        if judged and not bad:
            rep.add("INFO", "drawdown", m.name, f"drawdown positive at {judged} extraction well cell(s) judged "
                    "against an earlier non-pumping period")
    if ws_answer is not None:
        answer_drawdown(rep, ws_answer)


def answer_drawdown(rep: Report, ws_answer: Path):
    """An answer.json key named *drawdown* with a negative value -> WARN (the answer part of the drawdown check;
    finish_gate.py calls it on its own, since its other checks are cached per simulation)."""
    try:
        ans = json.loads((Path(ws_answer) / "answer.json").read_text())
    except Exception:  # noqa: BLE001
        ans = {}
    for k, v in (ans.items() if isinstance(ans, dict) else []):
        if "drawdown" in k.lower() and isinstance(v, (int, float)) and not isinstance(v, bool) and v < 0:
            rep.add("WARN", "drawdown", "answer.json", f"{k} = {_g(v, 4)} is negative: a drawdown is the head "
                    "before minus the head after (positive around a pumping well). Sign of the difference, or "
                    "a head that rose?")


HB_OK = {"DIS6", "DISV6", "DISU6", "NPF6", "IC6", "STO6", "OC6", "OBS6", "CHD6", "GHB6", "RIV6", "DRN6", "WEL6",
         "RCH6", "EVT6", "HFB6", "TVK6", "TVS6", "VSC6", "IMS6", "GNC6"}


def _list_values(m, p, col: int, nper: int) -> list | None:
    """All values of value column col (0 = first after the cellid) over every period, None on a time series."""
    vals = []
    for rows in A.period_rows(p.text, m.ws).values():
        for r in rows:
            n, nc = cellnode(m, r)
            if n is None or len(r) <= nc + col:
                continue
            v = A._num(r[nc + col])
            if v is None:
                return None
            vals.append(v)
    return vals


def _wel_signs(m, p) -> tuple[bool, bool]:
    """(has q > 0, has q < 0) of a WEL package (time series: both)."""
    v = _list_values(m, p, 0, 1)
    if v is None:
        return True, True
    return any(x > 0 for x in v), any(x < 0 for x in v)


def _rch_signs(m, p) -> tuple[bool, bool]:
    if "READASARRAYS" in p.text.options():
        pos = neg = False
        for _, _, lines in p.text.block("PERIOD"):
            i = 0
            while i < len(lines):
                t = A._tok(lines[i])
                if t and t[0].lower() == "recharge":
                    a, i = A.read_array(lines, i + 1, m.grid.ncpl if m.grid else 1, m.ws, False, 1)
                    if a is None or np.isnan(a).any():
                        return True, True
                    pos |= bool((a > 0).any())
                    neg |= bool((a < 0).any())
                    continue
                i += 1
        return pos, neg
    v = _list_values(m, p, 0, 1)
    if v is None:
        return True, True
    return any(x > 0 for x in v), any(x < 0 for x in v)


def _hb_bounds(m, nper: int):
    """(boundary heads for the lower bound, for the upper bound, any source, any sink, transient) of one GWF model,
    or None when a time series hides a value."""
    lo_b, hi_b = [], []
    src = snk = False
    for p in m.packages:
        if p.ftype in ("CHD6", "GHB6", "RIV6"):
            v = _list_values(m, p, 0, nper)
            if v is None:
                return None
            lo_b += v
            hi_b += v
        elif p.ftype == "DRN6":
            v = _list_values(m, p, 0, nper)
            if v is None:
                return None
            lo_b += v                    # a drain never pulls a head below its elevation
        elif p.ftype == "EVT6":
            snk = True
        elif p.ftype == "WEL6":
            a, b = _wel_signs(m, p)
            src |= a
            snk |= b
        elif p.ftype == "RCH6":
            a, b = _rch_signs(m, p)
            src |= a
            snk |= b
    transient = m.pkg("STO6") is not None and A._transient_info(m)[0]
    if transient:
        g = m.grid
        ic = m.pkg("IC6")
        strt = arr_n(ic, "strt", g.nodes, m.ws, g.nlay) if ic is not None and g is not None else None
        act = _active_mask(m)
        if strt is not None and act is not None:
            s_ = strt[act & np.isfinite(strt)]
            if s_.size:
                lo_b += [float(s_.min())]
                hi_b += [float(s_.max())]
    return lo_b, hi_b, src, snk, transient


def check_head_bounds(rep: Report, sim):
    """Maximum principle on the GWF models; models joined by GWF6-GWF6 exchanges are judged together, a model
    coupled to a surface-water model (CHF / OLF / SWF exchange) is not judged (the exchange is a source / sink)."""
    nper = nper_of(sim)
    gwfs = {n: m for n, m in sim.models.items() if m.mtype == "GWF6"}
    # v2.7.1: a run driven through the MF6 API may set well / boundary rates at run time (the input can hold 0), so the
    # sources and sinks the maximum principle needs are not in the input files (v2.7 pilot, Sonnet HSP03: a FAIL on
    # zero-rate input wells the API switched on)
    api = api_run(getattr(sim, "ws", "") or "")
    if api:
        for n in gwfs:
            rep.measure("head-bounds", gwfs[n].name, skipped="rates set at run time through the MF6 API")
        return
    group = {n: {n} for n in gwfs}
    foreign = set()
    for et, _, m1, m2 in sim.exchanges:
        if et == "GWF6-GWF6" and m1 in gwfs and m2 in gwfs:
            g_ = group[m1] | group[m2]
            for x in g_:
                group[x] = g_
        elif "GWF6" in et and not et.startswith("GWF6-G") and not et.endswith(("GWT6", "GWE6", "PRT6")):
            foreign |= {m1, m2}
    done = set()
    for n in gwfs:
        members = sorted(group[n])
        key = tuple(members)
        if key in done:
            continue
        done.add(key)
        name = "+".join(gwfs[x].name for x in members)
        if foreign & set(members):
            rep.measure("head-bounds", name, skipped="coupled to a surface-water model")
            continue
        extra = sorted({p.ftype for x in members for p in gwfs[x].packages} - HB_OK)
        if extra:
            rep.measure("head-bounds", name, skipped="packages " + ",".join(extra))
            continue
        lo_b, hi_b, src, snk, transient = [], [], False, False, False
        fields = []
        ok = True
        for x in members:
            m = gwfs[x]
            r = _hb_bounds(m, nper)
            f, _ = dv_file(m)
            geo = Geom(m)
            if r is None or f is None or not geo.ok:
                ok = False
                break
            lo_b += r[0]
            hi_b += r[1]
            src |= r[2]
            snk |= r[3]
            transient |= r[4]
            fields.append((m, f, geo))
        if not ok or not lo_b or not hi_b:
            continue
        lo, hi = min(lo_b), max(hi_b)
        span = max(hi - lo, 1e-6 * max(abs(hi), abs(lo), 1.0))
        hmin, hmax = np.inf, -np.inf
        for m, f, geo in fields:
            hf = open_dv(f, "HEAD")
            if hf is None:
                continue
            act = geo.active()
            for t, ks, kp in pick_times(saved_times(hf)):
                h = read_field(hf, ks, kp, geo.nodes)
                if h is None:
                    continue
                okh = act & (np.abs(h) < DRY)
                if okh.any():
                    hmin, hmax = min(hmin, float(h[okh].min())), max(hmax, float(h[okh].max()))
        if not math.isfinite(hmin):
            continue
        under = 0.0 if snk else max(0.0, lo - hmin) / span
        over = 0.0 if src else max(0.0, hmax - hi) / span
        rep.measure("head-bounds", name, under=under, over=over, src=src, snk=snk, lo=lo, hi=hi, hmin=hmin,
                    hmax=hmax)
        if src and snk:
            continue
        worst = max(under, over)
        side = "below the lowest" if under >= over else "above the highest"
        val = hmin if under >= over else hmax
        bound = lo if under >= over else hi
        what = (f"heads reach {_g(val, 6)}, {side} boundary{' or initial' if transient else ''} head {_g(bound, 6)} "
                f"by {_pct(worst)} of the range {_g(lo, 6)}..{_g(hi, 6)}")
        why = ("with no internal " + ("sink" if under >= over else "source") +
               " a head cannot leave that range (maximum principle): a hidden source / sink, an unconverged solve, "
               "or a non-monotone discretization (XT3D, a distorted DISV grid)")
        if worst >= BOUND_FAIL:
            rep.add("FAIL", "head-bounds", name, f"{what}: {why}")
        elif worst >= BOUND_WARN:
            rep.add("WARN", "head-bounds", name, f"{what}: {why}")
        else:
            rep.add("INFO", "head-bounds", name, f"heads within the boundary{' / initial' if transient else ''} "
                    f"head range {_g(lo, 6)}..{_g(hi, 6)}" + (f" (largest excursion {_pct(worst)})" if worst > 0
                                                               else ""))


# ---- transport bounds -------------------------------------------------------------------------------------------
APT_T = {"GWT6": ("SFT6", "LKT6", "MWT6", "UZT6"), "GWE6": ("SFE6", "LKE6", "MWE6", "UZE6")}
APT_SET = ("CONCENTRATION", "TEMPERATURE", "RAINFALL", "RUNOFF", "INFLOW", "EXT-INFLOW", "INFILTRATION", "RATE")
# (EVAPORATION, UZET, WITHDRAWAL are concentrations of water LEAVING a feature: MF6 caps them at the feature's own
#  value, so they bound nothing; 1e30 there means "the feature's value")


def _flow_inflow_pkgs(gwf, tabs: list[dict]) -> set | None:
    """Package names of gwf with an IN rate > 0 in any VOLUME table (None: no table)."""
    vol = [t for t in tabs if t["name"] == "VOLUME"]
    if not vol:
        return None
    s = set()
    for t in vol:
        for (term, pn), v in t["in"].items():
            if v and v > 0:
                s.add(pn)
    return s


def transport_bounds(sim, t, gwf) -> tuple:
    """(lo, hi, notes, ok) for the concentration / temperature of transport model t."""
    nper = nper_of(sim)
    vals, notes = [], []
    lo_free = hi_free = False
    g = t.grid
    if g is None:
        return None, None, ["no grid"], False
    act = np.ones(g.nodes, bool) if g.idomain is None else np.asarray(g.idomain) > 0
    ic = t.pkg("IC6")
    if ic is not None:
        strt = arr_n(ic, "strt", g.nodes, t.ws, g.nlay)
        if strt is None or np.isnan(strt[act]).any():
            return None, None, ["initial values not read"], False
        vals += [float(strt[act].min()), float(strt[act].max())]
    for p in t.pkgs("CNC6", "CTP6"):
        v = _list_values(t, p, 0, nper)
        if v is None:
            return None, None, [f"{p.pname}: time series"], False
        vals += v
    # SSM
    entries = A._ssm_entries(t)
    gtabs = lst_tables(model_lst(gwf)) if gwf is not None else []
    inflow = _flow_inflow_pkgs(gwf, gtabs) if gwf is not None else None
    if gwf is not None:
        for p in gwf.packages:
            if p.ftype not in A.FLOW_IN or p.ftype in ("DRN6", "DRNG6", "EVT6"):
                continue
            if inflow is not None and p.pname not in inflow:
                continue
            e = entries.get(p.pname)
            if e is None:
                vals.append(0.0)                       # water enters at C = 0 / T = 0
                continue
            how, aux = e
            if how.startswith("SSM") and aux:
                names = p.text.aux()
                if aux not in names:
                    continue
                j = names.index(aux)
                nval = {"CHD6": 1, "WEL6": 1, "RCH6": 1, "GHB6": 2, "RIV6": 3, "DRN6": 2, "EVT6": 3}.get(p.ftype)
                if nval is None:
                    continue
                if "READASARRAYS" in p.text.options():
                    a = period_arrays(p, aux.lower(), gwf.ws, gwf.grid.ncpl if gwf.grid else 1, nper)
                    for x in a.values():
                        if x is None or np.isnan(x).any():
                            return None, None, [f"{p.pname} aux array not read"], False
                        vals += [float(x.min()), float(x.max())]
                    continue
                for rows in A.period_rows(p.text, gwf.ws).values():
                    for r in rows:
                        n, nc = cellnode(gwf, r)
                        if n is None:
                            continue
                        if len(r) > nc + nval + j:
                            v = A._num(r[nc + nval + j])
                            if v is None:
                                return None, None, [f"{p.pname}: time series aux"], False
                            vals.append(v)
            elif how == "SPC":
                ssm = t.pkg("SSM6")
                for r in ssm.text.rows("FILEINPUT"):
                    if r and r[0].upper() == p.pname and len(r) > 2:
                        spc = A.Text(t.ws / r[-1])
                        for _, _, lines in spc.block("PERIOD"):
                            for l in lines:
                                tt = A._tok(l)
                                if tt and len(tt) >= 2 and tt[0].upper() not in ("CONCENTRATION", "TEMPERATURE"):
                                    v = A._num(tt[-1])
                                    if v is not None:
                                        vals.append(v)
                                elif tt and len(tt) >= 2:
                                    v = A._num(tt[1]) if len(tt) > 1 else None
                                    if v is None:
                                        a, _ = A.read_array(lines, lines.index(l) + 1, g.ncpl, t.ws, False, 1)
                                        if a is not None and not np.isnan(a).any():
                                            vals += [float(a.min()), float(a.max())]
                                        else:
                                            return None, None, [f"{p.pname} SPC not read"], False
                                    else:
                                        vals.append(v)
    # advanced transport packages
    for p in t.pkgs(*APT_T.get(t.mtype, ())):
        for r in p.text.rows("PACKAGEDATA"):
            if len(r) >= 2:
                v = A._num(r[1])
                if v is None:
                    return None, None, [f"{p.pname}: strt not read"], False
                vals.append(v)
        for rows in A.period_rows(p.text, t.ws).values():
            for r in rows:
                if len(r) >= 3 and r[1].upper() in APT_SET:
                    v = A._num(r[2])
                    if v is None:
                        return None, None, [f"{p.pname}: time series"], False
                    vals.append(v)
    # immobile domain
    for p in t.pkgs("IST6"):
        c = arr_n(p, "cim", g.nodes, t.ws, g.nlay)
        if c is not None and not np.isnan(c[act]).any():
            vals += [float(c[act].min()), float(c[act].max())]
        else:
            vals.append(0.0)
    # sources and decay
    for p in t.pkgs("SRC6", "ESL6"):
        v = _list_values(t, p, 0, nper)
        if v is None or any(x > 0 for x in v):
            hi_free = True
            notes.append(f"{p.ftype[:-1]} source")
        if v is None or any(x < 0 for x in v):
            lo_free = True
    for p in t.pkgs("MST6", "IST6", "EST6"):
        o = p.text.options()
        decays = [k for k in ("FIRST_ORDER_DECAY", "ZERO_ORDER_DECAY", "ZERO_ORDER_DECAY_WATER",
                              "ZERO_ORDER_DECAY_SOLID") if k in o]
        if not decays:
            continue
        for nm in ("decay", "decay_sorbed", "decay_water", "decay_solid"):
            a = arr_n(p, nm, g.nodes, t.ws, g.nlay)
            if a is None:
                continue
            if np.nanmax(a) > 0:
                vals.append(0.0)              # decay pulls toward zero (MF6 stops zero-order decay at zero)
                if "ZERO_ORDER_DECAY" not in o:
                    pass
            if np.nanmin(a) < 0:
                hi_free = True
                notes.append("negative decay (production)")
    if not vals:
        return None, None, ["no bound"], False
    lo = -np.inf if lo_free else min(vals)
    hi = np.inf if hi_free else max(vals)
    return lo, hi, notes, True


def transport_groups(sim) -> dict:
    """{model name: set of model names} of transport models joined by GWT6-GWT6 / GWE6-GWE6 exchanges."""
    tm = {n for n, m in sim.models.items() if m.mtype in ("GWT6", "GWE6")}
    grp = {n: {n} for n in tm}
    for et, _, m1, m2 in sim.exchanges:
        if et in ("GWT6-GWT6", "GWE6-GWE6") and m1 in grp and m2 in grp:
            g_ = grp[m1] | grp[m2]
            for x in g_:
                grp[x] = g_
    return grp


def _evaporates(gwf) -> bool:
    """Water leaves the flow model by evaporation / transpiration (EVT, UZF with SIMULATE_ET, LAK / SFR
    EVAPORATION): the solute left behind can concentrate above every source."""
    if gwf.pkgs("EVT6"):
        return True
    for p in gwf.pkgs("UZF6"):
        if "SIMULATE_ET" in p.text.options():
            return True
    for p in gwf.pkgs("LAK6", "SFR6"):
        for rows in A.period_rows(p.text, gwf.ws).values():
            for r in rows:
                if len(r) >= 3 and r[1].upper() == "EVAPORATION":
                    v = A._num(r[2])
                    if v is None or v > 0:
                        return True
    return False


def check_transport_bounds(rep: Report, sim):
    grp = transport_groups(sim)
    cache = {}

    def bounds_of(name):
        if name not in cache:
            t_ = sim.models[name]
            gwf_, _ = flow_model_of(sim, t_)
            cache[name] = transport_bounds(sim, t_, gwf_)
        return cache[name]

    for t in sim.models.values():
        if t.mtype not in ("GWT6", "GWE6"):
            continue
        cid = "conc-bounds" if t.mtype == "GWT6" else "temp-bounds"
        f, key = dv_file(t)
        if f is None:
            rep.add("SKIP", cid, t.name, f"no {key.lower()} file saved (OC SAVE {key})")
            continue
        lo, hi, notes, ok = np.inf, -np.inf, [], True
        for x in sorted(grp.get(t.name.upper(), {t.name.upper()})):     # models sharing mass through exchanges
            l_, h_, n_, ok_ = bounds_of(x)
            if not ok_:
                ok, notes = False, n_
                break
            lo, hi, notes = min(lo, l_), max(hi, h_), notes + [n for n in n_ if n not in notes]
        if len(grp.get(t.name.upper(), ())) > 1:
            notes.append("joined by exchanges with " + ", ".join(sorted(grp[t.name.upper()] - {t.name.upper()})))
        if not ok:
            rep.add("SKIP", cid, t.name, f"bounds not derived ({'; '.join(notes)})")
            continue
        if not math.isfinite(lo) and not math.isfinite(hi):
            rep.measure(cid, t.name, skipped="sources on both sides")
            continue
        hf = open_dv(f, key)
        g = t.grid
        if hf is None or g is None:
            continue
        act = np.ones(g.nodes, bool) if g.idomain is None else np.asarray(g.idomain) > 0
        gwf, _ = flow_model_of(sim, t)
        hfile = dv_file(gwf)[0] if gwf is not None else None
        hfh = open_dv(hfile, "HEAD") if hfile is not None else None
        hts = {(kp_, ks_) for _, ks_, kp_ in saved_times(hfh)} if hfh is not None else set()
        conv = None                                       # convertible cells: dry when the head is below the bottom
        if gwf is not None and gwf.grid is not None and gwf.grid.nodes == g.nodes and g.bot is not None:
            npf = gwf.pkg("NPF6")
            ict = arr_n(npf, "icelltype", g.nodes, gwf.ws, g.nlay) if npf is not None else None
            if ict is not None and not np.isnan(ict).all():
                conv = np.nan_to_num(ict) != 0
        cmin, cmax, tmin, tmax = np.inf, -np.inf, None, None
        for tt, ks, kp in pick_times(saved_times(hf)):
            c = read_field(hf, ks, kp, g.nodes)
            if c is None:
                continue
            ok2 = act & (np.abs(c) < DRY)
            if (kp, ks) in hts:                           # cells whose flow cell is dry hold no solute value
                h = read_field(hfh, ks, kp, g.nodes)
                if h is not None:
                    ok2 &= np.abs(h) < DRY
                    if conv is not None:
                        ok2 &= ~(conv & (h < np.asarray(g.bot) - 1e-9))
            if not ok2.any():
                continue
            a, b = float(c[ok2].min()), float(c[ok2].max())
            if a < cmin:
                cmin, tmin = a, tt
            if b > cmax:
                cmax, tmax = b, tt
        if not math.isfinite(cmin):
            continue
        fin = [x for x in (lo, hi) if math.isfinite(x)]
        top_ = hi if math.isfinite(hi) else max(cmax, lo)          # a free side: the simulated extreme instead
        bot_ = lo if math.isfinite(lo) else min(cmin, hi)
        span = max(top_ - bot_, 1e-6 * max([abs(x) for x in fin] + [abs(cmin), abs(cmax), 1.0]))
        under = max(0.0, lo - cmin) / span if math.isfinite(lo) else 0.0
        over = max(0.0, cmax - hi) / span if math.isfinite(hi) else 0.0
        adv = t.pkg("ADV6")
        scheme = ((adv.text.options().get("SCHEME") or ["UPSTREAM"])[0].upper()) if adv is not None else "none"
        rep.measure(cid, t.name, under=under, over=over, lo=lo, hi=hi, cmin=cmin, cmax=cmax, scheme=scheme)
        q = "concentration" if t.mtype == "GWT6" else "temperature"
        worst = max(under, over)
        rng = f"{_g(lo, 5)}..{_g(hi, 5)}"
        et = t.mtype == "GWT6" and gwf is not None and _evaporates(gwf)
        if worst >= BOUND_WARN:
            side = (f"minimum {_g(cmin, 5)} (time {_g(tmin, 5)}) below {_g(lo, 5)}" if under >= over else
                    f"maximum {_g(cmax, 5)} (time {_g(tmax, 5)}) above {_g(hi, 5)}")
            if scheme == "CENTRAL":
                why = "a numerical over/undershoot of the central-in-space scheme (use TVD or UPSTREAM)"
            elif et and over > under:
                why = ("evapotranspiration that removes water but less solute (UZT UZET, LKT / SFT EVAPORATION, SSM "
                       "of EVT: their concentration defaults) concentrates the solute; if the request does not "
                       "mean that, give the ET water its concentration; else a source not accounted for")
            else:
                why = "a source or boundary value not accounted for, or a wrong one (mixing cannot leave that range)"
            tag = "FAIL" if worst >= BOUND_FAIL and not (et and over > under) else "WARN"
            api = api_run(getattr(sim, "ws", "") or "")
            if api:
                # v2.6.3: a source or boundary value set at run time through the MF6 API is not in the input files
                rep.add("INFO", cid, t.name, f"{q} {side}, by {_pct(worst)} of the range {rng} of the initial, "
                        f"boundary and source values in the input files; {api} (not judged)")
                continue
            rep.add(tag, cid, t.name, f"{q} {side}, by {_pct(worst)} of the range {rng} of the initial, boundary "
                    f"and source values: {why}")
        else:
            rep.add("INFO", cid, t.name, f"{q} within {rng} (initial / boundary / source values"
                    + (f"; {', '.join(notes)}" if notes else "") + ")"
                    + (f"; largest excursion {_pct(worst)}" if worst > 0 else ""))


# ---- plume direction ----------------------------------------------------------------------------------------------
SINK_PKGS = ("CHD6", "GHB6", "RIV6", "DRN6", "WEL6", "MAW6", "SFR6", "LAK6", "EVT6")


def _boundary_nodes(m) -> set:
    s = set()
    for p in m.packages:
        if p.ftype in SINK_PKGS and p.ftype not in ("SFR6", "LAK6", "MAW6"):
            for rows in A.period_rows(p.text, m.ws).values():
                for r in rows:
                    n, _ = cellnode(m, r)
                    if n is not None:
                        s.add(n)
    return s


def check_plume(rep: Report, sim):
    for t in sim.models.values():
        if t.mtype not in ("GWT6", "GWE6"):
            continue
        f, key = dv_file(t)
        gwf, _ = flow_model_of(sim, t)
        if f is None or gwf is None:
            continue
        hfile, _ = dv_file(gwf)
        if hfile is None:
            continue
        adv = sorted({p.ftype[:-1] for p in gwf.packages if p.ftype in ("MAW6", "LAK6", "SFR6", "UZF6", "BUY6")} |
                     {p.ftype[:-1] for p in t.packages if p.ftype in ("SRC6", "ESL6", "IST6")})
        if len(transport_groups(sim).get(t.name.upper(), ())) > 1:
            adv.append("transport exchange")
        if adv:
            rep.measure("plume-direction", t.name, skipped=",".join(adv))
            continue
        geo = Geom(t)
        if not geo.ok:
            continue
        hf_c, hf_h = open_dv(f, key), open_dv(hfile, "HEAD")
        if hf_c is None or hf_h is None:
            continue
        ct = saved_times(hf_c)
        if len(ct) < 3:
            continue
        ht = {(kp, ks): (tt, ks, kp) for tt, ks, kp in saved_times(hf_h)}
        hlast = saved_times(hf_h)[-1]
        ic = t.pkg("IC6")
        c0 = arr_n(ic, "strt", geo.nodes, t.ws, geo.nlay) if ic is not None else None
        if c0 is None or np.isnan(c0).any():
            continue
        por = None
        for p in t.pkgs("MST6", "EST6"):
            por = arr_n(p, "porosity", geo.nodes, t.ws, geo.nlay)
        por = np.ones(geo.nodes) if por is None or np.isnan(por).any() else por
        vol = np.tile(geo.area, geo.nlay) * np.maximum(geo.top - geo.bot, 0.0) * por
        act = geo.active()
        cb = cbc_open(gwf)
        cbt = set(cbc_times(cb)) if cb is not None else set()
        bnodes_static = np.zeros(geo.nodes, bool)
        for n in _boundary_nodes(gwf):
            if 0 <= n < geo.nodes:
                bnodes_static[n] = True

        def sink_nodes(ks, kp):
            """Cells where water (and solute) leaves the model at that time: q < 0 of a boundary package."""
            key = (ks, kp) if (ks, kp) in cbt else (max(cbt, key=lambda x: x[1]) if cbt else None)
            if cb is None or key is None:
                return bnodes_static
            b = np.zeros(geo.nodes, bool)
            for d in cbc_package_flows(cb, key).values():
                for n, q in d.items():
                    if q < 0 and 0 <= n < geo.nodes:
                        b[n] = True
            return b

        sel = [x for x in pick_times(ct, 9)]
        prev = None
        judged, rises, falls, net, sign = 0, 0, 0, 0.0, None
        for tt, ks, kp in sel:
            c = read_field(hf_c, ks, kp, geo.nodes)
            hh = ht.get((kp, ks), hlast)
            h = read_field(hf_h, hh[1], hh[2], geo.nodes)
            if c is None or h is None:
                continue
            ok = act & (np.abs(c) < DRY) & (np.abs(h) < DRY)
            e = np.where(ok, c - c0, 0.0)
            if sign is None:
                if not np.any(e != 0):
                    continue
                sign = 1.0 if e.sum() >= 0 else -1.0
            e = np.maximum(sign * e, 0.0) * vol
            mass = float(e.sum())
            if mass <= 0:
                prev = None
                continue
            if prev is not None:
                pm, pe, ph = prev
                if mass >= 0.9 * pm and float(e[sink_nodes(ks, kp)].sum()) <= 0.05 * mass:
                    hp = float((pe * h).sum() / pm)
                    hn = float((e * h).sum() / mass)
                    q05, q95 = _wquant(h, e, 0.05), _wquant(h, e, 0.95)
                    span = max(q95 - q05, 0.0)
                    w = (pe + e) > 0
                    dh = float(np.max(np.abs(h[w & ok] - ph[w & ok]))) if (w & ok).any() else 0.0
                    if span > 0 and dh <= 0.1 * span:                  # the flow field held still meanwhile
                        judged += 1
                        r = (hn - hp) / span
                        net += r
                        rises += r > 1e-3
                        falls += r < -1e-3
            prev = (mass, e, h)
        if not judged:
            continue
        rep.measure("plume-direction", t.name, judged=judged, rises=rises, falls=falls, net=net)
        q = "solute" if t.mtype == "GWT6" else "heat"
        if net >= PLUME_RISE and rises > falls:
            rep.add("WARN", "plume-direction", t.name,
                    f"the {q} plume moves UP the hydraulic gradient: its mass-weighted head rose by {_pct(net)} of "
                    f"the plume's head span over {judged} judged steps (rising in {rises}, falling in {falls}). Water "
                    "carries it down-gradient: a source in the wrong place, a reversed flow field, or the wrong flow "
                    "model?")
        else:
            rep.add("INFO", "plume-direction", t.name, f"{q} plume moves down-gradient ({judged} steps judged; "
                    f"mass-weighted head change {_pct(net)} of its head span)")


def _wquant(x: np.ndarray, w: np.ndarray, q: float) -> float:
    """Weighted quantile of x (weights w >= 0)."""
    sel = w > 0
    xs, ws = x[sel], w[sel]
    o = np.argsort(xs)
    cw = np.cumsum(ws[o])
    return float(xs[o][min(np.searchsorted(cw, q * cw[-1]), len(cw) - 1)])


# ================================================================================================
# 3. physical ranges
# ================================================================================================
def _range_tag(vmin, vmax, lo, hi):
    """(tag, value outside) for values against [lo, hi]."""
    tag = None
    if lo is not None and vmin < lo:
        tag = "FAIL" if vmin < lo / RANGE_FAIL_FACTOR else "WARN"
    if hi is not None and vmax > hi:
        t2 = "FAIL" if vmax > hi * RANGE_FAIL_FACTOR else "WARN"
        tag = "FAIL" if "FAIL" in (tag, t2) else t2
    return tag


def _rng(a) -> str:
    a = np.asarray(a, float)
    a = a[np.isfinite(a)]
    if a.size == 0:
        return "?"
    lo, hi = float(a.min()), float(a.max())
    return _g(lo) if np.isclose(lo, hi, rtol=1e-9, atol=0) else f"{_g(lo)}..{_g(hi)}"


WARN_FACTOR = {"kappa_w": 10.0}      # KTW may hold a bulk or tortuosity-reduced value (MF6 mf6io CND, KTW)
CELL_SHARE = 0.05                    # spatial arrays: flagged only when >= 5 % of the active cells are outside


def _report_range(rep, cid, where, name, vals_model, conv, key, extra="", spatial=False):
    """vals_model in model units; conv multiplies them into the RANGES unit. spatial: values per active cell; a
    few cells outside (a lake, well or barrier drawn as a K / storage device) give an INFO only."""
    v = np.asarray(vals_model, float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return
    lo, hi, unit, src = RANGES[key]
    wf = WARN_FACTOR.get(key, 1.0)
    vc = v * conv
    vmin, vmax = float(vc.min()), float(vc.max())
    lo_w = lo / wf if lo is not None else None
    hi_w = hi * wf if hi is not None else None
    out = ((vc < lo_w) if lo_w is not None else np.zeros(vc.size, bool)) | (
        (vc > hi_w) if hi_w is not None else np.zeros(vc.size, bool))
    share = float(out.mean())
    rep.measure(cid, where, name=name, vmin=vmin, vmax=vmax, lo=lo, hi=hi, share=share, wf=wf)
    tag = _range_tag(vmin, vmax, lo_w, hi_w)
    if tag and lo is not None and lo > 0 and vmin == 0 and (hi_w is None or vmax <= hi_w):
        tag = "WARN"                                   # a zero is "nothing", not a unit slip
    if tag == "FAIL" and spatial:                      # a unit slip moves the whole array, a device only part of it
        med = float(np.median(vc))
        if _range_tag(med, med, lo_w, hi_w) != "FAIL":
            tag = "WARN"
    shown = f"{name} {_rng(v)} in model units = {_rng(vc)} {unit}"
    span = f"{_g(lo) if lo is not None else '0'}..{_g(hi) if hi is not None else 'inf'} {unit}"
    if wf != 1.0:
        span += f" (flagged beyond x{_g(wf)})"
    if tag and spatial and share < CELL_SHARE:
        rep.add("INFO", cid, where, f"{shown}: {_pct(share)} of the active cells outside {span} ({src}) - a "
                "local device (lake, well or barrier cells)?")
        return
    if tag:
        rep.add(tag, cid, where, f"{shown}, outside {span} ({src}){extra}. A unit not converted (time / length), a "
                "value in another quantity's slot, or a typo?")
    else:
        rep.add("INFO", cid, where, f"{shown} within {span}")


def check_ranges(rep: Report, sim):
    for m in sim.models.values():
        try:
            if m.mtype == "GWF6":
                _ranges_gwf(rep, sim, m)
            elif m.mtype in ("GWT6", "GWE6"):
                _ranges_transport(rep, sim, m)
            if m.mtype in ("CHF6", "OLF6", "SWF6"):
                _ranges_swf(rep, sim, m)
        except Exception as e:  # noqa: BLE001
            rep.add("SKIP", "range", m.name, f"range checks stopped: {type(e).__name__}: {e}")


def _active_mask(m):
    g = m.grid
    if g is None:
        return None
    return np.ones(g.nodes, bool) if g.idomain is None else np.asarray(g.idomain) > 0


def _ranges_gwf(rep, sim, m):
    spt, mpl, note = units(sim, m)
    g = m.grid
    if g is None:
        return
    act = _active_mask(m)
    if note:
        rep.add("INFO", "range", m.name, note)
    npf = m.pkg("NPF6")
    if npf is not None:
        o = npf.text.options()
        k = arr_n(npf, "k", g.nodes, m.ws, g.nlay)
        if k is not None:
            vals = [k[act]]
            for nm, ratio in (("k22", "K22OVERK"), ("k33", "K33OVERK")):
                a = arr_n(npf, nm, g.nodes, m.ws, g.nlay)
                if a is not None:
                    vals.append((a * k if ratio in o else a)[act])
            _report_range(rep, "range-k", f"{m.name}/{npf.pname}", "K", np.concatenate(vals), mpl * 86400.0 / spt,
                          "k", spatial=True)
    sto = m.pkg("STO6")
    if sto is not None and A._transient_info(m)[0]:
        ss = arr_n(sto, "ss", g.nodes, m.ws, g.nlay)
        if ss is not None and g.top is not None:
            thk = np.maximum(np.asarray(g.top) - np.asarray(g.bot), 1e-12)
            if "STORAGECOEFFICIENT" in sto.text.options():
                ss = ss / thk
            v = ss[act & (ss > 0)]
            _report_range(rep, "range-ss", f"{m.name}/{sto.pname}", "SS", v, 1.0 / mpl, "ss", spatial=True)
        sy = arr_n(sto, "sy", g.nodes, m.ws, g.nlay)
        icv = arr_n(sto, "iconvert", g.nodes, m.ws, g.nlay)
        if sy is not None and icv is not None:
            conv = act & (icv != 0)
            if conv.any():
                _report_range(rep, "range-sy", f"{m.name}/{sto.pname}", "SY", sy[conv], 1.0, "sy", spatial=True)
                # SY > porosity of a coupled transport model
                for t in sim.models.values():
                    if t.mtype in ("GWT6", "GWE6") and sim.flow_of(t) is m:
                        mp = t.pkg("MST6") or t.pkg("EST6")
                        if mp is None or t.grid is None or t.grid.nodes != g.nodes:
                            continue
                        por = arr_n(mp, "porosity", g.nodes, t.ws, g.nlay)
                        if por is None:
                            continue
                        bad = conv & (sy > por + 1e-9)
                        if bad.any():
                            rep.add("WARN", "range-porosity", f"{m.name}/{sto.pname}",
                                    f"SY {_rng(sy[bad])} exceeds the porosity {_rng(por[bad])} of {t.name} in "
                                    f"{int(bad.sum())} cells: drainable water cannot exceed the pore volume")
    _recharge_range(rep, sim, m, spt, mpl)
    # Manning: SFR reaches, LAK outlets
    for p in m.pkgs("SFR6"):
        cfac, cnote = _manning_factor(p, spt, mpl, sfr=True)
        man = []
        for r in p.text.rows("PACKAGEDATA"):
            nc = g.ncid()
            off = 1 + (nc if r[1].upper() != "NONE" else 1) if len(r) > 1 else 0
            if len(r) > off + 6:                     # rno cellid rlen rwid rgrd rtp rbth rhk man ...
                v = A._num(r[off + 6])
                if v is not None:
                    man.append(v)
        if man:
            _report_range(rep, "range-manning", f"{m.name}/{p.pname}", "Manning's n (effective)", man, cfac,
                          "manning", cnote)
    for p in m.pkgs("LAK6"):
        cfac, cnote = _manning_factor(p, spt, mpl, sfr=False)
        man = []
        for r in p.text.rows("OUTLETS"):
            if len(r) >= 7 and r[3].upper() == "MANNING":
                v = A._num(r[6])
                if v is not None:
                    man.append(v)
        if man:
            _report_range(rep, "range-manning", f"{m.name}/{p.pname}", "outlet Manning's n (effective)", man, cfac,
                          "manning", cnote)
    for p in m.pkgs("MAW6"):
        _maw_ranges(rep, m, p, mpl)
    for p in m.pkgs("BUY6"):
        _buy_range(rep, sim, m, p)


def period_steady(m, nper: int) -> list[bool]:
    """Steady state per stress period of a GWF model (no STO: all steady; MF6 default TRANSIENT otherwise)."""
    sto = m.pkg("STO6")
    if sto is None:
        return [True] * nper
    blocks = dict(A._sto_blocks(sto))
    out, state = [], False
    for k in range(1, nper + 1):
        kw = blocks.get(k, [])
        if "STEADY-STATE" in kw:
            state = True
        if "TRANSIENT" in kw:
            state = False
        out.append(state)
    return out


def rain_envelope_m_per_d(hours: float) -> float:
    """Jennings (1950) world-record rainfall envelope P = 422 D^0.475 mm (D in hours), as a mean rate in m/d."""
    h = max(hours, 1.0 / 60.0)
    return 422.0 * h ** 0.475 / 1000.0 / (h / 24.0)


BASIN_M_PER_D = 1000.0 / 365.25          # 2 x the highest basin loading in Bouwer (2002): 500 m/yr
YEAR_H = 365.25 * 24.0                    # longer periods are judged against the 1-year record (a mean rate)


def _recharge_range(rep, sim, m, spt, mpl):
    """Recharge / infiltration rate per stress period against the world-record rainfall for that duration
    (steady periods: one year) and the loading of engineered infiltration basins. The WARN counts the share of the
    model's plan area (an infiltration basin or a spread injection covers a small part of it)."""
    g = m.grid
    geo = Geom(m)
    if not geo.ok:
        return
    nper = nper_of(sim)
    per = sim.tdis.get("periods") or []
    steady = period_steady(m, nper)
    colact = (geo.idomain.reshape(geo.nlay, geo.ncpl) > 0).any(axis=0)
    total_area = float(geo.area[colact].sum()) or float(geo.area.sum())
    rates = {k: ([], []) for k in range(1, nper + 1)}           # (rates, areas)
    for p in m.pkgs("RCH6"):
        if "READASARRAYS" in p.text.options():
            for k, a in period_arrays(p, "recharge", m.ws, g.ncpl, nper).items():
                if a is not None and not np.isnan(a).any():
                    sel = a != 0
                    rates[k][0].append(a[sel])
                    rates[k][1].append(geo.area[sel])
        else:
            for k, rows in period_lists(p, m.ws, nper).items():
                vv, aa = [], []
                for r in rows:
                    n, nc = cellnode(m, r)
                    if n is not None and len(r) > nc:
                        v = A._num(r[nc])
                        if v is not None and v != 0:
                            vv.append(v * _auxmult(p, r, nc, 1))
                            aa.append(geo.area[n % geo.ncpl])
                rates[k][0].append(np.array(vv))
                rates[k][1].append(np.array(aa))
    for p in m.pkgs("UZF6"):
        cellof = {}
        for r in p.text.rows("PACKAGEDATA"):
            n, nc = cellnode(m, r[1:]) if len(r) > 1 else (None, 0)
            if n is not None:
                cellof[r[0]] = n
        for k, rows in period_lists(p, m.ws, nper).items():
            vv, aa = [], []
            for r in rows:
                v = A._num(r[1]) if len(r) > 1 else None
                if v is not None and v != 0:
                    vv.append(v)
                    n = cellof.get(r[0])
                    aa.append(geo.area[n % geo.ncpl] if n is not None else 0.0)
            rates[k][0].append(np.array(vv))
            rates[k][1].append(np.array(aa))
    worst_w, worst_f, vmax_all = None, None, 0.0
    for k in range(1, nper + 1):
        if not rates[k][0]:
            continue
        v = np.concatenate(rates[k][0]) * mpl * 86400.0 / spt
        ar = np.concatenate(rates[k][1]) if rates[k][1] else np.ones(v.size)
        ok = np.isfinite(v)
        v, ar = v[ok], ar[ok] if ar.size == ok.size else np.ones(ok.sum())
        if not v.size:
            continue
        perlen = (per[k - 1][0] if k - 1 < len(per) and per[k - 1][0] else 1.0) * spt / 3600.0
        hours = min(max(perlen, 24.0) if steady[k - 1] else perlen, YEAR_H)    # >= 1 day if steady; <= 1 year
        lim = rain_envelope_m_per_d(hours)
        frac = float(ar[v > lim].sum() / total_area) if total_area > 0 else 0.0
        vmax = float(v.max())
        vmax_all = max(vmax_all, vmax)
        if vmax > max(lim, BASIN_M_PER_D) and (worst_f is None or vmax > worst_f[1]):
            worst_f = (k, vmax, lim, hours)
        if frac >= 0.25 and (worst_w is None or frac > worst_w[1]):
            worst_w = (k, frac, lim, hours, vmax)
    if vmax_all <= 0 and worst_f is None:
        return
    src = RANGES["recharge"][3]
    rep.measure("range-recharge", m.name, vmax=vmax_all, fail=worst_f is not None, warn=worst_w is not None,
                frac=worst_w[1] if worst_w else 0.0)
    dur = lambda h: f"{_g(h / 24.0)} d" if h >= 24 else f"{_g(h)} h"  # noqa: E731
    if worst_f is not None:
        k, vmax, lim, hours = worst_f
        rep.add("FAIL", "range-recharge", m.name,
                f"period {k}: recharge / infiltration up to {_g(vmax)} m/d, above both the world-record rainfall "
                f"over {dur(hours)} ({_g(lim)} m/d) and the loading of engineered infiltration basins ({src}). "
                "mm/yr or m/yr entered as m/d?")
    elif worst_w is not None:
        k, frac, lim, hours, vmax = worst_w
        rep.add("WARN", "range-recharge", m.name,
                f"period {k}{' (steady)' if steady[k - 1] else ''}: recharge above "
                f"{_g(lim)} m/d (the world-record rainfall over {dur(hours)}) on {_pct(frac)} of the model area, "
                f"up to {_g(vmax)} m/d ({src}). A rate per year entered per day?")
    else:
        rep.add("INFO", "range-recharge", m.name, f"recharge up to {_g(vmax_all)} m/d = {_g(vmax_all * 365.25)} "
                "m/yr; above the world-record rainfall for the period's duration on < 25 % of the area at most")


def _manning_factor(p, spt, mpl, sfr: bool) -> tuple:
    """(factor that turns the n entered into the n MF6 simulates in s/m^(1/3), note). The factor MF6 applies, as in
    MF6 6.8.1: SFR (gwf-sfr.f90 sfr_check_conversion) UNIT_CONVERSION alone when neither LENGTH_ nor
    TIME_CONVERSION is given, otherwise UNIT_CONVERSION (MF6 requires 1) x LENGTH_CONVERSION^(1/3) x
    TIME_CONVERSION; LAK outlets (gwf-lak.f90) and DFW (swf-dfw.f90) LENGTH_CONVERSION^(1/3) x TIME_CONVERSION,
    each 1 when not given (v2.6.3: SFR used UNIT_CONVERSION alone when it was given with TIME_CONVERSION)."""
    o = p.text.options()
    tc = A._num((o.get("TIME_CONVERSION") or ["1"])[0]) or 1.0
    lc = A._num((o.get("LENGTH_CONVERSION") or ["1"])[0]) or 1.0
    uc = A._num((o.get("UNIT_CONVERSION") or ["1"])[0]) or 1.0
    if sfr and "LENGTH_CONVERSION" not in o and "TIME_CONVERSION" not in o:
        c_given = uc                                   # the deprecated direct factor
    else:
        c_given = (uc if sfr else 1.0) * tc * lc ** (1.0 / 3.0)
    c_right = spt * (1.0 / mpl) ** (1.0 / 3.0)
    fac = c_right / c_given
    note = "" if abs(fac - 1) < 1e-3 else (f" (n entered x {_g(fac)}: the TIME_ / LENGTH_CONVERSION given do not "
                                           "match the model units)")
    return fac, note


def _maw_ranges(rep, m, p, mpl):
    geo = Geom(m)
    radii = {}
    for r in p.text.rows("PACKAGEDATA"):
        if len(r) >= 2:
            v = A._num(r[1])
            if v is not None:
                try:
                    radii[int(r[0])] = v
                except ValueError:
                    pass
    if radii:
        _report_range(rep, "range-well", f"{m.name}/{p.pname}", "MAW radius", list(radii.values()), mpl,
                      "well_radius")
    cond = {}
    for r in p.text.rows("PACKAGEDATA"):
        if len(r) >= 5:
            try:
                cond[int(r[0])] = r[4].upper()
            except ValueError:
                pass
    if not geo.ok:
        return
    nc = m.grid.ncid()
    for r in p.text.rows("CONNECTIONDATA"):
        try:
            w = int(r[0])
        except (ValueError, IndexError):
            continue
        if cond.get(w) not in ("SKIN", "MEAN") or len(r) < 2 + nc + 4:
            continue
        node = m.grid.node(r[2:2 + nc])
        rsk = A._num(r[2 + nc + 3])
        if node is None or rsk is None:
            continue
        c2 = node % geo.ncpl
        if geo.kind == "DIS6":
            i, j = divmod(c2, geo.ncol)
            dx, dy = geo.delr[j], geo.delc[i]
            reff = 0.14 * math.sqrt(dx * dx + dy * dy)          # Peaceman (1983), anisotropy ignored
        else:
            reff = 0.2 * geo.size[c2]
        rw = radii.get(w, 0.0)
        if rsk >= reff:
            rep.add("WARN", "range-well", f"{m.name}/{p.pname}",
                    f"well {w}: skin radius {_g(rsk)} is not smaller than the cell's effective radius {_g(reff)} "
                    f"(Peaceman, 0.14 x cell diagonal; MF6 tm6a55 MAW conductance): the skin reaches beyond the "
                    f"cell (well radius {_g(rw)}). A gravel pack is a few cm to dm thick; with no skin use THIEM")
            break


def _buy_range(rep, sim, m, p):
    o = p.text.options()
    dref = A._num((o.get("DENSEREF") or ["1000"])[0]) or 1000.0
    rows = p.text.rows("PACKAGEDATA")
    for r in rows:
        if len(r) < 5:
            continue
        drhodc, crhoref, mname = A._num(r[1]), A._num(r[2]), r[3].upper()
        if drhodc is None or crhoref is None:
            continue
        t = sim.models.get(mname)
        cs = []
        if t is not None:
            f, key = dv_file(t)
            if f is not None:
                hf = open_dv(f, key)
                if hf is not None:
                    tt = saved_times(hf)
                    for x in (tt[0], tt[-1]):
                        c = read_field(hf, x[1], x[2], t.grid.nodes if t.grid else 0)
                        if c is not None:
                            c = c[np.abs(c) < DRY]
                            if c.size:
                                cs += [float(c.min()), float(c.max())]
        if not cs:
            continue
        rho = [dref + drhodc * (c - crhoref) for c in cs]
        ratio = np.array(rho) / dref
        lo, hi, unit, src = RANGES["density_ratio"]
        rep.measure("range-density", f"{m.name}/BUY:{mname}", vmin=float(ratio.min()), vmax=float(ratio.max()),
                    lo=lo, hi=hi)
        tag = _range_tag(float(ratio.min()), float(ratio.max()), lo, hi)
        txt = (f"species {mname}: density {_rng(rho)} over its simulated {r[4] if len(r) > 4 else 'variable'} "
               f"{_rng(cs)} (DENSEREF {_g(dref)}, DRHODC {_g(drhodc)}, CRHOREF {_g(crhoref)}), {_rng(ratio)} x "
               "DENSEREF")
        if tag:
            tag = "FAIL" if float(ratio.min()) < DENS_FAIL[0] or float(ratio.max()) > DENS_FAIL[1] else "WARN"
            rep.add(tag, "range-density", m.name,
                    f"{txt}: outside {lo}..{hi} x ({src}). CRHOREF is the reference CONCENTRATION (usually 0), "
                    "DRHODC the slope; check both")
        else:
            rep.add("INFO", "range-density", m.name, txt)


def _ranges_transport(rep, sim, t):
    gwf, _ = flow_model_of(sim, t)
    base = gwf if gwf is not None else t
    spt, mpl, note = units(sim, base)
    g = t.grid
    if g is None:
        return
    act = _active_mask(t)
    st = t.pkg("MST6") or t.pkg("EST6")
    por = None
    if st is not None:
        por = arr_n(st, "porosity", g.nodes, t.ws, g.nlay)
        if por is not None:
            _report_range(rep, "range-porosity", f"{t.name}/{st.pname}", "porosity", por[act], 1.0, "porosity",
                          spatial=True)
    # dispersion
    for p in t.pkgs("DSP6", "CND6"):
        d = {nm: arr_n(p, nm, g.nodes, t.ws, g.nlay) for nm in ("alh", "alv", "ath1", "ath2", "atv", "diffc",
                                                                 "ktw", "kts")}
        alh = d.get("alh")
        if alh is not None:
            v = alh[act]
            _report_range(rep, "range-disp", f"{t.name}/{p.pname}", "ALH", v[v > 0], mpl, "alh")
            geo = Geom(t)
            if geo.ok:
                ext = max(float(np.ptp(geo.xc)) + geo.size.max(), float(np.ptp(geo.yc)) + geo.size.max())
                if v.size and float(v.max()) > ext:
                    rep.add("WARN", "range-disp", f"{t.name}/{p.pname}",
                            f"longitudinal dispersivity {_g(float(v.max()))} exceeds the model length {_g(ext)}: "
                            "dispersivity grows with the travel distance and stays well below it (Gelhar et al. "
                            "1992)")
            ath = d.get("ath1")
            if ath is not None:
                bad = act & (ath > alh * (1 + 1e-9)) & (alh >= 0)
                if bad.any():
                    rep.add("WARN", "range-disp", f"{t.name}/{p.pname}",
                            f"transverse dispersivity ATH1 {_rng(ath[bad])} exceeds the longitudinal ALH "
                            f"{_rng(alh[bad])} in {int(bad.sum())} cells: transverse is normally ~1/10 of "
                            "longitudinal (Gelhar et al. 1992). Swapped?")
        if p.ftype == "DSP6" and d.get("diffc") is not None:
            dc = d["diffc"][act]
            dc = dc[dc > 0]
            if dc.size:
                _report_range(rep, "range-disp", f"{t.name}/{p.pname}", "DIFFC", dc, mpl * mpl / spt, "diffc")
        if p.ftype == "CND6":
            _thermal(rep, t, p, d, act, spt, mpl)
    # decay, bulk density
    for p in t.pkgs("MST6", "IST6"):
        o = p.text.options()
        if "FIRST_ORDER_DECAY" in o:
            a = arr_n(p, "decay", g.nodes, t.ws, g.nlay)
            if a is not None:
                v = a[act & (a > 0)]
                if v.size:
                    hl = math.log(2.0) / v * spt / 86400.0
                    lo = RANGES["halflife"][0]
                    rep.measure("range-decay", f"{t.name}/{p.pname}", vmin=float(hl.min()), vmax=float(hl.max()),
                                lo=lo)
                    if float(hl.min()) < lo:
                        rep.add("WARN", "range-decay", f"{t.name}/{p.pname}",
                                f"first-order decay rate {_rng(v)} per model time unit = half-life {_rng(hl)} d, "
                                f"shorter than an hour ({RANGES['halflife'][3]}). A half-life entered as the rate, "
                                "or a rate per year entered per day?")
                    else:
                        rep.add("INFO", "range-decay", f"{t.name}/{p.pname}", f"half-life {_rng(hl)} d "
                                f"({_rng(hl / 365.25)} yr)")
        if "SORPTION" in o or p.ftype == "IST6":
            rb = arr_n(p, "bulk_density", g.nodes, t.ws, g.nlay)
            pp = arr_n(p, "porosity", g.nodes, t.ws, g.nlay) if p.ftype == "IST6" else por
            if rb is not None and pp is not None:
                sel = act & (rb > 0) & (pp < 1)
                if sel.any():
                    rs = rb[sel] / (1.0 - pp[sel])
                    _grain_density(rep, f"{t.name}/{p.pname}", rs, "bulk density / (1 - porosity)")
                    srt = (o.get("SORPTION") or ["LINEAR"])
                    kd = arr_n(p, "distcoef", g.nodes, t.ws, g.nlay)
                    if kd is not None and (not srt or srt[0].upper() == "LINEAR"):
                        s2 = sel & (kd > 0)
                        if s2.any():
                            # Kd in L/kg from the dimensionless rho_b Kd, with rho_b = 2.65 (1 - n) kg/L
                            kd_l = rb[s2] * kd[s2] / (2.65 * (1.0 - pp[s2]))
                            _report_range(rep, "range-sorption", f"{t.name}/{p.pname}",
                                          "Kd (as rho_b Kd / (2.65 (1 - n)) kg/L)", kd_l, 1.0, "kd",
                                          f"; retardation R = 1 + rho_b Kd / n = {_rng(1 + rb[s2] * kd[s2] / pp[s2])}"
                                          " (audit_defaults mst-kd-units judges R)")
    est = t.pkg("EST6")
    if est is not None:
        o = est.text.options()
        rhow = A._num((o.get("DENSITY_WATER") or ["1000"])[0]) or 1000.0
        rhos = arr_n(est, "density_solid", g.nodes, t.ws, g.nlay)
        if rhos is not None:
            r = rhos[act] / rhow
            r = r[np.isfinite(r) & (r > 0)]
            if r.size:
                _report_range(rep, "range-density", f"{t.name}/{est.pname}", "grain density / water density", r,
                              1.0, "grain_density")


def _grain_density(rep, where, rs, what):
    rs = rs[np.isfinite(rs) & (rs > 0)]
    if not rs.size:
        return
    lo, hi, unit, src = RANGES["grain_density"]
    med = float(np.median(rs))
    k = round(math.log10(med / 2.65) / 3.0) if med > 0 else 0          # unit: 2.65 x 1000^k
    scale = 2.65 * 1000.0 ** k / 2.65
    g = rs / scale
    rep.measure("range-density", where, vmin=float(g.min()), vmax=float(g.max()), lo=lo, hi=hi, k=k)
    if float(g.min()) < lo or float(g.max()) > hi:
        rep.add("WARN", "range-density", where,
                f"{what} = grain density {_rng(rs)} (= {_rng(g)} g/cm3 if the unit is 1000^{k} x g/cm3): outside "
                f"{lo}..{hi} g/cm3 ({src}). Bulk density and porosity inconsistent, or bulk density in another "
                "unit than Kd?")
    else:
        rep.add("INFO", "range-density", where, f"{what} = grain density {_rng(g)} g/cm3 (unit 1000^{k} x g/cm3)")


def _thermal(rep, t, cnd, d, act, spt, mpl):
    est = t.pkg("EST6")
    if est is None:
        return
    g = t.grid
    o = est.text.options()
    rhow = A._num((o.get("DENSITY_WATER") or ["1000"])[0]) or 1000.0
    cpw = A._num((o.get("HEAT_CAPACITY_WATER") or ["4184"])[0]) or 4184.0
    cps = arr_n(est, "heat_capacity_solid", g.nodes, t.ws, g.nlay)
    rhos = arr_n(est, "density_solid", g.nodes, t.ws, g.nlay)
    where = f"{t.name}/{cnd.pname}"
    conv = mpl * mpl / spt                                # model L2/T -> m2/s
    ej = 4184.0 / cpw                                     # J per model energy unit if cpw is 4184 J/kg/C x unit
    ktw, kts = d.get("ktw"), d.get("kts")
    if ktw is not None:
        kw = ktw[act]
        kw = kw[kw > 0]
        if kw.size:
            kap = kw / (rhow * cpw)
            _report_range(rep, "range-thermal", where, "KTW / (rhow cpw) (water thermal diffusivity)", kap, conv,
                          "kappa_w", f"; KTW = {_rng(kw * ej / spt * mpl)} W/m/K if cpw is in J/kg/C")
    if kts is not None and cps is not None and rhos is not None:
        sel = act & (kts > 0) & (cps > 0) & (rhos > 0)
        if sel.any():
            kap = kts[sel] / (rhos[sel] * cps[sel])
            _report_range(rep, "range-thermal", where, "KTS / (rhos cps) (grain thermal diffusivity)", kap, conv,
                          "kappa_s", f"; KTS = {_rng(kts[sel] * ej / spt * mpl)} W/m/K if cpw is in J/kg/C")
    if cps is not None:
        r = cps[act] / cpw
        r = r[r > 0]
        if r.size:
            _report_range(rep, "range-thermal", f"{t.name}/{est.pname}", "heat capacity ratio cps / cpw", r, 1.0,
                          "cp_ratio")


def _ranges_swf(rep, sim, m):
    """CHF / OLF / SWF: DFW MANNINGSN (with its TIME_ / LENGTH_CONVERSION) and ZDG rough (no conversion). The model's
    time unit: the DFW TIME_CONVERSION when it is given (units(); the TDIS label is inert, v2.6.3)."""
    spt, mpl, note = units(sim, m)
    if note:
        rep.add("INFO", "range", m.name, note)
    g = m.grid
    for p in m.packages:
        if p.ftype == "DFW6":
            cfac, cnote = _manning_factor(p, spt, mpl, sfr=False)
            n = None
            for nm in ("manningsn", "mannings_n", "manru"):
                for _, _, lines in p.text.block("GRIDDATA"):
                    for i, l in enumerate(lines):
                        t = A._tok(l)
                        if t and t[0].lower() == nm:
                            n, _ = A.read_array(lines, i + 1, 1, m.ws, False, 1)
                            if n is not None and t[0].lower() == nm:
                                # read the full array when it is not a constant
                                cnt = g.nodes if g is not None else 1
                                n2, _ = A.read_array(lines, i + 1, cnt, m.ws, False, 1)
                                n = n2 if n2 is not None else n
            if n is not None:
                _report_range(rep, "range-manning", f"{m.name}/{p.pname}", "Manning's n (effective)", n, cfac,
                              "manning", cnote)
        elif p.ftype == "ZDG6":
            vals = []
            for rows in A.period_rows(p.text, m.ws).values():
                for r in rows:
                    if len(r) >= 2:
                        v = A._num(r[-1])
                        if v is not None:
                            vals.append(v)
            if vals:
                fac = spt * (1.0 / mpl) ** (1.0 / 3.0)
                _report_range(rep, "range-manning", f"{m.name}/{p.pname}", "ZDG rough (effective; ZDG ignores "
                              "TIME_CONVERSION)", vals, fac, "manning")


# ================================================================================================
# driver
# ================================================================================================
GROUPS = ("balance", "direction", "range")


def check_sim(sim_dir: Path, only=GROUPS, ws_answer: Path | None = None) -> tuple[list[str], list[dict], Report]:
    rep = Report()
    sim_dir = Path(sim_dir)
    try:
        sim = A.load_sim(sim_dir)
    except Exception as e:  # noqa: BLE001
        rep.add("SKIP", "physics", sim_dir.name, f"simulation not read: {e}")
        return rep.text_lines(), rep.measures, rep
    steps = []
    if "balance" in only:
        steps.append(("balance", check_balance))
    if "direction" in only:
        steps += [("drawdown", lambda r, s: check_drawdown(r, s, ws_answer)), ("head-bounds", check_head_bounds),
                  ("transport-bounds", check_transport_bounds), ("plume-direction", check_plume)]
    if "range" in only:
        steps.append(("range", check_ranges))
    for name, fn in steps:
        t0 = time.time()
        try:
            fn(rep, sim)
        except Exception as e:  # noqa: BLE001
            rep.add("SKIP", name, sim_dir.name, f"check stopped: {type(e).__name__}: {e}")
        rep.measure("_time", name, seconds=round(time.time() - t0, 3))
    return rep.text_lines(), rep.measures, rep


def pick_sims(ws: Path, max_sims: int, all_sims: bool) -> tuple[list[Path], str]:
    """Simulations to check, chosen as finish_gate.py chooses its answer sources (fallback: the most recent)."""
    if (ws / "mfsim.nam").is_file():
        return [ws], ""
    try:
        import converge as C
        return C.pick_sims(ws, max_sims, all_sims)
    except Exception:  # noqa: BLE001
        sims = A.find_sims(ws)
        sims.sort(key=lambda s: (s / "mfsim.lst").stat().st_mtime if (s / "mfsim.lst").exists() else 0,
                  reverse=True)
        return sims[:1 if not all_sims else max_sims], "finish_gate not importable: the most recently run simulation"


def level(lines: list[str]) -> str:
    return "FAIL" if any(l.startswith("[FAIL]") for l in lines) else \
        "WARN" if any(l.startswith("[WARN]") for l in lines) else "ok"


def check_ws(ws: Path, max_sims: int = 4, all_sims: bool = False, only=GROUPS) -> dict:
    """{"level", "note", "sims": [{"sim", "lines", "measures", "seconds"}]} for a workspace (python API)."""
    ws = Path(ws).resolve()
    sims, note = pick_sims(ws, max_sims, all_sims)
    out, worst = [], "ok"
    for s in sims:
        t0 = time.time()
        lines, meas, _ = check_sim(s, only, ws_answer=ws if (ws / "answer.json").is_file() else None)
        lv = level(lines)
        worst = "FAIL" if "FAIL" in (worst, lv) else ("WARN" if "WARN" in (worst, lv) else worst)
        out.append({"sim": str(s.relative_to(ws)) if s != ws else ".", "lines": lines, "measures": meas,
                    "seconds": round(time.time() - t0, 3)})
    return {"level": worst, "note": note, "sims": out}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ws", type=Path)
    ap.add_argument("--sim", type=Path, action="append", default=[])
    ap.add_argument("--max-sims", type=int, default=4)
    ap.add_argument("--all-sims", action="store_true")
    ap.add_argument("--only", default=",".join(GROUPS))
    ap.add_argument("--json", type=Path)
    ap.add_argument("--no-info", action="store_true")
    a = ap.parse_args(argv)
    ws = a.ws.resolve()
    only = tuple(x.strip() for x in a.only.split(",") if x.strip())
    if a.sim:
        sims, note = [s.resolve() for s in a.sim], ""
    else:
        sims, note = pick_sims(ws, a.max_sims, a.all_sims)
    if note:
        print(f"physics: {note}")
    if not sims:
        print("[SKIP] physics: no simulation (mfsim.nam) under " + str(ws))
        return 0
    allj, worst = [], "ok"
    for s in sims:
        rel = s.relative_to(ws) if s != ws and ws in s.parents else s
        lines, meas, _ = check_sim(s, only, ws_answer=ws if (ws / "answer.json").is_file() else None)
        print(f"== {rel}")
        for l in lines:
            if a.no_info and l.startswith("[INFO]"):
                continue
            print(l)
        lv = level(lines)
        worst = "FAIL" if "FAIL" in (worst, lv) else ("WARN" if "WARN" in (worst, lv) else worst)
        allj.append({"sim": str(rel), "lines": lines, "measures": meas})
    print(f"physics: {len(sims)} simulation(s) -> {worst.upper() if worst != 'ok' else 'PASS'}")
    if a.json:
        a.json.write_text(json.dumps(allj, indent=1, default=float))
    return 1 if worst == "FAIL" else 0


if __name__ == "__main__":
    sys.exit(main())

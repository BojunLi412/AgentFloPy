"""Readers and analytical solutions for MF6 GWT dual-domain (IST) and mass-source (SRC) models.
Tested on MF6 6.8.1 / flopy 3.11.0 by scripts/selftest.py (every reader is compared there with an
independent number: the MF6 budget, rate x time, or the analytical solution).

The readers immobile_concentration, mass_inventory and ist_budget (and their helpers)
live in skills_v2/tools/mf6_read.py and are re-exported here under their old names; the analytical
solutions, immobile_series_at / final_cumulative and src_expected_mass (empty PERIOD blocks honoured, unlike
flopy's stress_period_data) are defined here. scripts/check_ist.py imports this module.

Index: function -> returns
  immobile_concentration(ws_or_file, time=None, model=None, package=None)
        -> IMMOBILE concentration array (nlay, nrow, ncol) / (nlay, 1, ncpl) from the IST cim file
           (the .ucn holds the MOBILE domain only); time="all" -> (times, arrays)
  immobile_series_at(ws, x, y, layer=0, model=None, package=None) -> (times, Cim) at (x, y) (DIS + DISV)
  mass_inventory(ws, time=None, model=None) -> dict of masses in the model (M): mobile_aqueous,
           mobile_sorbed, immobile_aqueous, immobile_sorbed, total, immobile_share
  ist_budget(ws, term, package=None, model=None, part="net", cumulative=True)
           -> IST package budget term from the .lst "MASS BUDGET FOR <IST>" table at the last step:
           STORAGE-AQUEOUS, STORAGE-SORBED, DECAY-AQUEOUS, DECAY-SORBED, MOBILE-DOMAIN
           (+ = IN column; the IST binary budget file stays EMPTY in MF6 6.8.1, use the .lst or budgetcsv)
  src_expected_mass(ws, package=None, model=None) -> {pname: sum of smassrate x multiplier x period length}
  props(ws, model=None) -> uniform-or-array model properties (bulk porosities, volfrac, zetaim, ...)
  mim_laplace(...), talbot(F, t), mim_breakthrough(...), mim_moments(...), wilson_miller(...)

Porosity convention (MF6 >= 6.4, verified): bulk mobile porosity = MST porosity x (1 - sum volfrac),
bulk immobile porosity = IST porosity x volfrac; bulk densities likewise per DOMAIN volume.

Usage:
    import sys; sys.path.insert(0, "<repo>/skills_v2/ist-builder"); from tools_ist import *
    cim = immobile_concentration("ws")                      # last saved time
    t, ci = immobile_series_at("ws", x=10.0, y=0.5)
    inv = mass_inventory("ws")                               # inv["immobile_share"]
    m_src = budget_term("ws/trans.lst", "SRC", 0, 100, package="SRC-1")   # mf6_read: mass in by SRC
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import mf6_read as R  # noqa: E402

DRY = 1e29


# ============================================================================ readers (from mf6_read)
immobile_concentration = R.immobile_concentration
mass_inventory = R.mass_inventory
ist_budget = R.ist_budget
_ws = R._ist_ws
load_sim = R._ist_load_sim
gwt_model = R._ist_gwt_model
gwf_of = R._ist_gwf_of
ist_packages = R._ist_packages
props = R._ist_props
sorbed = R._sorbed
cnc_mask = R._cnc_mask
lst_tables = R._lst_mass_tables
_opt = R._ist_opt
_saturation = R._ist_saturation
_cim_path = R._ist_cim_path
_ist_pick = R._ist_pick


def immobile_series_at(ws, x, y, layer=0, model=None, package=None):
    """(times, Cim) at (x, y) (x from the west edge, y from the SOUTH edge), interpolated like mf6_read.series_at."""
    path = _cim_path(ws, model, package)
    p = props(ws, model)
    grb = R._grb_of(_ws(ws), p["gwf"]) if p["gwf"] else None
    if grb is None:
        raise FileNotFoundError("no GWF .grb file found for this model")
    return R.series_at(str(path), str(grb), x, y, text="CIM", layer=layer)


def period_blocks(path) -> dict:
    """{0-based period: number of data rows} of every PERIOD block written in an MF6 list-input file (an empty
    block switches every entry off; flopy 3.11 drops empty blocks on load and repeats the earlier list)."""
    out, cur = {}, None
    try:
        lines = Path(path).read_text(errors="replace").splitlines()
    except OSError:
        return out
    for line in lines:
        s = line.split("#")[0].split("!")[0].strip()
        if not s:
            continue
        t = s.split()
        if t[0].upper() == "BEGIN" and len(t) > 2 and t[1].upper() == "PERIOD":
            cur = int(t[2]) - 1
            out[cur] = 0
        elif t[0].upper() == "END" and len(t) > 1 and t[1].upper() == "PERIOD":
            cur = None
        elif cur is not None:
            out[cur] += 1
    return out


def src_expected_mass(ws, package=None, model=None):
    """{pname: sum over stress periods of sum(smassrate x auxmultname value) x perlen} from the SRC input.
    List input persists into later periods until redefined, and an EMPTY PERIOD block switches the source off
    (MF6 rules). mf6_read.src_expected_mass reads flopy's stress_period_data, which drops empty blocks: bench
    HTR02 ({0: leak, 1: []}, 4 + 26 years) gave 90 000 g expected vs 12 000 g that MF6 applied (and should).
    Time-series names raise ValueError."""
    sim, gwt = gwt_model(ws, model)
    wsp = _ws(ws)
    perlen = [float(r[0]) for r in sim.tdis.perioddata.get_data()]
    out = {}
    for pk in gwt.packagelist:
        if pk.package_type.lower() != "src":
            continue
        if package is not None and pk.package_name.lower() != str(package).lower():
            continue
        mult = _opt(pk, "auxmultname")
        spd = pk.stress_period_data.get_data() or {}
        blocks = period_blocks(Path(wsp) / pk.filename) if getattr(pk, "filename", None) else {}
        cur, tot = None, 0.0
        for kper, L in enumerate(perlen):
            if kper in spd and spd[kper] is not None and len(spd[kper]):
                cur = spd[kper]
            elif blocks.get(kper) == 0:
                cur = None
            if cur is None or len(cur) == 0:
                continue
            rate = np.asarray(cur["smassrate"])
            if rate.dtype.kind not in "fi":
                raise ValueError(f"{pk.package_name}: time-series rates; expected mass not computed")
            m = np.asarray(cur[mult], float) if mult else 1.0
            tot += float(np.sum(rate * m)) * L
        out[pk.package_name.upper()] = tot
    return out


def final_cumulative(lst, table="ENTIRE MODEL"):
    """{(term, pkg): net cumulative IN - OUT} of the last printed table `table` (a pname for IST)."""
    tabs = lst_tables(lst)
    t = tabs.get(table.upper())
    if not t:
        raise KeyError(f"no 'MASS BUDGET FOR {table}' table in {lst} (set OC printrecord BUDGET); tables: {list(tabs)}")
    net = {}
    for term, pkg, part, cum, _ in t[-1][2]:
        net[(term, pkg)] = net.get((term, pkg), 0.0) + (cum if part == "IN" else -cum)
    return net


# ============================================================================ analytical solutions
def talbot(F, t, M=24):
    """Fixed-Talbot numerical inversion of the Laplace transform F(s) (vectorised in s) at times t > 0."""
    t = np.atleast_1d(np.asarray(t, float))
    out = np.zeros_like(t)
    th = np.arange(1, M) * np.pi / M
    cot = 1.0 / np.tan(th)
    sig = th + (th * cot - 1.0) * cot
    for i, ti in enumerate(t):
        if ti <= 0:
            continue
        r = 2.0 * M / (5.0 * ti)
        s = r * th * (cot + 1j)
        with np.errstate(over="ignore", invalid="ignore"):
            terms = np.real(np.exp(ti * s) * F(s) * (1 + 1j * sig))
        terms = np.nan_to_num(terms, nan=0.0, posinf=0.0, neginf=0.0)
        f0 = np.real(F(np.array([r + 0j]))[0])
        out[i] = r / M * (0.5 * f0 * np.exp(r * ti) + terms.sum())
    return out


def mim_laplace(x, q, thm, D, zeta, thim, Rm=1.0, Rim=1.0, km=0.0, kim=0.0, c_in=1.0, cm0=0.0, cim0=0.0):
    """Laplace transform of the mobile concentration at x for the 1D mobile-immobile model
    (van Genuchten & Wierenga 1976) on a semi-infinite column with a FLUX inlet (WEL/CHD + SSM):
        thm Rm dC/dt + thim Rim dCim/dt = thm D C'' - q C' - km C - kim Cim
        thim Rim dCim/dt = zeta (C - Cim) - kim Cim
    thm, thim, zeta, km, kim per CELL (bulk) volume; step inlet c_in from t = 0; uniform initial cm0, cim0."""
    a = thm * D

    def F(s):
        den = thim * Rim * s + zeta + kim
        g = thm * Rm * s + km + zeta * (thim * Rim * s + kim) / den
        r = (q - np.sqrt(q * q + 4.0 * a * g)) / (2.0 * a)
        cp = (thm * Rm * cm0 + zeta * thim * Rim * cim0 / den) / g      # uniform particular solution
        return cp + (q * c_in / s - q * cp) / (q - a * r) * np.exp(r * x)
    return F


def mim_breakthrough(t, x, q, thm, D, zeta, thim, pulse=None, **kw):
    """Mobile C(x, t); pulse = T0 for an inlet pulse of duration T0 (superposition of two steps)."""
    t = np.asarray(t, float)
    F = mim_laplace(x, q, thm, D, zeta, thim, **kw)
    c = talbot(F, t)
    if pulse:
        kw0 = dict(kw)
        kw0["cm0"] = kw0["cim0"] = 0.0
        F0 = mim_laplace(x, q, thm, D, zeta, thim, **kw0)
        late = t > pulse
        c[late] -= talbot(F0, t[late] - pulse)
    return c


def mim_moments(x, q, thm, thim, alpha_l, zeta, T0, Rm=1.0, Rim=1.0):
    """Closed-form mean and variance of the arrival time of a pulse (length T0) at x, resident
    concentration, flux inlet, no decay (cumulants of the Laplace solution above; D = alpha_l q / thm):
        mean = Theta (x + aL)/q + T0/2,  Theta = thm Rm + thim Rim
        var  = 2 (x + aL)(beta/q + aL Theta^2/q^2) + 3 aL^2 Theta^2/q^2 + T0^2/12,  beta = (thim Rim)^2/zeta"""
    Th = thm * Rm + thim * Rim
    beta = (thim * Rim) ** 2 / zeta if zeta > 0 else 0.0
    mean = Th * (x + alpha_l) / q + T0 / 2.0
    var = 2 * (x + alpha_l) * (beta / q + alpha_l * Th ** 2 / q ** 2) + 3 * alpha_l ** 2 * Th ** 2 / q ** 2 + T0 ** 2 / 12
    return mean, var


def hantush_w(u, b):
    """Hantush leaky well function W(u, b) = int_u^inf exp(-y - b^2/(4y)) / y dy."""
    from scipy.integrate import quad
    f = lambda z: np.exp(-np.exp(z) - b * b / (4.0 * np.exp(z)))          # y = e^z
    return quad(f, math.log(u), math.log(u) + 60.0, limit=200)[0]


def wilson_miller(dx, dy, t, mdot, b, theta, v, DL, DT):
    """Continuous point source of mdot (M/T) through a layer of thickness b in uniform flow v along +x
    (Wilson & Miller 1978), no decay/retardation. dx, dy: distance from the source."""
    B = 2.0 * DL / v
    r = math.sqrt(dx * dx + dy * dy * DL / DT)
    t = np.atleast_1d(np.asarray(t, float))
    pre = mdot / (4.0 * math.pi * b * theta * math.sqrt(DL * DT)) * math.exp(dx / B)
    return np.array([pre * hantush_w(r * r / (4.0 * DL * ti), r / B) if ti > 0 else 0.0 for ti in t])


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="print the immobile concentration and mass inventory of WS")
    ap.add_argument("ws")
    ap.add_argument("--model")
    a = ap.parse_args()
    print(mass_inventory(a.ws, model=a.model))

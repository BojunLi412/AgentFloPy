"""Analytical solutions and readers for MF6 GWT reactive transport (MST sorption isotherms, zero- and
first-order decay in both phases, decay chains through SRC). Tested on MF6 6.8.1 / flopy 3.11.0 by
scripts/selftest.py (every function is compared there with an MF6 run or an independent number).

Units: any consistent set; the skill uses m, d, g, kg of solid (C g/m3, rho_b kg/m3, Kd m3/kg, S g/kg).

Index: function -> returns
  isotherm(c, sorption, kd, sp2)          -> sorbed concentration S (M solute / M solid) of the MF6 isotherms:
                                             linear Kd C, freundlich Kd C^sp2, langmuir Kd sp2 C / (1 + Kd C)
  retardation(theta, rhob, kd)            -> R = 1 + rho_b Kd / theta
  rate_from_halflife(t_half)              -> ln 2 / t_half
  effective_rate(theta, rhob, kd, lam, lams) -> (lam theta + lams rho_b Kd) / (theta + rho_b Kd): decay rate of the
                                             TOTAL (aqueous + sorbed) mass, linear isotherm
  column_breakthrough(t, x, q, theta, alpha_l, c0, R=1, k=0, diffc=0, ci=0)
                                          -> C(x, t), 1D semi-infinite column, FLUX inlet (WEL/CHD + SSM), linear
                                             sorption + first-order decay k = lam theta + lams rho_b Kd (per bulk
                                             volume), uniform initial C ci; Laplace domain + fixed Talbot inversion
  steady_profile(x, q, theta, alpha_l, c0, k, diffc=0) -> steady C(x) of the same column (flux inlet)
  freundlich_wave(x, t, q, theta, rhob, kf, n, alpha_l, c0, x_mass=None)
                                          -> traveling-wave C(x) of a Freundlich (n < 1) front: speed
                                             u = q C0 / (theta C0 + rho_b Kf C0^n), closed-form shape
  freundlich_wave_width(alpha_l, beta, n, lo=0.1, hi=0.9) -> x(lo) - x(hi) of that wave
  langmuir_batch(m, theta, rhob, kl, sbar) -> C for a total mass m per bulk volume (theta C + rho_b S(C) = m)
  batch_series(t, ...)                    -> C(t) of a closed cell (no flow) with any isotherm, zero/first-order
                                             decay in both phases and a piecewise-constant mass source (ODE)
  bateman(t, ma0, ka, kb, y=1)            -> daughter mass M_B(t) of A -> B (k = effective total-mass rates)
  bateman_discrete(nstep, dt, ma0, ka, kb, y=1, lag=False) -> M_B after each implicit (backward Euler) step with
                                             the source of the same step, or of the previous step (lag=True)
  chain_sources(cells_rates, species)     -> (stress_period_data rows, aux names) of ONE source package that
                                             carries one aux column per species (v2.7, P20); with
                                             ssm_sources(pname, species) -> {species: SSM sources row}
  READERS (in skills_v2/tools/mf6_read.py, re-exported here: isotherm, sorbate, decay_series)
  sorbate(ws_or_file, time=None, model=None) -> S array from the MST sorbate file (text "SORBATE"), M/M
  decay_series(ws, model=None, phase="both") -> (times, dt, decay rate M/T > 0 per step) from the .lst
  species_mass(ws, model=None, time=None, initial=False) -> mf6_read.mass_inventory (aqueous / sorbed / total)
  mst_props(ws, model=None)               -> model properties (mf6_read._ist_props): theta_m, rho, kd, sp2, lam, ...

Usage:
    import sys; sys.path.insert(0, "<repo>/skills_v2/reactive-builder"); from tools_reactive import *
    c = column_breakthrough(t, 5.05, 0.1, 0.25, 0.1, 1.0, R=1.795)
    s = sorbate("ws")                         # needs MST sorbate_filerecord
    t, dt, r = decay_series("ws", model="parent")
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import mf6_read as R  # noqa: E402

DRY = R.DRY
mst_props = R._ist_props
species_mass = R.mass_inventory


# ============================================================================ basics
isotherm = R.isotherm          # MF6 MST isotherms (gwt-mst): S per mass of solid; C < 0 is treated as 0


def retardation(theta, rhob, kd):
    return 1.0 + rhob * kd / theta


def rate_from_halflife(t_half):
    return math.log(2.0) / t_half


def effective_rate(theta, rhob, kd, lam, lams):
    return (lam * theta + lams * rhob * kd) / (theta + rhob * kd)


# ============================================================================ 1D column, linear sorption, decay
def talbot(F, t, M=32):
    """Fixed-Talbot inversion of F(s) (vectorised in s) at t > 0."""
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


def column_breakthrough(t, x, q, theta, alpha_l, c0, R=1.0, k=0.0, diffc=0.0, ci=0.0):
    """C(x, t) for theta R dC/dt = theta D C'' - q C' - k C on x > 0, flux inlet q c0 = q C - theta D C' at x = 0,
    C(x, 0) = ci, D = alpha_l q / theta + diffc. k = lam theta + lams rho_b Kd (both per bulk volume)."""
    a = alpha_l * q + theta * diffc                       # theta D

    def F(s):
        g = theta * R * s + k
        r = (q - np.sqrt(q * q + 4.0 * a * g)) / (2.0 * a)
        cp = theta * R * ci / g                           # uniform particular solution (initial C, decaying)
        return cp + (q * c0 / s - q * cp) / (q - a * r) * np.exp(r * x)
    return talbot(F, t)


def steady_profile(x, q, theta, alpha_l, c0, k, diffc=0.0):
    """Steady C(x) of the flux-inlet column with first-order loss k (per bulk volume):
    C = c0 q / (q - a r) exp(r x), r = (q - sqrt(q^2 + 4 a k)) / (2 a), a = theta D. Without dispersion
    C = c0 exp(-k x / q) = c0 exp(-(lam + lams rho_b Kd / theta) x / v): R appears only if the sorbed phase decays."""
    x = np.asarray(x, float)
    a = alpha_l * q + theta * diffc
    if a <= 0:
        return c0 * np.exp(-k * x / q)
    r = (q - math.sqrt(q * q + 4.0 * a * k)) / (2.0 * a)
    return c0 * q / (q - a * r) * np.exp(r * x)


# ============================================================================ Freundlich traveling wave
def freundlich_wave_params(q, theta, rhob, kf, n, c0):
    """(u, beta): front speed u = q c0 / (theta c0 + rho_b kf c0^n) and the shape factor
    beta = u rho_b kf c0^(n-1) / q of alpha_l dc/dz = beta (c - c^n), c = C/c0, z = x - u t."""
    u = q * c0 / (theta * c0 + rhob * kf * c0 ** n)
    return u, u * rhob * kf * c0 ** (n - 1.0) / q


def freundlich_wave_width(alpha_l, beta, n, lo=0.1, hi=0.9):
    """Distance between c = lo and c = hi on the traveling wave (constant in time for n < 1)."""
    z = lambda c: alpha_l / (beta * (1.0 - n)) * math.log(1.0 - c ** (1.0 - n))   # noqa: E731
    return z(lo) - z(hi)


def freundlich_wave(x, q, theta, rhob, kf, n, alpha_l, c0, x_mass):
    """Traveling-wave C(x) whose mass-equivalent sharp-front position is x_mass, i.e. it holds the same mass
    (theta C + rho_b S) as a step C0 from 0 to x_mass (set x_mass = u t for a flux inlet, no decay).
    Shape (closed form, n < 1, alpha_l > 0): c = (1 - exp(beta (1 - n) (z - z0) / alpha_l))^(1/(1-n)) for z < z0."""
    u, beta = freundlich_wave_params(q, theta, rhob, kf, n, c0)
    m = 1.0 - n
    lam = beta * m / alpha_l

    def shape(z):                                         # z relative to the toe z0 = 0
        e = np.exp(np.minimum(lam * z, 0.0))
        return np.where(z < 0, np.clip(1.0 - e, 0.0, 1.0) ** (1.0 / m), 0.0)
    # mass deficit of the wave relative to a step at the toe: int_{-inf}^0 [F(1) - F(c)] dz, F = theta c0 c + rho_b S
    zz = np.linspace(-60.0 / lam, 0.0, 20001)
    cc = shape(zz)
    F1 = theta * c0 + rhob * kf * c0 ** n
    Fc = theta * c0 * cc + rhob * kf * (c0 * cc) ** n
    deficit = np.trapezoid(F1 - Fc, zz) / F1
    z0 = x_mass + deficit                                 # toe position
    return c0 * shape(np.asarray(x, float) - z0)


# ============================================================================ batch reactors
def langmuir_batch(m, theta, rhob, kl, sbar):
    """C solving theta C + rho_b kl sbar C / (1 + kl C) = m (total mass per bulk volume)."""
    m = np.asarray(m, float)
    a = theta * kl
    b = theta + rhob * kl * sbar - kl * m
    return (-b + np.sqrt(b * b + 4.0 * a * m)) / (2.0 * a)


def _c_of_mass(m, theta, rhob, sorption, kd, sp2):
    """Invert theta C + rho_b S(C) = m for C >= 0 (monotone)."""
    from scipy.optimize import brentq
    if m <= 0:
        return 0.0
    if not sorption or kd == 0:
        return m / theta
    if sorption.lower() == "linear":
        return m / (theta + rhob * kd)
    if sorption.lower() == "langmuir":
        return float(langmuir_batch(m, theta, rhob, kd, sp2))
    f = lambda c: theta * c + rhob * float(isotherm(c, sorption, kd, sp2)) - m       # noqa: E731
    return brentq(f, 0.0, m / theta * (1 + 1e-12) + 1e-300, xtol=1e-14, rtol=1e-13)


def batch_series(t, c_init, theta, rhob=0.0, sorption=None, kd=0.0, sp2=0.0, order=None, lam=0.0, lams=0.0,
                 src=None):
    """C(t) of one closed cell of unit volume (no flow): d/dt [theta C + rho_b S(C)] = src(t) - loss, with
    order=1: loss = lam theta C + lams rho_b S; order=0: loss = lam theta + lams rho_b while C > 0 (MF6 stops
    zero-order decay at C = 0; negative rates = production, unbounded). src: callable(t) -> mass rate per bulk
    volume, or None. Continuous time (scipy solve_ivp), so the MF6 time-step error is part of the comparison."""
    from scipy.integrate import solve_ivp
    t = np.asarray(t, float)
    cm = lambda m: _c_of_mass(m, theta, rhob, sorption, kd, sp2)      # noqa: E731
    m0 = theta * c_init + rhob * float(isotherm(c_init, sorption, kd, sp2))

    def rhs(tt, y):
        c = cm(y[0])
        s = float(isotherm(c, sorption, kd, sp2))
        if order == 1:
            loss = lam * theta * c + lams * rhob * s
        elif order == 0:
            loss = lam * theta + lams * rhob
            if loss > 0 and c <= 0:
                loss = 0.0
        else:
            loss = 0.0
        return [(src(tt) if src else 0.0) - loss]

    sol = solve_ivp(rhs, (0.0, float(t.max())), [m0], t_eval=np.sort(np.unique(np.r_[0.0, t])), max_step=0.05,
                    rtol=1e-9, atol=1e-12)
    mt = np.interp(t, sol.t, sol.y[0])
    return np.array([cm(max(m, 0.0)) for m in mt])


# ============================================================================ decay chain
def bateman(t, ma0, ka, kb, y=1.0):
    """Daughter mass M_B(t) for A -> B with total-mass decay rates ka, kb (effective_rate), M_B(0) = 0,
    y = mass of B formed per mass of A decayed."""
    t = np.asarray(t, float)
    if abs(ka - kb) < 1e-14:
        return y * ma0 * ka * t * np.exp(-ka * t)
    return y * ma0 * ka / (kb - ka) * (np.exp(-ka * t) - np.exp(-kb * t))


def bateman_discrete(nstep, dt, ma0, ka, kb, y=1.0, lag=False):
    """M_B after steps 1..nstep of the backward-Euler scheme MF6 uses: M_A^n = M_A^(n-1) / (1 + ka dt);
    M_B^n (1 + kb dt) = M_B^(n-1) + dt y ka M_A^m with m = n (same step) or n - 1 (lag=True)."""
    ma, mb, out = ma0, 0.0, []
    for _ in range(nstep):
        ma_new = ma / (1.0 + ka * dt)
        mb = (mb + dt * y * ka * (ma if lag else ma_new)) / (1.0 + kb * dt)
        ma = ma_new
        out.append(mb)
    return np.array(out)


# ============================================================================ readers
# sorbate, decay_series (and isotherm above) live in skills_v2/tools/mf6_read.py; re-exported here.
sorbate = R.sorbate
decay_series = R.decay_series
_sorb_path = R._sorb_path


def period_blocks(path) -> dict:
    """{0-based period: number of data rows} of every PERIOD block written in an MF6 list-input file.
    MF6: a block replaces the list of the earlier periods, an EMPTY block switches every entry off, a period
    without a block repeats the last list. flopy 3.11 drops empty blocks on load (its stress_period_data then
    repeats the earlier list: an SRC written {0: rows, 1: []} reads as active in both periods)."""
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


def period_lists(ws, pk, nper) -> list:
    """Per period (0..nper-1) the list in effect of flopy package pk (a recarray, or None when off), with MF6's
    persistence rules and empty PERIOD blocks honoured (see period_blocks)."""
    spd = pk.stress_period_data.get_data() or {}
    fn = getattr(pk, "filename", None)
    blocks = period_blocks(Path(ws) / fn) if fn else {}
    out, cur = [], None
    for k in range(nper):
        if k in spd and spd[k] is not None and len(spd[k]):
            cur = spd[k]
        elif blocks.get(k) == 0:
            cur = None
        out.append(cur)
    return out


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="print the solute mass (aqueous / sorbed) of WS")
    ap.add_argument("ws")
    ap.add_argument("--model")
    a = ap.parse_args()
    print(species_mass(a.ws, model=a.model))


def chain_sources(cells_rates, species):
    """One source package for a chain or several species (v2.7, P20, step 2b HTR01 / MTR05): ONE GWF, one package
    whose rows carry an aux column per species, so each species' SSM reads its own source concentration.
        cells_rates: [(cellid, rate, {species: C, ...}), ...]  (a species missing in a row gets 0)
        species:     ["PCE", "TCE", "DCE"]
    Returns (rows, auxiliary): rows = [[cellid, rate, C_PCE, C_TCE, C_DCE], ...] for stress_period_data and the
    aux names for auxiliary=. Use the same rows in every species' simulation (sequential passes) or build one
    simulation with one GWT per species; each GWT SSM then gets ssm_sources(pname, species)[its species]."""
    sp = [str(x).upper() for x in species]
    rows = []
    for cellid, rate, conc in cells_rates:
        c = {str(k).upper(): float(v) for k, v in (conc or {}).items()}
        unknown = set(c) - set(sp)
        if unknown:
            raise KeyError(f"species {sorted(unknown)} not in {sp}")
        rows.append([cellid, float(rate)] + [c.get(x, 0.0) for x in sp])
    return rows, sp


def ssm_sources(pname, species):
    """{species: [pname, "AUX", species]}: the SSM `sources` row of each species' GWT model (one aux per species)."""
    return {str(x).upper(): [pname, "AUX", str(x).upper()] for x in species}


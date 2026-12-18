"""Convert a quantity to model units (m, d, kg, J, deg C) and print what was done. MF6 converts nothing.

Command line (quote the quantity):
  python units.py "4 in/yr" m/d                      recharge
  python units.py "650 gpm" m3/d                     US gallons (impgal / ukgal for imperial)
  python units.py "3e-4 cm/s" m/d                    hydraulic conductivity
  python units.py "60 ft/d" m/d
  python units.py "3e-4" 1/m --thickness "25 m"      storativity S -> specific storage Ss = S/b
  python units.py "1e-5 1/m" 1 --thickness "25 m"    Ss -> S = Ss*b
  python units.py "500 m2/d" m/d --thickness "20 m"  transmissivity -> K;  "2e-4 1/d" m/d -b "5 m": leakance -> Kv
  python units.py "68 F" C                           absolute temperature (alone); inside a unit F, C, K are differences
  python units.py "2.6 W/m/K" J/d/m/C                thermal conductivity for GWE in days (x 86400)
  python units.py "0.85 kJ/kg/K" J/kg/C              heat capacity (x 1000)
  python units.py "45 m3/h" m3/d;  "3 acre-ft/yr" m3/d;  "2 cfs" m3/d;  "1.5 MGD" m3/d
  python units.py "10 mg/L NO3-N" "mg/L NO3"         nitrate as N -> as NO3 (x 4.427); also "as N", PO4-P, NH4-N
  python units.py "20 t/yr NaCl" "g/d Cl"            a compound's load as the ion it contains (x 0.6066; v2.7)
  python units.py "5 ppb" ug/L;  "100 psi" m         (ppm = mg/L and psi -> m of water use rho_w = 1000 kg/m3)
  python units.py "1.2 MWh" J;  "100 W" J/d
  python units.py --list                             every unit name
Options: --year 365 (default 1 yr = 365.25 d, printed whenever a year is used), --thickness / -b "25 m".

Python:
  import sys; sys.path.insert(0, "<repo>/skills_v2/tools"); from units import convert
  q = convert("650 gpm", "m3/d")                          # 3543.6..., a float
  ss = convert("3e-4", "1/m", thickness="25 m")           # 1.2e-05
  r = convert("300 mm/yr", "m/d", year_days=365)          # 8.219e-04
  convert("650 gpm", "m3/d", verbose=True)                # also prints the explanation line
Unit expressions: m3/d, m^3/d, m³/d, J/d/m/C, W/(m K), kg m-3, 1/d, "m per day". After "/" the following
factors stay in the denominator until the next "/" ("W/m K" = W/(m K)). Case matters: mL vs ML (megalitre).
"""
from __future__ import annotations

import argparse
import math
import re
import sys

# --------------------------------------------------------------------------- unit table
# dims = (L, M, T, Theta); factor = value of 1 unit in SI (m, kg, s, K)
_L, _M, _T, _TH = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
_D0 = (0, 0, 0, 0)
_V = (3, 0, 0, 0)
_E = (2, 1, -2, 0)
_P = (2, 1, -3, 0)
_PR = (-1, 1, -2, 0)
USGAL = 3.785411784e-3
IMPGAL = 4.54609e-3
DAY = 86400.0

_UNITS = {
    # length
    "m": (1.0, _L), "km": (1e3, _L), "cm": (1e-2, _L), "mm": (1e-3, _L), "um": (1e-6, _L), "µm": (1e-6, _L),
    "ft": (0.3048, _L), "foot": (0.3048, _L), "feet": (0.3048, _L), "in": (0.0254, _L), "inch": (0.0254, _L),
    "inches": (0.0254, _L), "yd": (0.9144, _L), "mi": (1609.344, _L), "mile": (1609.344, _L),
    "miles": (1609.344, _L), "meter": (1.0, _L), "meters": (1.0, _L), "metre": (1.0, _L), "metres": (1.0, _L),
    # area
    "ha": (1e4, (2, 0, 0, 0)), "hectare": (1e4, (2, 0, 0, 0)), "hectares": (1e4, (2, 0, 0, 0)),
    "acre": (4046.8564224, (2, 0, 0, 0)), "acres": (4046.8564224, (2, 0, 0, 0)), "ac": (4046.8564224, (2, 0, 0, 0)),
    # volume
    "L": (1e-3, _V), "l": (1e-3, _V), "liter": (1e-3, _V), "liters": (1e-3, _V), "litre": (1e-3, _V),
    "litres": (1e-3, _V), "mL": (1e-6, _V), "ml": (1e-6, _V), "ML": (1e3, _V), "kL": (1.0, _V),
    "gal": (USGAL, _V), "usgal": (USGAL, _V), "gallon": (USGAL, _V), "gallons": (USGAL, _V),
    "impgal": (IMPGAL, _V), "ukgal": (IMPGAL, _V), "Mgal": (1e6 * USGAL, _V), "MG": (1e6 * USGAL, _V),
    "cf": (0.3048 ** 3, _V), "af": (1233.48183754752, _V), "acft": (1233.48183754752, _V),
    "acre-ft": (1233.48183754752, _V), "acre-feet": (1233.48183754752, _V), "acre-foot": (1233.48183754752, _V),
    # time (yr is set from year_days at parse time)
    "s": (1.0, _T), "sec": (1.0, _T), "second": (1.0, _T), "seconds": (1.0, _T),
    "min": (60.0, _T), "minute": (60.0, _T), "minutes": (60.0, _T),
    "h": (3600.0, _T), "hr": (3600.0, _T), "hrs": (3600.0, _T), "hour": (3600.0, _T), "hours": (3600.0, _T),
    "d": (DAY, _T), "day": (DAY, _T), "days": (DAY, _T), "wk": (7 * DAY, _T), "week": (7 * DAY, _T),
    "weeks": (7 * DAY, _T),
    # mass
    "kg": (1.0, _M), "g": (1e-3, _M), "mg": (1e-6, _M), "ug": (1e-9, _M), "µg": (1e-9, _M), "mcg": (1e-9, _M),
    "ng": (1e-12, _M), "lb": (0.45359237, _M), "lbs": (0.45359237, _M), "t": (1e3, _M), "tonne": (1e3, _M),
    "tonnes": (1e3, _M),
    # temperature (as a difference inside compound units; absolute only when it is the whole unit)
    "K": (1.0, _TH), "C": (1.0, _TH), "degC": (1.0, _TH), "°C": (1.0, _TH), "F": (5.0 / 9.0, _TH),
    "degF": (5.0 / 9.0, _TH), "°F": (5.0 / 9.0, _TH), "kelvin": (1.0, _TH), "celsius": (1.0, _TH),
    # energy, power, pressure
    "J": (1.0, _E), "kJ": (1e3, _E), "MJ": (1e6, _E), "GJ": (1e9, _E), "Wh": (3600.0, _E), "kWh": (3.6e6, _E),
    "MWh": (3.6e9, _E), "GWh": (3.6e12, _E), "cal": (4.184, _E), "kcal": (4184.0, _E), "BTU": (1055.05585262, _E),
    "Btu": (1055.05585262, _E), "W": (1.0, _P), "kW": (1e3, _P), "MW": (1e6, _P), "GW": (1e9, _P),
    "Pa": (1.0, _PR), "kPa": (1e3, _PR), "MPa": (1e6, _PR), "bar": (1e5, _PR), "atm": (101325.0, _PR),
    "psi": (6894.757293168, _PR),
    # dimensionless
    "%": (0.01, _D0), "percent": (0.01, _D0), "-": (1.0, _D0),
}
# names that expand to an expression
_ALIAS = {
    "gpm": "gal/min", "gpd": "gal/d", "gph": "gal/h", "mgd": "Mgal/d", "MGD": "Mgal/d", "cfs": "ft3/s",
    "cfd": "ft3/d", "cms": "m3/s", "lps": "L/s", "Lps": "L/s", "afy": "af/yr", "AFY": "af/yr",
    "ppm": "mg/L", "ppb": "ug/L", "darcy_day": "m/d",
}
_NOTES = {
    "gal": "gal = US gallon 3.785411784 L (use impgal for 4.54609 L)", "gpm": "gpm = US gal/min",
    "gallon": "gallon = US gallon 3.785411784 L (impgal: 4.54609 L)",
    "gallons": "gallon = US gallon 3.785411784 L (impgal: 4.54609 L)", "usgal": "usgal = 3.785411784 L",
    "impgal": "impgal = imperial gallon 4.54609 L", "ukgal": "ukgal = imperial gallon 4.54609 L",
    "gpd": "gpd = US gal/d", "mgd": "MGD = million US gal/d", "MGD": "MGD = million US gal/d",
    "Mgal": "Mgal = million US gal",
    "ppm": "ppm taken as mg/L (dilute water, 1 kg/L)", "ppb": "ppb taken as ug/L (dilute water)",
    "BTU": "BTU = IT BTU 1055.056 J", "cal": "cal = thermochemical 4.184 J",
}
_SUP = str.maketrans({"²": "^2", "³": "^3", "⁻": "^-", "¹": "1", "μ": "µ", "·": "*", "×": "*", "−": "-"})


def _year(year_days):
    return (year_days * DAY, _T)


def _lookup(name, year_days, notes):
    if name in ("yr", "y", "a", "year", "years", "annum"):
        notes.add(f"1 yr = {year_days:g} d" + ("" if year_days != 365.25 else
                                                " (pass --year 365 / year_days=365 for 365-day years)"))
        return _year(year_days)
    if name in ("mo", "month", "months"):
        notes.add(f"1 month = {year_days:g}/12 d")
        return (year_days * DAY / 12.0, _T)
    if name in _NOTES:
        notes.add(_NOTES[name])
    if name in _UNITS:
        return _UNITS[name]
    if name.lower() in _UNITS and name.lower() not in ("ml", "t", "c", "k", "f", "g", "l"):
        return _UNITS[name.lower()]
    raise ValueError(f"unknown unit {name!r} (python units.py --list shows the known names)")


_NUMTOK = re.compile(r"\d+\.?\d*(?:[eE][-+]?\d+)?|\.\d+")
_EXPTOK = re.compile(r"\^?(-?\d+(?:\.\d+)?)")


def _isname(c):
    return c.isalpha() or c in "µ°%"


def _tokens(expr):
    """Unit expression -> tokens: names, numbers, '(', ')', '/', '*', '^p' (exponent)."""
    s = expr.translate(_SUP).strip()
    s = re.sub(r"\bper\b", "/", s)
    s = re.sub(r"\bU\.?S\.?\s*gal(?:lons?)?\b", "usgal", s)
    s = re.sub(r"\b(?:imperial|imp\.?|UK|U\.K\.)\s*gal(?:lons?)?\b", "impgal", s)
    s = re.sub(r"\bdeg\s*([CF])\b", r"deg\1", s)
    s = re.sub(r"°\s+([CF])", r"°\1", s)
    s = re.sub(r"\bsquare\s+(\w+)", r"\1^2", s)
    s = re.sub(r"\bcubic\s+(\w+)", r"\1^3", s)
    out, i, n = [], 0, len(s)
    while i < n:
        c = s[i]
        if c.isspace():
            i += 1
        elif c in "()/*":
            out.append(c)
            i += 1
        elif c == "^":
            m = _EXPTOK.match(s, i)
            if not m:
                raise ValueError(f"bad exponent in {expr!r}")
            out.append("^" + m.group(1))
            i = m.end()
        elif c.isdigit() or c == ".":
            m = _NUMTOK.match(s, i)
            out.append(m.group(0))
            i = m.end()
        elif _isname(c) or c == "-" and i + 1 < n and _isname(s[i + 1]) and not out:
            j = i + 1
            while j < n and (_isname(s[j]) or (s[j] == "-" and j + 1 < n and _isname(s[j + 1]))):
                j += 1
            out.append(s[i:j])
            m = _EXPTOK.match(s, j)                      # m3, s-1, ft2 (exponent written without ^)
            if m and m.group(0) and not s[j:].startswith("^"):
                out.append("^" + m.group(1))
                j = m.end()
            i = j
        elif c == "-" and s.strip() == "-":
            out.append("-")
            i += 1
        else:
            raise ValueError(f"cannot read unit expression {expr!r} at {s[i:]!r}")
    return out


def _parse_unit(expr, year_days=365.25, notes=None):
    """(factor to SI, dims, n_tokens) of a unit expression."""
    notes = set() if notes is None else notes
    if expr is None or str(expr).strip() in ("", "1", "-"):
        return 1.0, _D0, 0
    toks = _tokens(str(expr))

    def expand(name):
        if name in _ALIAS:
            f, d, _ = _parse_unit(_ALIAS[name], year_days, notes)
            if name in _NOTES:
                notes.add(_NOTES[name])
            return f, d
        return _lookup(name, year_days, notes)

    pos = 0

    def group():                       # one factor with optional exponent
        nonlocal pos
        t = toks[pos]
        if t == "(":
            pos += 1
            f, d = seq()
            if pos >= len(toks) or toks[pos] != ")":
                raise ValueError(f"unbalanced parentheses in {expr!r}")
            pos += 1
        elif re.fullmatch(r"[0-9.]+(?:[eE][-+]?\d+)?", t):
            f, d = float(t), _D0
            pos += 1
        else:
            f, d = expand(t)
            pos += 1
        if pos < len(toks) and toks[pos].startswith("^"):
            p = float(toks[pos][1:])
            f, d = f ** p, tuple(x * p for x in d)
            pos += 1
        return f, d

    def seq():
        nonlocal pos
        f, d, sign = 1.0, list(_D0), 1
        while pos < len(toks) and toks[pos] != ")":
            t = toks[pos]
            if t == "/":
                sign = -1
                pos += 1
                continue
            if t == "*":
                pos += 1
                continue
            g, gd = group()
            f *= g ** sign
            d = [a + sign * b for a, b in zip(d, gd)]
        return f, tuple(d)

    f, d = seq()
    if pos != len(toks):
        raise ValueError(f"cannot read unit expression {expr!r}")
    return f, d, len(toks)


# --------------------------------------------------------------------------- species (as N, as NO3, ...)
_AW = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "P": 30.974, "S": 32.06, "Cl": 35.45, "Na": 22.990,
       "K": 39.098, "Ca": 40.078, "Mg": 24.305, "Fe": 55.845, "F": 18.998, "Br": 79.904, "Si": 28.085,
       "Mn": 54.938, "As": 74.922, "Se": 78.971, "B": 10.81, "U": 238.03, "Li": 6.94}


def _formula(s):
    parts = re.findall(r"([A-Z][a-z]?)(\d*)", s)
    if not parts or "".join(a + b for a, b in parts) != s or any(a not in _AW for a, _ in parts):
        raise ValueError(f"unknown chemical formula {s!r}")
    out = {}
    for a, n in parts:
        out[a] = out.get(a, 0) + (int(n) if n else 1)
    return out


def _mass(f):
    return sum(_AW[a] * n for a, n in f.items())


_F = r"[A-Z][A-Za-z0-9]*"
_SPEC = re.compile(rf"\(?\s*(?:as\s+(?P<as>{_F})|(?P<mol>{_F})(?:-(?P<basis>[A-Z][a-z]?))?(?:\s+as\s+(?P<as2>{_F}))?)\s*\)?")


def _split_species(unit_str):
    """'mg/L NO3-N' -> ('mg/L', ('NO3', 'N')); 'mg/L as N' -> ('mg/L', (None, 'N')); 'mg/L' -> ('mg/L', None)."""
    s = unit_str.strip()
    try:
        _parse_unit(s)
        return s, None
    except ValueError:
        pass
    words = s.split()
    for k in range(len(words) - 1, 0, -1):
        unit, spec = " ".join(words[:k]), " ".join(words[k:])
        m = _SPEC.fullmatch(spec)
        if not m:
            continue
        try:
            _parse_unit(unit)
            for f in (m.group("mol"), m.group("as"), m.group("as2")):
                if f:
                    _formula(f)
        except ValueError:
            continue
        mol = m.group("mol")
        basis = m.group("basis") or m.group("as") or m.group("as2") or mol
        return unit, (mol, basis)
    return s, None


def _species_factor(src, tgt, notes):
    if src is None and tgt is None:
        return 1.0
    if src is None or tgt is None:
        raise ValueError("give the species on both sides, e.g. '10 mg/L NO3-N' -> 'mg/L NO3'")
    mol = src[0] or tgt[0]
    if src[0] and tgt[0] and src[0] != tgt[0]:
        # v2.7 (step 2b HTR04: a road-salt load in t NaCl entered as chloride, +8.8 %): a compound into an ion or
        # element it contains, by mass: NaCl -> Cl x 0.6066, KNO3 -> NO3 x 0.6133, CaCl2 -> Cl x 0.6389
        fs, ft = _formula(src[0]), _formula(tgt[0])
        sb, tb = src[1] or src[0], tgt[1] or tgt[0]
        if sb == src[0] and tb == tgt[0] and all(e in fs and fs[e] >= n for e, n in ft.items()):
            k = min(fs[e] // n for e, n in ft.items())
            f = k * _mass(ft) / _mass(fs)
            notes.add(f"{src[0]} -> {tgt[0]}: {k} x {_mass(ft):.4f} / {_mass(fs):.4f} g/mol = x {f:.6g} (the {tgt[0]} "
                      f"part of the {src[0]} mass)")
            return f
        raise ValueError(f"cannot convert {src[0]} into {tgt[0]}: that is chemistry, not units")
    if mol is None:
        raise ValueError("name the molecule on one side, e.g. 'mg/L NO3-N' or 'mg/L as NO3'")
    fm = _formula(mol)

    def basis_mass(b):
        b = b or mol
        if b == mol:
            return _mass(fm)
        if b not in fm:
            raise ValueError(f"{mol} contains no {b}")
        return _AW[b] * fm[b]

    ms, mt = basis_mass(src[1]), basis_mass(tgt[1])
    notes.add(f"{mol}: {src[1] or mol} -> {tgt[1] or mol} x {mt / ms:.6g} (M {mol} = {_mass(fm):.4f} g/mol)")
    return mt / ms


# --------------------------------------------------------------------------- public
_NUM = re.compile(r"^\s*([-+]?(?:\d[\d,_]*\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(.*)$")


def parse_quantity(q):
    """'650 gpm' -> (650.0, 'gpm'). Thousands separators (1,200) and unicode minus are accepted."""
    if isinstance(q, (int, float)):
        return float(q), ""
    s = str(q).translate(_SUP).strip()
    m = _NUM.match(s)
    if not m:
        raise ValueError(f"no number at the start of {q!r} (write e.g. '650 gpm')")
    return float(m.group(1).replace(",", "").replace("_", "")), m.group(2).strip()


def _absolute_temp(unit):
    u = re.sub(r"^(?:deg(?:rees?)?|°)\s*", "deg", unit.strip().translate(_SUP), flags=re.I)
    u = {"degC": "C", "degF": "F", "degK": "K", "degc": "C", "degf": "F"}.get(u, u)
    if u in ("K", "kelvin"):
        return "K"
    if u in ("C", "degC", "°C", "celsius"):
        return "C"
    if u in ("F", "degF", "°F"):
        return "F"
    return None


def convert(q, to, thickness=None, year_days=365.25, verbose=False, rho_w=1000.0, g=9.80665):
    """Value of quantity q (a string 'VALUE UNIT') in the unit `to`, as a float.

    thickness ('25 m' or a number in m): bridges one power of length (S <-> Ss, T <-> K, leakance <-> Kv).
    year_days: length of 'yr' (default 365.25). verbose: print the explanation line.
    A unit that is a temperature alone ('68 F' -> 'C') is converted as an absolute temperature;
    inside compound units (W/m/K, J/kg/C) temperatures are differences.
    """
    v, out, notes = explain(q, to, thickness=thickness, year_days=year_days, rho_w=rho_w, g=g)
    if verbose:
        print(out)
    return v


def explain(q, to, thickness=None, year_days=365.25, rho_w=1000.0, g=9.80665):
    """(value, text, notes): the conversion and a one-paragraph explanation of it."""
    notes = set()
    val, su = parse_quantity(q)
    su_u, ssp = _split_species(su) if su else (su, None)
    tu_u, tsp = _split_species(str(to)) if str(to).strip() else (str(to), None)
    a_s, a_t = _absolute_temp(su_u), _absolute_temp(tu_u)
    if a_s and a_t:
        k = {"K": val, "C": val + 273.15, "F": (val - 32.0) * 5.0 / 9.0 + 273.15}[a_s]
        res = {"K": k, "C": k - 273.15, "F": (k - 273.15) * 9.0 / 5.0 + 32.0}[a_t]
        txt = f"{_fmt(val)} {su} = {_fmt(res)} {to}  (absolute temperature; for a temperature DIFFERENCE " \
              f"1 F = 5/9 C = 5/9 K)"
        return res, txt, notes
    fs, ds, _ = _parse_unit(su_u, year_days, notes)
    ft, dt, _ = _parse_unit(tu_u, year_days, notes)
    fac = fs / ft
    diff = tuple(a - b for a, b in zip(ds, dt))
    if diff != _D0:
        if diff[1:] == (0, 0, 0) and abs(diff[0]) == 1:
            if thickness is None:
                raise ValueError(f"{su or '(dimensionless)'} -> {to} differs by one power of length: pass "
                                 f"thickness (e.g. --thickness '25 m'): S <-> Ss, T <-> K, leakance <-> Kv")
            b = convert(thickness, "m") if isinstance(thickness, str) else float(thickness)
            fac = fac / b ** diff[0]
            notes.add(f"{'divided by' if diff[0] > 0 else 'multiplied by'} thickness b = {_fmt(b)} m")
        elif ds == _PR and dt == _L or ds == _L and dt == _PR:
            rg = rho_w * g
            fac = fs / rg / ft if ds == _PR else fs * rg / ft
            notes.add(f"pressure <-> head of water with rho_w g = {rho_w:g} x {g:g} Pa/m")
        else:
            raise ValueError(f"cannot convert {su!r} {_dimstr(ds)} to {to!r} {_dimstr(dt)}: different dimensions")
    fac *= _species_factor(ssp, tsp, notes)
    res = val * fac
    txt = f"{_fmt(val)} {su or '(dimensionless)'} = {_fmt(res)} {to}   (1 {su or '(-)'} = {_fmt(fac)} {to})"
    if notes:
        txt += "\n  " + "; ".join(sorted(notes))
    return res, txt, notes


def _fmt(x):
    return f"{x:.7g}"


def _dimstr(d):
    names = ("m", "kg", "s", "K")
    s = " ".join(f"{n}^{p:g}" for n, p in zip(names, d) if p)
    return f"[{s or 'dimensionless'}]"


def _list():
    print("Units (case matters):")
    groups = {}
    for k, (f, d) in _UNITS.items():
        groups.setdefault(_dimstr(d), []).append(k)
    for g, ks in groups.items():
        print(f"  {g}: {' '.join(ks)}")
    print("  time: yr y a year (= --year days, default 365.25), mo month (= year/12)")
    print("  aliases: " + "  ".join(f"{k}={v}" for k, v in _ALIAS.items()))
    print("  species suffix: 'mg/L NO3-N', 'mg/L as N', 'mg/L NO3', 'mg/L PO4-P', 'mg/L NH4-N'; a compound into an ion it "
          "contains: '20 t/yr NaCl' -> 'g/d Cl'")


def main(argv=None):
    ap = argparse.ArgumentParser(description="Convert a quantity to model units; prints what was done.")
    ap.add_argument("quantity", nargs="?", help="e.g. '650 gpm' (quote it)")
    ap.add_argument("to", nargs="?", help="target unit, e.g. m3/d")
    ap.add_argument("-b", "--thickness", help="aquifer or bed thickness, e.g. '25 m' (S<->Ss, T<->K)")
    ap.add_argument("--year", type=float, default=365.25, help="days per year (default 365.25)")
    ap.add_argument("--list", action="store_true", help="list the known units")
    a = ap.parse_args(argv)
    if a.list or not a.quantity:
        _list()
        return 0
    if a.to is None:
        ap.error("give the target unit, e.g.  units.py '650 gpm' m3/d")
    try:
        v, txt, _ = explain(a.quantity, a.to, thickness=a.thickness, year_days=a.year)
    except ValueError as e:
        print(f"ERROR: {e}")
        return 1
    print(txt)
    return 0


if __name__ == "__main__":
    sys.exit(main())

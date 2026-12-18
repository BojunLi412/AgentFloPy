"""Request-to-model check: does every number of the REQUEST reach the MODEL, in model units?

check_all, audit_defaults and finish_gate look at the model alone. This tool reads the request the solver was
given, extracts its quantities (number + unit + a few words of context) and looks for each of them in what the
solver built: the MF6 text input files of the answer-source simulations and the numeric literals of the
solver's own Python scripts. It lists the quantities that reached the model only UNCONVERTED, those whose
converted value is nowhere although the script holds the raw number (CONVERSION), those whose SIGN contradicts
the request, and those NOT FOUND in any form. No language model is involved: the tool compares numbers, so it
flags and the solver decides (fix the model, or explain the quantity in one line in WS/trace.json).

Usage:
  python skills_v2/tools/trace_request.py WS [--request REQUEST.md] [--strict] [--all] [--json OUT]
                                             [--max-items 12] [--max-sims 4] [--trace WS/trace.json]
  --request   the request text (default WS/.request.md; a footer after a line '---' that only names the
              answer keys is ignored)
  --strict    exit 1 while a flagged quantity has no line in WS/trace.json (for the finish gate); the
              unanswered items are then tagged [FAIL] instead of [WARN]
  --all       also list every quantity with where it was found
  --json OUT  write everything (quantities, where found, flags) as JSON
  --max-items at most this many flagged quantities are listed and need an answer (default 12)

Tags: [FAIL] a flagged quantity without an answer, with --strict (exit 1); [WARN] a flagged quantity (exit 0);
[INFO] answered quantities and the summary; [SKIP] nothing could be checked (no request file, no simulation,
or the tool itself failed). Exit code 1 only on FAIL.

What it does
  1. Quantities of the request. Every number with the unit phrase behind it (parsed with tools/units.py):
     "5.0e-5 m/s", "350 US gal/min", "300 mm/yr", "2.9x10^-4 m/s", "1,200 m", "-26 m", "30 %", "12-inch",
     "10-day", "70 degC", "2.6 MJ/(m3 K)", "day 100". A list or range shares the unit of its last member
     ("between 1e-4 and 1 m/d", "Kh 10, Kv 1 m/d", "0 <= x <= 2000 m", "(880, 0) to (2180, 2000) m"). Left out:
     labels (layer 2, row 21, MW-12, cells (15, 23), calendar years and dates, "(1)", MODFLOW 6, 1-D, file
     paths, numbers inside key names and formulas such as ^(1/3)), the length of the year ("365 days per
     year": it sets the year used for the conversions, otherwise 365.25 and 365 are both tried), accuracy
     statements ("to about 2 %", "better than 1 mm") and zeros. Bounds and approximate sizes ("at least 5 km",
     "cells of roughly 10-15 m", "below 750 gpm") are traced but never flagged.
  2. Where each one is looked for.
     model    the input files named by mfsim.nam and by the model name files of the answer-source simulations
              (chosen as finish_gate.py does: the last run before answer.json plus every run of another
              kind; a model name file lying in the same folder is read too), OC and OBS left out; OPEN/CLOSE
              and time-series files are read; an array or column with more than 64 different values counts
              by its smallest and largest value. Values are compared in the model's own units (TDIS
              TIME_UNITS, DIS LENGTH_UNITS; a CHF / OLF model's explicit DFW TIME_CONVERSION over a TDIS label it
              disagrees with, since MF6 uses the factor and never the label, v2.6.3; where a label is undefined: the
              units the request states, else
              the units under which most quantities match, else metres and days). A value only counts in a
              package that can hold its dimension (a time in TDIS or PRP, a conductivity in NPF, not in DIS,
              IC or CHD; of the IMS settings only the closure criteria).
     scripts  numeric literals, and numbers inside short strings ("300 mm/yr"), of the *.py files in WS.
     the other simulations of WS (scenarios, side runs; the 8 most recent) are a fallback: found there is
     not flagged.
  3. Forms that count as found.
     as given            the number itself (model unit or no unit; mg/L, g/L, L/kg: any mass unit)
     converted           the number in model units (0.05 ft/d -> 0.01524; 365 or 365.25 d years; months of
                         28-31 d; degF -> degC)
     sum                 a rate that equals the sum of a list package's column, of its equal entries, or of
                         the layers of one (row, column) of WEL / SRC / ESL (a rate per cell = total / number
                         of cells); a rate per metre x the length of the grid; a rate or flux per area x the
                         cell area; the opposite sign always counts
     time                a period length, the end of a period or of a time step, a time step length, ln 2 /
                         half-life; a time inside the simulated span (an output time)
     grid                a cell edge or centre of the DIS grid (with its origin), a DISV vertex or centre, a
                         layer thickness or centre, the extent of the grid
     derived             value x b or value / b where b is a layer thickness of the model or a thickness /
                         width of the request (storativity = Ss x thickness, T = K x b, HFB hydchr = K /
                         width, leakance = K / bed thickness); half of a diameter
     script              the number, or its converted value, is a literal of a script (derived in code, or
                         used when reading results): not flagged, except CONVERSION below
     Stricter: "75 rows", "100 columns", "3 layers", "30 steps" must be the model's NROW / NCOL / NLAY / NSTP,
     and "15-day time steps" a time step length of TDIS, whatever the scripts say.
  4. Flags, most useful first.
     UNCONVERTED   the unit is not a model unit; the bare number (or a derived form of it) is in the model, in
                   a package that can hold it, and the converted value is neither in the model nor in a
                   script (thermal conductivity 2.6 W/m/K as 2.6 in a model in days). Also: Kd (or Koc x foc)
                   times bulk density in the model differs from the request's (the two are in different
                   mass units).
     SIGN          a pumped rate that is positive (or an injected one that is negative) in every WEL / MAW
                   entry that holds it.
     CONVERSION    a rate (volume / time) whose raw number is a literal of a script while its value in model
                   units is nowhere, in no form: mis-converted (250 gpm x 3.785 / 1440), or used in a derived
                   way (a quarter-symmetry model).
     UNIT          (v2.7) a flux per unit area (recharge, ET, infiltration, rain: L/T) whose value times a cell width
                   or area is in RCH / EVT / UZF / PCP, which take the flux itself (step 2b MTR01: recharge x DX);
                   fixed in the model only (a trace.json line does not release it). Numbers given to solver
                   settings in the scripts (dvclose, rclose, *_maximum, tolerances) are not matched as quantities.
     NOT FOUND     the number is nowhere: not in the model, not in a script, in no form above; or the model's
                   own dimension / time step differs from the stated one. "Derived, unused, or forgotten?"
  5. The solver's part: WS/trace.json, {"<quantity as printed>": "<how it enters the model, or why it is not
     needed>"}. Flagged quantities with a line there (8 characters or more) are listed as answered and no
     longer count; the others remain. The printed instructions say what to do: check each flagged number
     against the model, fix the model if it was forgotten or mis-converted, otherwise explain it in one line.

Python:
  import sys; sys.path.insert(0, "<repo>/skills_v2/tools"); import trace_request as T
  qs = T.extract("K = 60 ft/d, pumping 350 US gal/min for 10 days")        # [Quantity, ...]
  res = T.trace(ws, request_text)       # dict: quantities (status, how, flag), flags, answered, unanswered
  print(T.report(res)); ok = not res["unanswered"]

Measured on the 798 development runs of benchmark 3 (6 conditions x 133 tasks, no trace.json; details and the
table of examined wrong runs: scratch/trace_eval/SUMMARY.txt): 0.37 flagged quantities per run on the 693 right
runs (75 % have none, one has more than 5), 0.42 on the 105 wrong runs. UNCONVERTED or CONVERSION: 8 of 105
wrong runs (7 of them the run's real mistake) against 8 of 693 right runs (3 of them real slips that did not
move the answer, 5 derived uses). NOT FOUND is as frequent on right runs (24 %) as on wrong ones (26 %): it
lists what the solver derived or left out and needs its one-line answer. Of 61 wrong runs examined by hand (54
with a known mistake) the flags point at the real mistake in 9, all of them unit or stated-value slips (9 of
12 such). On the reference trap simulations (one built-in mistake each) a new flag appears for 40 of 85
unit-conversion traps and 63 of 413 other traps.

Limits. The tool traces VALUES, not meaning. It cannot see a value that is in the model but in the wrong
cells, layer, period, species or argument (a concentration given to the wrong boundary, CRHOREF = 1000, a
drain 0.25 m too high), a wrong or missing option (Newton, TIME_CONVERSION, ATH2), a wrong formula with the
right inputs, a result read at the wrong layer or time, or run-time logic (API). A number that the model
holds for another reason hides a forgotten one (slope 0.015 next to Manning's n 0.015), and a quantity the
request only implies (K from permeability, chloride from a NaCl load) is not traced.
"""

from __future__ import annotations

import argparse
import ast
import bisect
import json
import math
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

TOOLS = Path(__file__).resolve().parent
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))
import units as U  # noqa: E402

MAX_FILE = 40e6          # bytes: larger input files are not read
MAX_UNIQUE = 64          # an array / column with more different values counts by its min and max only
D0, DL, DT = (0, 0, 0, 0), (1, 0, 0, 0), (0, 0, 1, 0)
D_RATE = ((3, 0, -1, 0), (2, 0, -1, 0), (0, 1, -1, 0), (1, 0, -1, 0))        # m3/d, m2/d, kg/d, m/d
D_CONC, D_TEMP = (-3, 1, 0, 0), (0, 0, 0, 1)


# ================================================================================================
# 1. quantities of the request
# ================================================================================================
@dataclass
class Quantity:
    label: str                      # as printed: "0.05 ft/d"
    value: float
    unit: str = ""                  # unit phrase as written ("" = none)
    kind: str = "bare"              # value | count | coord | bare
    context: str = ""
    pos: int = 0
    dims: tuple | None = None       # (L, M, T, Theta) of the unit; None without a unit
    n: int = 1                      # occurrences in the request
    words: str = ""                 # lower-case text around all occurrences (for the sign hint)
    near: str = ""                  # lower-case text close to the number (for the role hints)
    loose: bool = False             # a bound or an approximate size ("at least 5 km", "roughly 10-15 m")
    noun: str = ""                  # what a count counts: rows, columns, layers, cells, steps, particles, ...
    step: bool = False              # a time step length ("15-day time steps", "90 time steps of 0.5 d")
    status: str = ""                # see trace()
    how: str = ""
    flag: str = ""                  # UNCONVERTED | SIGN | CONVERSION | NOT FOUND | ""
    hits: list = field(default_factory=list)    # where the value is in the model: [(value, source, package, sign)]

    def to_dict(self):
        return {k: getattr(self, k) for k in ("label", "value", "unit", "kind", "context", "n", "status", "how",
                                               "flag")}


_SUPER = {"⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4", "⁵": "5", "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9",
          "⁻": "-", "⁺": "+"}
_NUM = re.compile(r"(?:(?<![\w.^)\]])(?P<sign>[-+])\s?)?(?<![\w.^])"
                  r"(?P<num>\d{1,3}(?:,\d{3})+(?![\d,])(?:\.\d+)?|\d+(?:\.\d+)?|\.\d+)"
                  r"(?P<exp>[eE][-+]?\d+(?!\w))?"
                  r"(?P<p10>\s?[x*×·]\s?10\s?(?:\^|\*\*)\s?\(?[-+]?\d+\)?)?")
_P10 = re.compile(r"(?<![\w.])10\s?(?:\^|\*\*)\s?\(?(?P<e>[-+]?\d+)\)?")
_LABEL_BEFORE = re.compile(
    r"(?:\b(?:layers?|rows?|columns?|cols?|periods?|wells?|zones?|scenarios?|cases?|figures?|fig\.|tables?|sections?"
    r"|nodes?|reach(?:es)?|lakes?|outlets?|segments?|cells?|models?|options?|items?|units?|aquifers?|species"
    r"|numbers?|no\.|modflow|mf|flopy|versions?|points?|sites?|boreholes?|piezometers?|stations?|phases?|runs?"
    r"|alternatives?|tasks?|eqs?\.|equations?|type|class|order|lens(?:es)?|strata|stratum|beds?"
    r"|basins?|ponds?|drains?|rivers?|streams?|canals?|blocks?|parcels?|fields?|groups?"
    r"|pit|trench|parts?|questions?|obs)\s|#)$", re.I)
_MONTH = r"(?:jan|feb|mar|apr|may|jun|jul|aug|sep|sept|oct|nov|dec)[a-z]*\.?"
_STOP = {"in", "a", "an", "at", "as", "and", "or", "to", "for", "of", "is", "are", "was", "the", "from", "on",
         "with", "by", "over", "each", "every", "if", "it", "i", "so", "that", "this", "than", "but", "into",
         "above", "below", "along", "across", "after", "before", "until", "while", "when", "between", "then",
         "x", "wide", "thick", "long", "deep", "high", "apart", "away", "east", "west", "north", "south"}
_NOT_ALONE = {"t", "y", "l", "a", "in", "at", "T", "S", "D", "H", "M", "I", "A", "N", "E", "W", "ac", "mi",
              "cf", "af", "MG", "ML", "sec", "foot", "mile", "t.", "K", "F", "J", "G", "-"}
_COUNT = re.compile(r"^(rows?|columns?|cols?|layers?|cells?|steps?|time\s?steps?|timesteps?|particles?|wells?"
                    r"|periods?|stress periods?|nodes?|reach(?:es)?|points?|lenses|segments?|vertices|times)\b",
                    re.I)
_ACCURACY = re.compile(r"(?:accura\w+|tolerance|precision|converge\w*|within|to about|to better than|better than"
                       r"|closer than|to within|error of|errors? below|significant)[^.;]{0,40}$", re.I)
_LOOSE_BEFORE = re.compile(
    r"(?:roughly|about|approximately|approx\.?|around|~|at least|at most|up to|nearly|order of|some"
    r"|no (?:wider|larger|coarser|finer|smaller|more|less|greater|longer|thicker) than"
    r"|(?:more|less|greater|smaller|larger|finer|coarser|wider|longer) than|(?:not|never) exceed(?:ing|s)?"
    r"|(?:lies?|known to lie|expected|ranges?|ranging|somewhere|search(?:ed)?|bracket\w*)\s(?:\w+\s){0,2}?(?:between|from)"
    r"|(?:within|inside|out to|beyond|over at least)(?:\s~)?"
    r"|(?:is|are|be|stays?|remains?|falls?|drops?|rises?) (?:below|above|under|over))\s?$", re.I)
_LOOSE_AFTER = re.compile(r"^\s?(?:or (?:less|more|finer|smaller|coarser|larger|so|better)|at most|at least|,\s?\.\.\.)", re.I)
_LISTSEP = re.compile(r"^\s*(?:,|;|and|or|to|,\s*and|,\s*or|-|x|by|/|:|vs\.?|through|and then|then|versus|AND|OR|TO"
                      r"|(?:<=?|>=?|≤|≥)\s*\|?[A-Za-z]{0,2}\|?\s*(?:<=?|>=?|≤|≥)?|\)\s*(?:,|and|to|,\s*and|;|->)\s*\("
                      r"|(?:,|and|,\s*and)\s*(?:K[a-z]{0,2}|S[sy]?|T|Q|n|b|h|C|[xyz])\s*=?|[xyz]\s*=?)\s*$")
_MANNING = re.compile(r"^\s?s\s?(?:/|\*|\s)?\s?m\s?\^?\s?\(?-?1/3\)?")


def _clean(text: str) -> str:
    """Request text without the answer-key footer and code spans, with ASCII minus, x and exponents."""
    parts = re.split(r"\n-{3,}\s*\n", text)
    while len(parts) > 1 and re.search(r"answer\.json|exactly these keys", parts[-1]) \
            and not re.search(r"\d\s*(?:m|d|ft|L|%)\b", parts[-1]):
        parts.pop()
    s = "\n---\n".join(parts)
    s = re.sub(r"`[^`\n]*`", " ", s)
    s = re.sub(r"(?<![\w.])(?:~|\.{1,2})?(?:/[\w.+-]+){2,}/?", " ", s)                # file paths
    s = s.replace("\u00a0", " ").replace("\u2009", " ").replace("\u202f", " ")        # no-break and thin spaces
    s = s.replace("−", "-").replace("–", "-").replace("—", " - ").replace("×", "x").replace("≤", "<=")
    s = s.replace("≥", ">=").replace("º", "°")
    s = re.sub("[" + "".join(_SUPER) + "]+", lambda m: "^" + "".join(_SUPER[c] for c in m.group(0)), s)
    s = re.sub(r"\^\s?\(\s?-?\d+\s?/\s?\d+\s?\)", "^(p)", s)                       # ^(1/3)
    s = re.sub(r"\(\s?\d+\s?/\s?\d+\s?\)(?=\s?[*·A-Za-z])", "(p/q)", s)             # (2/3)·Cd
    return s


def _canon(unit: str) -> str:
    """The unit phrase as tools/units.py reads it (species suffix dropped, mW and mPa spelled out)."""
    u = re.sub(r"\bkilomet(?:re|er)s?\b", "km", unit)
    u = re.sub(r"\bmillimet(?:re|er)s?\b", "mm", u)
    u = re.sub(r"\bcentimet(?:re|er)s?\b", "cm", u)
    u = U._split_species(u)[0]
    return re.sub(r"\bm(W|Pa)\b", r"(0.001 \1)", u)


def _unit_ok(cand: str) -> bool:
    try:
        u = _canon(cand)
        U._parse_unit(u)
        return bool(U._tokens(u))
    except (ValueError, KeyError, ZeroDivisionError, OverflowError, AttributeError, IndexError):
        return False


def _unit_after(s: str, end: int) -> tuple[str, int]:
    """(unit phrase, index after it) of the text that follows a number ending at `end`; ("", end) if none."""
    rest = s[end:end + 60]
    m = re.match(r"\s?%", rest)
    if m:
        return "%", end + m.end()
    m = re.match(r"\s?(?:°\s?|deg(?:rees?)?\.?\s?)(C|F|K|Celsius|Fahrenheit|celsius|fahrenheit)\b(?!\s?/)", rest)
    if m:
        return "deg" + m.group(1)[0].upper(), end + m.end()
    mm = _MANNING.match(rest)
    if mm:
        return "", end + mm.end()
    m = re.match(r"-([A-Za-zµ]+)\b", rest)                   # 10-day, 1-m-wide, 12-inch-diameter
    if m:
        w = m.group(1)
        if w not in _NOT_ALONE and w.lower() not in _STOP and _unit_ok(w):
            return w, end + m.end()
        return "", end
    m = re.match(r"([A-Za-zµ]+)\b", rest)                    # 25m, 10d (no blank); 2D, 3x, 25th are not units
    if m and not rest[:1].isspace():
        w = m.group(1)
        if not (len(w) <= 2 and w.upper() in ("D", "X", "ST", "ND", "RD", "TH")) and w not in _NOT_ALONE \
                and _unit_ok(w) and w.lower() not in _STOP:
            pass
        else:
            return "", end
    m = re.match(r"\s?(.*)", rest, re.S)
    body = m.group(1).split("\n")[0]
    body = re.sub(r"\bU\.?S\.?\s+(?=(?:gpm|gpd|gph|mgd|MGD)\b)", "", body)
    words, n = [], 0
    for w in re.finditer(r"\S+", body):
        raw = w.group(0)
        core = raw.rstrip(".,;:")
        closed = core.count(")") > core.count("(")
        if closed:
            core = core.rstrip(")")
        if not core or core.lower() in _STOP or core.startswith(("=", "<", ">", "(", "[", "+", "|")):
            break
        words.append((core, w.start() + len(core)))
        n += 1
        if raw != core or n >= 6:
            break
    lead = len(rest) - len(m.group(1))
    for k in range(len(words), 0, -1):
        cand = " ".join(w for w, _ in words[:k])
        cand += ")" * max(0, cand.count("(") - cand.count(")"))
        if k == 1 and cand in _NOT_ALONE:
            continue
        if cand[:1].isdigit() or cand[:1] in "-+.":           # "1/d", "1/ft" are units; "10 3" is not
            if not re.match(r"1\s?/", cand):
                continue
        if re.search(r"(?:per|[/*^(-])$", cand) or re.search(r"(?:^|[\s/(*])\d", re.sub(r"^1\s?/", "", cand)):
            continue                                          # "m per", "m *", "m / 0.5 m" are not units
        if _unit_ok(cand):
            return cand, end + lead + words[k - 1][1]
    return "", end


def _number(m: re.Match) -> float:
    v = float(m.group("num").replace(",", ""))
    if m.group("exp"):
        v = float(m.group("num").replace(",", "") + m.group("exp"))
    if m.group("p10"):
        e = re.search(r"([-+]?\d+)\)?$", m.group("p10")).group(1)
        v *= 10.0 ** int(e)
    return -v if m.group("sign") == "-" else v


def extract(text: str) -> list[Quantity]:
    """The quantities of a request, in reading order; the same number with the same unit appears once."""
    s = _clean(text)
    raw = []                 # dicts: value, unit, start, end (after the unit), tag
    i = 0
    while True:
        m = _NUM.search(s, i)
        if not m:
            break
        a, b = m.start("num"), m.end()
        i = b
        before = s[max(0, a - 40):a]
        if s[b:b + 1] == "." and s[b + 1:b + 2].isdigit():      # 6.8.1
            i = re.match(r"[\d.]+", s[b:]).end() + b
            continue
        if re.match(r"\^|\*\*", s[b:]) and m.group("num") == "10" and not m.group("p10"):   # 10^-4
            p = _P10.match(s, a)
            if p:
                val, b = 10.0 ** int(p.group("e")), p.end()
                if m.group("sign") == "-":
                    val = -val
                i = b
                unit, ue = _unit_after(s, b)
                raw.append(dict(value=val, unit=unit, start=m.start(), nstart=a, nend=b, end=ue, tag=""))
                i = max(i, ue)
                continue
        val = _number(m)
        tag = ""
        prev = s[a - 1:a]
        if prev == "-" and s[a - 2:a - 1].isalpha() and not m.group("sign"):
            tag = "label"                                       # MW-12, W-1, day-1
        elif prev == "/" and s[a - 2:a - 1].isalpha() and re.match(r"\d+$", m.group("num")):
            tag = "label"                                       # m^-1/3, w/2
        if re.match(r"-?D\b", s[b:b + 3]) or re.search(r"\b(?:modflow|flopy|python|version|mf6?|release)\s$", before, re.I):
            tag = "label"                                       # 1-D, 2D, flopy 3.11
        unit, ue = ("", b) if tag else _unit_after(s, b)
        if not tag and not unit:
            mt_ = re.search(r"\b(day|year|month|hour|week|minute)s?\s$", before, re.I)
            if mt_ and re.fullmatch(r"\d+(?:\.\d+)?", m.group("num")) and not m.group("sign"):
                unit = mt_.group(1).lower()                     # day 100, year 3
            elif re.match(r"\s?degrees?\b(?!\s?[CFK]\b)", s[b:b + 12]):
                tag = "angle"
        if not unit and re.match(r"[A-Za-z_]", s[b:b + 1]) and not m.group("exp"):
            tag = tag or "label"                                # 2D, 25th, 3x, P1a
        isint = re.fullmatch(r"\d+", m.group("num")) is not None and not m.group("exp") and not m.group("p10")
        if not tag and not unit and isint:
            if _LABEL_BEFORE.search(before) and not m.group("sign"):
                tag = "label"
            elif re.match(r"\s?" + _MONTH + r"\b", s[b:b + 12], re.I) or \
                    re.search(_MONTH + r"\s$", before, re.I):
                tag = "label"                                   # 1 January 1995
            elif re.search(r"\($", before) and s[b:b + 1] == ")":
                tag = "label"                                   # (1), (2)
            elif re.search(r"(?:^|\n)\s*$", before) and re.match(r"[.)]\s", s[b:b + 2]):
                tag = "label"                                   # "1. Build ..." at the start of a line
        if not tag and unit and re.fullmatch(r"days?|d", unit) and 360 <= val <= 366.5 and \
                re.search(r"year|yr", s[max(0, a - 30):ue + 30], re.I):
            tag = "year"                                        # 365-day years, 365 days per year
        if not tag and unit:
            try:
                f, d, _ = U._parse_unit(_canon(unit))
                if d == D0 and re.search(r"yr|year", unit) and re.search(r"d|day", unit) and 360 <= val <= 366.5:
                    tag = "year"                                # 365 d/yr
            except ValueError:
                pass
        raw.append(dict(value=val, unit=unit, start=m.start(), nstart=a, nend=b, end=ue, tag=tag, isint=isint,
                        signed=bool(m.group("sign"))))
        i = max(i, ue)

    # lists and ranges share the unit of their last member; labels spread backwards and forwards over a list
    for k in range(len(raw) - 2, -1, -1):
        q, nx = raw[k], raw[k + 1]
        gap = s[q["end"]:nx["start"]]
        if q["tag"] or q["unit"] or not _LISTSEP.match(gap) or len(gap) > 14:
            continue
        if re.search(r"\b[ENXYZ]\s$", s[max(0, q["nstart"] - 3):q["nstart"]]):
            q["coord"] = True                                   # E 612666.5, N 4256336.5, 15 L/s
            continue
        if nx["tag"] == "label" and q.get("isint"):
            q["tag"] = "label"
        elif nx["unit"] and nx["tag"] in ("", "year"):
            q["unit"], q["shared"] = nx["unit"], True
    for k in range(1, len(raw)):
        q, pv = raw[k], raw[k - 1]
        gap = s[pv["end"]:q["start"]]
        if pv["tag"] == "label" and not q["tag"] and not q["unit"] and q.get("isint") and \
                re.fullmatch(r"\s*(?:,|and|or|to|-|,\s*and|through)\s*", gap):
            q["tag"] = "label"                                  # layers 1 and 2, rows 10 to 20
    for k in range(1, len(raw)):
        q, pv = raw[k], raw[k - 1]
        if re.fullmatch(r"\s?(?:-|to|and|or)\s?", s[pv["end"]:q["start"]]) and not pv["tag"] and \
                _LOOSE_BEFORE.search(s[max(0, pv["start"] - 60):pv["start"]]):
            q["loose"] = True
    def yearlike(q):
        return q.get("isint") and not q["unit"] and not q["tag"] and 1900 <= q["value"] <= 2100 and not q.get("signed")
    k = 0
    while k < len(raw):                                         # calendar years: 1975, 1995-2024, from 1975 to 1995
        j = k
        while j + 1 < len(raw) and re.fullmatch(r"\s*(?:,|and|or|to|-|,\s*and|through|until)\s*",
                                                s[raw[j]["end"]:raw[j + 1]["start"]]):
            j += 1
        if all(yearlike(q) for q in raw[k:j + 1]):
            for q in raw[k:j + 1]:
                q["tag"] = "calendar"
        k = j + 1
    # brackets. Cells "(row 15, col 22), (15, 23) and (16, 22)" are labels; in "(a, b) m" and
    # "(a, b) to (c, d) m" the unit after the bracket belongs to every member
    tuples = []                                                 # (start, end, members, is a cell label)
    for mt in re.finditer(r"\((?:\s*(?:layer|lay|row|col|column)\w*\.?\s*=?\s*\d+\s*,?){2,3}\)", s, re.I):
        tuples.append((mt.start(), mt.end(), [], True))
    for mt in re.finditer(r"\(\s*[-+]?[\d.,]+\s*,\s*[-+]?[\d.,]+\s*(?:,\s*[-+]?[\d.,]+\s*)?\)", s):
        inside = [q for q in raw if mt.start() <= q["nstart"] < mt.end()]
        ints = bool(inside) and all(q.get("isint") and not q["unit"] for q in inside)
        after_cell = any(lab and e <= mt.start() and re.fullmatch(r"\s*(?:,|and|,\s*and|;|or)\s*", s[e:mt.start()])
                         for _, e, _, lab in tuples)
        named = re.search(r"(?:\bcells?|\bnodes?|\(row,\s?col\w*\)|\(layer,\s?row,\s?col\w*\)|\(lay,\s?row,\s?col\))\s*$",
                          s[max(0, mt.start() - 24):mt.start()], re.I)
        tuples.append((mt.start(), mt.end(), inside, bool(ints and (after_cell or named))))
    tuples.sort(key=lambda t: t[0])
    for a0, e0, inside, lab in tuples:
        if lab:
            for q in raw:
                if a0 <= q["nstart"] < e0:
                    q["tag"] = "label"
            continue
        for q in inside:
            q["coord"] = True
            if q["tag"] in ("label", "calendar"):
                q["tag"] = ""
        tail = _unit_after(s, e0)
        if tail[0] and all(not q["unit"] for q in inside):
            for q in inside:
                q["unit"] = tail[0]
    for k in range(len(tuples) - 2, -1, -1):
        (_, e0, in0, l0), (s1, _, in1, l1) = tuples[k], tuples[k + 1]
        if not l0 and not l1 and re.fullmatch(r"\s*(?:to|and|,|,\s*and|->?|;)\s*", s[e0:s1]) and in1 and in1[0]["unit"] \
                and all(not q["unit"] for q in in0):
            for q in in0:
                q["unit"] = in1[0]["unit"]

    out, seen = [], {}
    for q in raw:
        a, b = q["nstart"], q["nend"]
        before, after = s[max(0, a - 60):a], s[q["end"]:q["end"] + 40]
        if q["tag"] in ("label", "year", "calendar"):
            continue
        angle = q["tag"] == "angle"
        unit, val = q["unit"], q["value"]
        num = s[q["start"]:b].strip()
        if _ACCURACY.search(before) or re.match(r"\s?(?:accuracy|tolerance)", after):
            continue
        loose = bool(_LOOSE_BEFORE.search(s[max(0, q["start"] - 60):q["start"]]) or _LOOSE_AFTER.match(after)
                     or q.get("loose"))
        kind = "value" if unit else "bare"
        cm = _COUNT.match(s[b:b + 20].lstrip(" -"))
        noun = ""
        if not unit and cm and q.get("isint"):
            kind, unit_label = "count", cm.group(1).lower()
            w = unit_label.replace(" ", "")
            noun = "steps" if "step" in w else "columns" if w.startswith("col") else "reaches" if w.startswith("reach") \
                else w if w.endswith("s") else w + "s"
        else:
            unit_label = unit
        step = bool(unit) and bool(re.match(r"[- ]?(?:long |equal |uniform |constant )?(?:time[- ]?steps?|steps?\b|timesteps?)", after)
                                   or re.search(r"(?:time[- ]?steps?|steps|timesteps?) of\s?$", before))
        if q.get("coord") or re.search(r"(?:\b[xyzr]\s?(?:=|<=?|>=?|of|from|to|between)?\s?|[<>]=?\s?)$", before) \
                or re.match(r"\s?(?:<=?|>=?)\s?[xyz]\b", s[q["end"]:q["end"] + 8]):
            kind = "coord" if kind != "count" else kind
        if angle:
            unit_label = "degrees"
        label = (num + (" " + unit_label if unit_label and unit_label != "%" else unit_label or "")).strip()
        label = re.sub(r"\s+", " ", label)
        ctx = re.sub(r"\s+", " ", s[max(0, a - 45):q["end"] + 25]).strip()
        dims = None
        if unit:
            try:
                fsi, dims, _ = U._parse_unit(_canon(unit))
                dims = tuple(int(x) if float(x).is_integer() else x for x in dims)
            except ValueError:
                fsi, dims = 1.0, None
        key = (float(f"{abs(val) * (fsi if unit and dims else 1.0):.9e}"), dims if unit else None, kind == "count")
        words = s[max(0, a - 70):q["end"] + 45].lower()
        near = s[max(0, a - 32):q["end"] + 22].lower()
        if key in seen:
            seen[key].n += 1
            seen[key].words += " | " + words
            seen[key].near += " | " + near
            seen[key].loose = seen[key].loose and loose
            seen[key].step = seen[key].step or step
            if kind == "coord" and seen[key].kind == "bare":
                seen[key].kind = "coord"
            continue
        qq = Quantity(label=label, value=val, unit=unit, kind=kind, context=ctx, pos=a, dims=dims, words=words,
                      near=near, loose=loose, noun=noun, step=step)
        seen[key] = qq
        out.append(qq)
    return out


def year_days_of(text: str) -> float | None:
    """The length of the year the request asks for (365, 365.25, 360), None if it does not say."""
    s = _clean(text)
    m = re.search(r"\b(36[0-6](?:\.\d+)?)\s?-?\s?(?:d|days?)\b\s?(?:/|per|in a|a|-)?\s?(?:yr|years?)\b", s, re.I) or \
        re.search(r"(?:yr|years?)\b[^.;\n]{0,25}?\b(36[0-6](?:\.\d+)?)\s?-?\s?(?:d|days?)\b", s, re.I)
    return float(m.group(1)) if m else None


# ------------------------------------------------------------------------------------------------ unit conversion
_T_NAMES = ("yr", "y", "a", "year", "years", "annum", "mo", "month", "months")
_LEN_NAME = {"METERS": "m", "FEET": "ft", "CENTIMETERS": "cm"}
_TIME_NAME = {"SECONDS": "s", "MINUTES": "min", "HOURS": "h", "DAYS": "d", "YEARS": "yr"}


def _target(unit: str, lname: str, tname: str) -> tuple[str, bool, bool]:
    """(the unit with every length / time name replaced by the model's, has a mass name, has a year)."""
    def walk(toks):
        out, mass, year = [], False, False
        for t in toks:
            if t in "()/*" or t.startswith("^") or re.fullmatch(r"[0-9.]+(?:[eE][-+]?\d+)?", t):
                out.append(t)
            elif t in U._ALIAS:
                o, m2, y2 = walk(U._tokens(U._ALIAS[t]))
                out += ["("] + o + [")"]
                mass, year = mass or m2, year or y2
            else:
                if t in _T_NAMES:
                    out.append(tname)
                    year = True
                    continue
                _, d = U._lookup(t, 365.25, set())
                if d == DL:
                    out.append(lname)
                elif d == (2, 0, 0, 0):
                    out += ["(", lname, "^2", ")"]
                elif d == (3, 0, 0, 0):
                    out += ["(", lname, "^3", ")"]
                elif d == DT:
                    out.append(tname)
                elif d == (0, 1, 0, 0):
                    out.append(t)
                    mass = True
                elif d == (0, 0, 0, 1):
                    out.append("K")
                elif d == (2, 1, -2, 0):
                    out.append("J")
                elif d == (2, 1, -3, 0):
                    out += ["(", "J", "/", tname, ")"]
                elif d == D0:
                    out.append("1")
                else:
                    out.append(t)
        return out, mass, year
    toks, mass, year = walk(U._tokens(unit))
    return " ".join(toks), mass, year


def _pretty(unit: str) -> str:
    """((m^3)/d) -> m^3/d"""
    u = unit.replace(" ", "")
    while True:
        v = re.sub(r"\(([\w^.\-]+)\)", r"\1", u)
        if v == u:
            break
        u = v
    if u.startswith("(") and u.endswith(")"):
        depth = 0
        for k, ch in enumerate(u):
            depth += ch == "("
            depth -= ch == ")"
            if depth == 0 and k < len(u) - 1:
                return u
        u = u[1:-1]
    return u


def model_values(q: Quantity, lname: str = "m", tname: str = "d", year_days: float | None = None) -> list:
    """[(value in model units, note)] of a quantity: one entry per reading (365 / 365.25-day year, mass unit,
    absolute temperature). The first entry is the plain conversion. An empty list: no unit, nothing to convert."""
    if not q.unit:
        return []
    unit = _canon(q.unit)
    v = abs(q.value)
    at = U._absolute_temp(unit)
    if at:
        if at == "F":
            return [(abs((q.value - 32.0) * 5.0 / 9.0), "degC"), (v * 5.0 / 9.0, "K difference")]
        return [(v, "as given"), (abs(q.value + 273.15) if at == "C" else abs(q.value - 273.15),
                                  "K" if at == "C" else "degC")]
    try:
        tgt, mass, year = _target(unit, lname, tname)
    except ValueError:
        return []
    out = []
    month = bool(re.search(r"\bmo(?:nths?)?\b", unit))
    yds = ([year_days] if year_days else [365.25, 365.0]) if year or tname == "yr" else [365.25]
    for yd in yds + ([12 * 30.0, 12 * 31.0, 12 * 28.0, 12 * 29.0] if month else []):
        try:
            fs, ds, _ = U._parse_unit(unit, yd, set())
            ft, dt_, _ = U._parse_unit(tgt, yd, set())
        except (ValueError, ZeroDivisionError, OverflowError):
            continue
        if ds != dt_ or ft == 0:
            continue
        note = _pretty(tgt) + (f", {yd / 12:g}-d month" if month else f", {yd:g}-d year" if year else "")
        out.append((v * fs / ft, note))
        if mass and ds[1] != 0 and ds not in ((2, 1, -2, 0), (2, 1, -3, 0)) and "J" not in tgt.split():
            for k in (-3, -2, -1, 1, 2, 3):
                out.append((v * fs / ft * 1000.0 ** (k * ds[1]), note + f", mass unit x 1e{3 * k:+d}"))
    return out


# ================================================================================================
# 2. what the solver built
# ================================================================================================
def _isnum(t: str):
    """(value, is an integer literal) or None."""
    c = t[0] if t else ""
    if not (c.isdigit() or c in "+-."):
        return None
    try:
        if re.fullmatch(r"[+-]?\d+", t):
            return float(t), True
        return float(t.replace("d", "e").replace("D", "e")), False
    except ValueError:
        return None


class Pool:
    """Numbers with where they are: {abs value: [(source, package type, sign)]}; find() looks within a tolerance."""

    def __init__(self):
        self.d, self._keys = {}, None

    def add(self, v: float, src: str, ptype: str = ""):
        if v != v or v in (math.inf, -math.inf):
            return
        lst = self.d.setdefault(abs(v), [])
        if len(lst) < 8:
            e = (src, ptype, 1 if v >= 0 else -1)
            if e not in lst:
                lst.append(e)
        self._keys = None

    def add_many(self, vals, src: str, ptype: str = ""):
        """Unique values of an array or a column; more than MAX_UNIQUE: only the smallest and the largest."""
        u = set(vals)
        if len(u) > MAX_UNIQUE:
            u = {min(u), max(u)}
            src += " (min/max)"
        for v in u:
            self.add(v, src, ptype)

    def find(self, v: float, rel: float = 2e-6, ok=None, abs_tol: float = 0.0) -> list:
        """[(value, source, ptype, sign)] with |value - |v|| <= max(rel |v|, abs_tol); ok(ptype, source) filters."""
        v = abs(v)
        if self._keys is None:
            self._keys = sorted(self.d)
        tol = max(rel * v, abs_tol, 1e-300)
        i = bisect.bisect_left(self._keys, v - tol)
        out = []
        while i < len(self._keys) and self._keys[i] <= v + tol:
            for src, pt, sg in self.d[self._keys[i]]:
                if ok is None or ok(pt, src):
                    out.append((self._keys[i], src, pt, sg))
            i += 1
        return out

    def __len__(self):
        return len(self.d)


@dataclass
class Model:
    vals: Pool = field(default_factory=Pool)          # numbers of the input files
    ints: set = field(default_factory=set)            # DIMENSIONS, NSTP, numbers of list entries
    counts: dict = field(default_factory=dict)        # {"rows": {75}, "steps": {30, 31}, "cells": {7500}, ...}
    dts: Pool = field(default_factory=Pool)           # time step lengths
    grid: Pool = field(default_factory=Pool)          # cell edges and centres, vertices, extents
    thick: set = field(default_factory=set)           # layer thicknesses
    times: Pool = field(default_factory=Pool)         # ends of periods and time steps, step lengths
    total_time: float = 0.0
    sums: Pool = field(default_factory=Pool)          # column sums of list blocks
    nrows: set = field(default_factory=set)
    extents: set = field(default_factory=set)         # length and width of the grid
    areas: set = field(default_factory=set)           # cell areas (DIS, at most 8 different)
    lname: str = "m"                                  # model length unit (DIS LENGTH_UNITS; undefined: inferred)
    tname: str = "d"                                  # model time unit (TDIS TIME_UNITS; undefined: inferred)
    labelled: tuple = (False, False)                  # (length, time) unit taken from the model's own labels
    sims: list = field(default_factory=list)
    notes: list = field(default_factory=list)
    nfiles: int = 0
    stacks: dict = field(default_factory=dict)        # {(ptype, period, cell without layer): [first values]}
    opts: set = field(default_factory=set)            # (package type, OPTIONS keyword)
    widths: set = field(default_factory=set)          # DIS cell widths (DELR, DELC; at most 8 different)


def candidates() -> set:
    """v2.7 candidate rules ($AGENT_FLOPY_CANDIDATES "all" or a comma list; here "trace"), evaluated offline before
    they become the default (scratch/gate_eval_v27)."""
    import os
    v = os.environ.get("AGENT_FLOPY_CANDIDATES", "").strip().lower()
    return {"ath2", "cnc", "trace"} if v in ("1", "all", "yes") else {x.strip() for x in v.split(",") if x.strip()}


SOLVER_KW = re.compile(r"dvclose|rclose|_maximum$|^maximum|relax|backtrack|closure|tol$|^tol|atol|rtol|xtol", re.I)
AREAL = ("RCH", "EVT", "UZF", "PCP")                  # packages that take a flux per unit area (L/T)


_READ = [0]              # bytes of input files read so far (side runs stop at MAX_SIDE)
MAX_SIDE = 150e6


def _lines(path: Path, notes: list) -> list[str]:
    try:
        n = path.stat().st_size
        if n > MAX_FILE:
            notes.append(f"{path.name}: larger than {MAX_FILE / 1e6:.0f} MB, not read")
            return []
        _READ[0] += n
        return path.read_text(errors="replace").splitlines()
    except OSError:
        return []


def _toks(line: str) -> list[str]:
    s = re.split(r"[#!]", line, maxsplit=1)[0].strip()
    return s.replace(",", " ").split() if s else []


def _blocks(path: Path, notes: list):
    """[(NAME, header tokens, token rows)] of an MF6 input file."""
    out, cur = [], None
    for l in _lines(path, notes):
        t = _toks(l)
        if not t:
            continue
        up = t[0].upper()
        if up == "BEGIN" and len(t) > 1:
            cur = (t[1].upper(), t[2:], [])
        elif up == "END" and cur is not None:
            out.append(cur)
            cur = None
        elif cur is not None:
            cur[2].append(t)
    return out


def _floats_of_file(path: Path, notes: list) -> list[float]:
    out = []
    for l in _lines(path, notes):
        for t in _toks(l):
            n = _isnum(t)
            if n:
                out.append(n[0])
    return out


_ARRAY_BLOCKS = ("GRIDDATA", "VERTICES", "CELL2D", "CONNECTIONDATA")


def _read_package(M: Model, sim: Path, ptype: str, path: Path, dims: dict, depth: int = 0):
    """Numbers of one package file into the pools. Returns {array name: [segments]} of its GRIDDATA block
    (segments: ("c", value) or ("d", [values])) for the grid geometry."""
    arrays = {}
    M.nfiles += 1
    if ptype == "IMS":
        for _, _, rows in _blocks(path, M.notes):
            for t in rows:
                for x in t[1:]:
                    n = _isnum(x)
                    if n:
                        M.vals.add(n[0], f"IMS {t[0].upper()}", "IMS")
        return arrays
    for name, hdr, rows in _blocks(path, M.notes):
        per = f" {hdr[0]}" if hdr and name == "PERIOD" else ""
        tag = f"{ptype} {name}{per}"
        if name == "DIMENSIONS":
            for t in rows:
                n = _isnum(t[1]) if len(t) > 1 else None
                if n:
                    M.ints.add(int(n[0]))
                    dims[t[0].upper()] = int(n[0])
                    kw = {"NLAY": "layers", "NROW": "rows", "NCOL": "columns", "NPER": "periods", "NCPL": "cells",
                          "NODES": "cells", "NVERT": "vertices", "NRELEASEPTS": "particles", "NREACHES": "reaches",
                          "NUZFCELLS": "cells", "NMAWWELLS": "wells", "NLAKES": "lakes"}.get(t[0].upper())
                    if kw:
                        M.counts.setdefault(kw, set()).add(int(n[0]))
                    M.counts.setdefault("entries", set()).add(int(n[0]))
            if ptype.startswith("DIS"):
                n3 = dims.get("NLAY", 1) * (dims.get("NROW", 0) * dims.get("NCOL", 0) or dims.get("NCPL", 0))
                c = M.counts.setdefault("cells", set())
                c |= {x for x in (n3, dims.get("NROW", 0) * dims.get("NCOL", 0), dims.get("NCPL", 0),
                                  dims.get("NLAY", 1) * dims.get("NCOL", 0), dims.get("NLAY", 1) * dims.get("NROW", 0),
                                  dims.get("NCOL", 0), dims.get("NROW", 0)) if x}
            continue
        if name == "OPTIONS":
            for t in rows:
                up = [x.upper() for x in t]
                M.opts.add((ptype, up[0]))
                if "FILEIN" in up and up[0] in ("TS6", "TAS6") and depth < 2:
                    f = sim / t[up.index("FILEIN") + 1].strip("'\"")
                    for bn, _, rr in _blocks(f, M.notes):
                        if bn in ("TIMESERIES", "TIME"):
                            cols = {}
                            for r in rr:
                                for j, x in enumerate(r[1:] if bn == "TIMESERIES" else r):
                                    n = _isnum(x)
                                    if n:
                                        cols.setdefault(j, []).append(n[0])
                            for j, c in cols.items():
                                M.vals.add_many(c, f"{ptype} time series", ptype)
                    continue
                for x in t[1:]:
                    n = _isnum(x)
                    if n and not n[1] or n and up[0] in ("XORIGIN", "YORIGIN", "ANGROT", "DENSITY", "STOPTIME",
                                                         "STOP_AT_WEAK_SINK", "TIME_CONVERSION",
                                                         "LENGTH_CONVERSION", "UNIT_CONVERSION", "DENSEREF",
                                                         "VISCREF", "HEAT_CAPACITY_WATER", "DENSITY_WATER",
                                                         "LATENT_HEAT_VAPORIZATION", "STOPTRAVELTIME",
                                                         "SURFDEP", "MAXIMUM_DEPTH_CHANGE", "ZERO"):
                        M.vals.add(n[0], f"{ptype} {up[0]}", ptype)
                        dims[up[0]] = n[0]
            continue
        if ptype == "TDIS" and name == "PERIODDATA":
            t_end, steps, nsteps_all = 0.0, 0, []
            for t in rows:
                n = [_isnum(x) for x in t[:3]]
                if len(n) < 3 or not all(n):
                    continue
                perlen, nstp, mult = n[0][0], int(n[1][0]), n[2][0]
                M.vals.add(perlen, "TDIS PERLEN", "TDIS")
                M.ints.add(nstp)
                M.counts.setdefault("steps", set()).add(nstp)
                nsteps_all.append(nstp)
                if mult != 1.0:
                    M.vals.add(mult, "TDIS TSMULT", "")
                dt = perlen / nstp if mult == 1.0 or nstp < 1 else perlen * (mult - 1.0) / (mult ** nstp - 1.0)
                M.times.add(dt, "first time step length", "TDIS")
                M.dts.add(dt, "time step length" if mult == 1.0 else "first time step length", "TDIS")
                tt = t_end
                if steps + nstp <= 20000:
                    for _ in range(max(nstp, 0)):
                        tt += dt
                        M.times.add(tt, "end of a time step", "TDIS")
                        dt *= mult
                    steps += nstp
                t_end += perlen
                M.times.add(t_end, "end of a period", "TDIS")
            M.total_time = max(M.total_time, t_end)
            st = M.counts.setdefault("steps", set())
            st.add(sum(nsteps_all))
            st |= {sum(nsteps_all[k:]) for k in range(1, min(len(nsteps_all), 4))}     # without the first periods
            M.counts.setdefault("periods", set()).add(len(nsteps_all))
            continue
        if name in _ARRAY_BLOCKS and not (name == "CONNECTIONDATA" and not ptype.startswith("DIS")):
            cur, fac = None, 1.0
            coords = name in ("VERTICES", "CELL2D")
            col = {}
            for t in rows:
                first = _isnum(t[0])
                up = t[0].upper()
                if first is None and up not in ("CONSTANT", "INTERNAL", "OPEN/CLOSE"):
                    cur, fac = t[0].lower(), 1.0
                    arrays.setdefault(cur, [])
                    continue
                if up == "CONSTANT":
                    n = _isnum(t[1]) if len(t) > 1 else None
                    if n:
                        arrays.setdefault(cur, []).append(("c", n[0]))
                    continue
                if up in ("INTERNAL", "OPEN/CLOSE"):
                    U_ = [x.upper() for x in t]
                    fac = 1.0
                    if "FACTOR" in U_ and U_.index("FACTOR") + 1 < len(t):
                        n = _isnum(t[U_.index("FACTOR") + 1])
                        fac = n[0] if n else 1.0
                    seg = []
                    if up == "OPEN/CLOSE" and len(t) > 1 and "(BINARY)" not in U_ and "BINARY" not in U_:
                        seg = [x * fac for x in _floats_of_file(sim / t[1].strip("'\""), M.notes)]
                    arrays.setdefault(cur, []).append(("d", seg))
                    continue
                if coords:                                     # iv xv yv / icell2d xc yc ncvert icvert...
                    fl = [(_isnum(x) or (None,))[0] for x in t[1:3]]
                    if len(fl) == 2 and None not in fl:
                        col.setdefault("x", []).append(fl[0])
                        col.setdefault("y", []).append(fl[1])
                    continue
                vals = [n[0] * fac for n in (_isnum(x) for x in t) if n]
                segs = arrays.setdefault(cur, [])
                if not segs or segs[-1][0] != "d":
                    segs.append(("d", []))
                segs[-1][1].extend(vals)
            for k, c in col.items():
                for v in set(c):
                    M.grid.add(v, f"{ptype} {name.lower()} {k}", ptype)
                M.vals.add_many(c, f"{ptype} {name.lower()} {k}", ptype)
            for nm, segs in arrays.items():
                allv = [s[1] for s in segs if s[0] == "c"]
                for s in segs:
                    if s[0] == "d":
                        allv += s[1]
                if nm and nm.startswith(("i", "ja", "ihc")) and nm not in ("ic",):
                    continue                                   # integer arrays (idomain, icelltype, iconvert)
                M.vals.add_many(allv, f"{ptype} {nm}", ptype)
            continue
        # list blocks: leading integers are cell or feature numbers; keywords name the setting
        cols, counts = {}, 0
        for t in rows:
            up0 = t[0].upper()
            if up0 == "OPEN/CLOSE" and len(t) > 1 and depth < 2:
                for l in _lines(sim / t[1].strip("'\""), M.notes):
                    tt = _toks(l)
                    if tt:
                        rows.append(tt)
                continue
            lead, key, j, ids = True, "", 0, []
            for x in t:
                n = _isnum(x)
                if n is None:
                    lead = False
                    if re.fullmatch(r"[A-Za-z_][\w-]*", x):
                        key = x.upper()
                    continue
                if n[1] and lead:
                    M.ints.add(int(n[0]))
                    ids.append(int(n[0]))
                    continue
                lead = False
                cols.setdefault((key, j), []).append(n[0])
                if j == 0 and len(ids) in (2, 3) and name == "PERIOD" and ptype in ("WEL", "SRC", "ESL"):
                    M.stacks.setdefault((ptype, per.strip(), tuple(ids[1:])), []).append(n[0])
                j += 1
            if j == 0 and len(ids) >= 2 and name == "PERIOD":      # "1 21600" in a hand-written file: id, value
                cols.setdefault((key, 0), []).append(float(ids[-1]))
            counts += 1
        if counts:
            M.nrows.add(counts)
            M.counts.setdefault("entries", set()).add(counts)
        for (key, j), c in cols.items():
            what = key or f"column {j + 1}"
            M.vals.add_many(c, f"{tag} {what}".strip(), ptype)
            if len(c) > 1 and (j == 0 or key):
                M.sums.add(sum(c), f"sum of {len(c)} entries of {tag} {what}", ptype)
                mult = {}
                for v in c:
                    mult[v] = mult.get(v, 0) + 1
                if 1 < len(mult) <= MAX_UNIQUE:
                    for v, m_ in mult.items():
                        if m_ > 1:
                            M.sums.add(v * m_, f"{m_} equal entries of {v:.8g} in {tag} {what}", ptype)
    return arrays


def _expand(segs, n):
    out = []
    for kind, v in segs or []:
        out += [v] * n if kind == "c" else list(v)
    return out


def _grid_geometry(M: Model, ptype: str, arrays: dict, dims: dict):
    """Cell edges, centres and extents of a DIS grid; layer thicknesses of DIS / DISV."""
    nlay, nrow, ncol = dims.get("NLAY", 1), dims.get("NROW", 0), dims.get("NCOL", 0)
    x0, y0 = float(dims.get("XORIGIN", 0.0)), float(dims.get("YORIGIN", 0.0))
    if ptype == "DIS" and nrow and ncol:
        for nm, n, o, rev in (("delr", ncol, x0, False), ("delc", nrow, y0, True)):
            d = _expand(arrays.get(nm), n)[:n]
            if len(d) != n:
                continue
            if rev:
                d = d[::-1]
            e = [0.0]
            for w in d:
                e.append(e[-1] + w)
            ax = "x" if nm == "delr" else "y"
            for off in {0.0, o}:
                for a, b in zip(e[:-1], e[1:]):
                    M.grid.add(a + off, f"cell edge ({ax})", "DIS")
                    M.grid.add(0.5 * (a + b) + off, f"cell centre ({ax})", "DIS")
                M.grid.add(e[-1] + off, f"grid extent ({ax})", "DIS")
            M.grid.add(e[-1], f"grid length ({ax})", "DIS")
            M.extents.add(round(e[-1], 6))
        dr, dc = set(_expand(arrays.get("delr"), ncol)[:ncol]), set(_expand(arrays.get("delc"), nrow)[:nrow])
        if len(dr) * len(dc) <= 8:
            M.areas |= {a * b for a in dr for b in dc}
        if len(dr | dc) <= 8:
            M.widths |= {float(w) for w in dr | dc if w}
    ncpl = nrow * ncol if ptype == "DIS" else dims.get("NCPL", 0)
    if not ncpl:
        return
    top = _expand(arrays.get("top"), ncpl)[:ncpl]
    bot = _expand(arrays.get("botm"), ncpl)
    if len(top) != ncpl or len(bot) < ncpl * nlay:
        segs = [s for s in arrays.get("botm") or []]
        if arrays.get("top") and all(s[0] == "c" for s in (arrays.get("top") or []) + segs) and segs:
            z = [arrays["top"][0][1]] + [s[1] for s in segs]
            M.thick |= {round(a - b, 9) for a, b in zip(z[:-1], z[1:]) if a > b}
            M.thick.add(round(z[0] - z[-1], 9))
            for a, b in zip(z[:-1], z[1:]):
                M.grid.add(0.5 * (a + b), "layer centre (z)", "DIS")
        return
    th, prev = set(), top
    for k in range(nlay):
        cur = bot[k * ncpl:(k + 1) * ncpl]
        th |= {round(a - b, 9) for a, b in zip(prev, cur) if a > b}
        prev = cur
        if len(th) > MAX_UNIQUE:
            break
    tot = {round(a - b, 9) for a, b in zip(top, bot[(nlay - 1) * ncpl:nlay * ncpl]) if a > b}
    if len(th) <= MAX_UNIQUE:
        M.thick |= th
    if len(tot) <= 8:
        M.thick |= tot
    prev = top
    for k in range(nlay):                               # layer centres where the layers are flat
        cur = bot[k * ncpl:(k + 1) * ncpl]
        mid = {round(0.5 * (a + b), 9) for a, b in zip(prev, cur)}
        if len(mid) <= 4:
            for v in mid:
                M.grid.add(v, "layer centre (z)", "DIS")
        prev = cur


def read_sim(sim: Path, M: Model | None = None) -> Model:
    """The numbers of one simulation's input files (added to M)."""
    M = M or Model()
    sim = Path(sim)
    M.sims.append(sim)
    files = []                                          # (ptype, path)
    for name, _, rows in _blocks(sim / "mfsim.nam", M.notes):
        for t in rows:
            up = t[0].upper()
            if name == "TIMING" and up.startswith("TDIS") and len(t) > 1:
                files.append(("TDIS", sim / t[1].strip("'\""), None))
            elif name == "MODELS" and len(t) > 1:
                files.append(("NAM", sim / t[1].strip("'\""), up.replace("6", "")))
            elif name == "EXCHANGES" and len(t) > 1:
                files.append((up.replace("6", ""), sim / t[1].strip("'\""), None))
            elif name == "SOLUTIONGROUP" and up.startswith(("IMS", "EMS")) and len(t) > 1:
                files.append(("IMS", sim / t[1].strip("'\""), None))
    named = {f[1].resolve() for f in files}
    try:        # model name files of the folder that mfsim.nam does not list (a GWF model run before its PRT / GWT model)
        for f in sorted(sim.glob("*.nam")):
            if f.name.lower() != "mfsim.nam" and f.resolve() not in named and f.stat().st_size < 1e5 and \
                    re.search(r"BEGIN\s+packages", f.read_text(errors="replace"), re.I):
                files.append(("NAM", f, None))
    except OSError:
        pass
    M.stacks = {}
    for ptype, path, mtype in files:
        if ptype != "NAM":
            _read_package(M, sim, ptype, path, {})
            continue
        dims, pk = {}, []
        for name, _, rows in _blocks(path, M.notes):
            if name == "PACKAGES":
                pk = [(t[0].upper().rstrip("6"), sim / t[1].strip("'\"")) for t in rows if len(t) > 1]
        pk.sort(key=lambda x: not x[0].startswith("DIS"))
        for pt, pp in pk:
            if pt in ("OC", "OBS", "IMS"):
                continue
            arrays = _read_package(M, sim, pt, pp, dims)
            if pt.startswith("DIS"):
                _grid_geometry(M, pt, arrays, dims)
    if len(M.stacks) <= 20000:                          # a well screened in several layers: the sum over its cells
        for (pt, per, cid), c in M.stacks.items():
            if len(c) > 1:
                M.sums.add(sum(c), f"sum of the {len(c)} {pt} entries at {cid}" + (f", period {per}" if per else ""), pt)
    if len(M.sims) == 1:
        try:
            import mf6_units as MU
            tu, lu = MU.time_units(sim), MU.length_units(sim)
            tu = MU.dfw_time_units(sim) or tu           # an explicit DFW TIME_CONVERSION over the TDIS label (v2.6.3)
            if lu in _LEN_NAME:
                M.lname, M.labelled = _LEN_NAME[lu], (True, M.labelled[1])
            if tu in _TIME_NAME:
                M.tname, M.labelled = _TIME_NAME[tu], (M.labelled[0], True)
        except Exception:  # noqa: BLE001
            pass
    return M


def read_scripts(ws: Path, max_files: int = 60) -> tuple[Pool, list]:
    """Numeric literals (and numbers inside short strings) of the *.py files below ws (3 levels)."""
    P, files = Pool(), []

    def walk(d: Path, level: int):
        try:
            items = sorted(d.iterdir())
        except OSError:
            return
        for p in items:
            if p.name.startswith((".", "__")):
                continue
            if p.is_file() and p.suffix == ".py":
                files.append(p)
            elif p.is_dir() and level < 3 and not (p / "mfsim.nam").exists() and p.name not in ("site-packages",):
                walk(p, level + 1)
            elif p.is_dir() and level < 3:
                files.extend(sorted(q for q in p.glob("*.py")))
    walk(ws, 0)
    files = files[:max_files]
    numre = re.compile(r"(?<![\w.])[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?(?![\w])")
    for f in files:
        try:
            if f.stat().st_size > 2e6:
                continue
            src = f.read_text(errors="replace")
        except OSError:
            continue
        name = f.name
        try:
            tree = ast.parse(src)
        except (SyntaxError, ValueError, RecursionError):
            code = re.sub(r"#.*", "", src)
            for m in numre.finditer(code):
                P.add(float(m.group(0)), name)
            continue
        doc = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant) and isinstance(node.value.value, str):
                doc.add(id(node.value))
        if True:
            # v2.7 (skill gap G7, step 2b HSP06; kept after the offline evaluation): numbers given to solver settings (dvclose=1e-8,
            # rcloserecord, *_maximum, tolerances) are not quantities of the request: an SI value 1e-08 of
            # '1.0e-6 cm/s' matched outer_dvclose and hid the missing conversion
            for node in ast.walk(tree):
                if isinstance(node, ast.keyword) and node.arg and SOLVER_KW.search(node.arg):
                    doc |= {id(n) for n in ast.walk(node.value) if isinstance(n, ast.Constant)}
                elif isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and SOLVER_KW.search(t.id)
                                                          for t in node.targets):
                    doc |= {id(n) for n in ast.walk(node.value) if isinstance(n, ast.Constant)}
        for node in ast.walk(tree):
            if not isinstance(node, ast.Constant) or id(node) in doc:
                continue
            v = node.value
            if isinstance(v, bool):
                continue
            if isinstance(v, (int, float)):
                P.add(float(v), name)
            elif isinstance(v, str) and len(v) <= 200:
                for m in numre.finditer(v.replace(",", " ")):
                    try:
                        P.add(float(m.group(0)), name)
                    except ValueError:
                        pass
    return P, files


# ================================================================================================
# 3. tracing
# ================================================================================================
_K, _Q, _TR, _RT, _IL, _A, _V = (1, 0, -1, 0), (3, 0, -1, 0), (2, 0, -1, 0), (0, 0, -1, 0), (-1, 0, 0, 0), \
    (2, 0, 0, 0), (3, 0, 0, 0)
_BND = {DL, _TR, _K, D_CONC, D_TEMP}
_PKG_DIMS = {       # dimensions a package's numbers can have: a value only counts where its dimension fits
    "DIS": {DL, _A}, "DISV": {DL, _A}, "DISU": {DL, _A}, "DISV1D": {DL}, "DIS2D": {DL}, "DISV2D": {DL},
    "TDIS": {DT}, "ATS": {DT}, "IMS": {DL},
    "IC": {DL, D_CONC, D_TEMP},
    "NPF": {_K, D0}, "STO": {_IL, D0},
    "CHD": {DL, D_CONC, D_TEMP}, "WEL": {_Q, _TR, D_CONC, D_TEMP}, "RCH": {_K, D_CONC, D_TEMP},
    "EVT": {_K, DL, D0, D_CONC, D_TEMP},
    "DRN": _BND, "RIV": _BND, "GHB": _BND,
    "HFB": {_RT},
    "DSP": {DL, _TR}, "MIP": {D0}, "CNC": {D_CONC}, "CTP": {D_TEMP},
    "PRP": {DL, DT, D0},
    "MAW": {DL, _Q, _K, _TR, D0, D_CONC, D_TEMP},
    "SFR": {DL, _K, _Q, D0, D_CONC, D_TEMP},
    "LAK": {DL, _A, _V, _K, _Q, _RT, D0, D_CONC, D_TEMP},
    "UZF": {DL, _K, D0, D_CONC, D_TEMP},
}
_PAIR = {            # value x or / a length (layer thickness, or a thickness / width of the request) -> dimension
    None: (("/", _IL),),                                             # storativity / b = Ss
    D0: (("/", _IL),),
    _IL: (("x", D0),),                                               # Ss x b = S
    _K: (("/", _RT), ("x", _TR)),                                    # K / width = HFB hydchr, leakance; K b = T
    _TR: (("/", _K),),                                               # T / b = K
    _RT: (("x", _K),),                                               # leakance x b = K
}


def _fits(dims):
    """ok(ptype, source) for a value of this dimension (None, a number without a unit: anywhere). Of the solver
    settings (IMS) only the closure criteria count."""
    if dims is None:
        return lambda pt, src="": pt != "IMS" or "CLOSE" in src.upper()
    dims = tuple(dims)

    def ok(pt, src=""):
        if pt == "IMS":
            return dims == DL and "CLOSE" in src.upper()
        if dims == DT:                       # a time: TDIS, ATS, particle release and stop times, time-series times
            return pt in ("TDIS", "ATS") or pt == "PRP" and "PACKAGEDATA" not in src or "time series" in src \
                or "TIME" in src.upper()
        if pt == "PRP":
            return dims in (DL, D0) and "PACKAGEDATA" in src
        return pt not in _PKG_DIMS or dims in _PKG_DIMS[pt]
    return ok


def _tol(c: float, rel: float) -> dict:
    """Tolerance of a comparison with a number of an MF6 input file (FloPy writes 8 decimals)."""
    return dict(rel=rel, abs_tol=5.1e-9 if abs(c) >= 9e-6 else 0.0)


def _forms(q: Quantity, c: float, M: Model, rel: float, lengths: list, direct_only: bool = False):
    """How the value c (model units) of quantity q is in the model: (form, text, partner label, hits) or None."""
    fit = _fits(q.dims)
    isint = float(c).is_integer() and abs(c) < 1e9
    if q.kind == "count":
        # rows, columns, layers, steps: the model's own dimension; cells, particles, ...: any dimension or count
        pool = M.counts.get(q.noun, set()) if q.noun in ("rows", "columns", "layers", "steps", "periods") else \
            set().union(*M.counts.values()) if M.counts else set()
        if isint and int(abs(c)) in pool:
            return "direct", f"{int(abs(c))} {q.noun} is a dimension of the model", None, []
        if q.noun in ("rows", "columns", "layers", "steps") and q.noun in M.counts:
            return None                                    # the model says otherwise (e.g. NSTP 2000, not 30)
    if q.step and q.dims == DT:
        t = M.dts.find(c, rel=max(rel, 1e-6))
        return ("time", f"{t[0][0]:.8g} is a {t[0][1]}", None, []) if t else None
    hit = M.vals.find(c, ok=fit, **_tol(c, rel))
    if hit and q.dims == DL and "diamet" in q.near and all(h[2] == "MAW" and "PACKAGEDATA" in h[1] for h in hit) \
            and not M.vals.find(c / 2.0, ok=_fits(DL), **_tol(c / 2.0, max(rel, 1e-6))):
        return "role", f"the diameter {hit[0][0]:.6g} is in {hit[0][1]}, where MAW expects the radius", None, hit
    if hit and q.dims is None and re.search(r"storativity|storage coefficient", q.near) \
            and all(h[1] == "STO ss" for h in hit) and ("STO", "STORAGECOEFFICIENT") not in M.opts:
        return "role", (f"the storativity {hit[0][0]:.6g} is in STO ss, which is the SPECIFIC storage (1/length): "
                        "use Ss = S / thickness, or the STORAGECOEFFICIENT option"), None, hit
    if hit:
        return "direct", f"{hit[0][0]:.8g} in {hit[0][1]}", None, hit
    if isint and q.kind in ("count", "bare") and int(abs(c)) in M.ints:
        return "direct", f"{int(abs(c))} is a dimension or an entry number of the model", None, []
    if direct_only:
        return None
    if q.dims in (DL, None) or q.kind == "coord":
        g = M.grid.find(c, rel=max(rel, 1e-9), abs_tol=1e-7)
        if g:
            return "grid", f"{g[0][0]:.8g} is a {g[0][1]}", None, []
        for th in M.thick:
            if abs(th - abs(c)) <= max(rel * abs(c), 1e-7):
                return "grid", f"{th:.8g} is a layer thickness", None, []
    if q.dims == DT:
        t = M.times.find(c, rel=max(rel, 1e-7))
        if t:
            return "time", f"{t[0][0]:.8g} is the {t[0][1]}", None, []
        if c > 0:
            lam = math.log(2.0) / c
            h = M.vals.find(lam, ok=_fits(_RT), **_tol(lam, max(rel, 1e-5)))
            if h:
                return "derived", f"ln 2 / {c:.6g} = {h[0][0]:.6g} in {h[0][1]}", None, h
    if q.dims in D_RATE:
        sm = M.sums.find(c, ok=fit, **_tol(c, max(rel, 1e-6)))
        if sm:
            return "sum", f"{sm[0][0]:.8g} = {sm[0][1]}", None, sm
    if q.dims == _TR and "per" in q.unit:                  # a rate per metre of boundary x its length
        for ext in sorted(M.extents) + [b for b, _ in lengths]:
            for pool in (M.sums, M.vals):
                h = pool.find(c * ext, ok=_fits(_Q), **_tol(c * ext, max(rel, 1e-5)))
                if h and ext != 1.0:
                    return "sum", f"{c:.6g} x {ext:g} = {h[0][0]:.8g}: {h[0][1]}", None, h
    if q.dims == (0, 1, -3, 0) or q.dims == _K and q.kind == "value":     # W/m2, or a rate per area, x cell area
        for ar in sorted(M.areas):
            ok2 = (lambda pt, src="": pt in ("WEL", "ESL", "SRC", "MAW", "UZF"))
            h = M.vals.find(c * ar, ok=ok2, **_tol(c * ar, max(rel, 1e-5)))
            if h and ar != 1.0:
                return "derived", f"{c:.6g} x cell area {ar:g} = {h[0][0]:.8g} in {h[0][1]}", None, h
    if q.dims == DL and "diamet" in q.near:
        h = M.vals.find(c / 2.0, ok=_fits(DL), **_tol(c / 2.0, max(rel, 1e-6)))
        if h:
            return "derived", f"{c:.6g} / 2 = {h[0][0]:.6g} in {h[0][1]}", None, h
    ops = _PAIR.get(q.dims if q.dims is None else tuple(q.dims), ())
    if q.kind in ("value", "bare") and ops and not (isint and q.dims is None):
        for b, lab in lengths:
            if b <= 0 or b == 1.0 or lab == q.label:
                continue
            for op, dd in ops:
                val = c * b if op == "x" else c / b
                fit2 = _fits(dd)
                ok = (lambda pt, src="": pt in ("STO", "CSUB")) if q.dims is None else \
                    (lambda pt, src="", f2=fit2: pt not in ("DIS", "DISV", "DISU", "TDIS", "IMS") and f2(pt, src))
                h = M.vals.find(val, ok=ok, **_tol(val, max(rel, 1e-5)))
                if h:
                    return "derived", f"{c:.6g} {op} {b:g} = {h[0][0]:.6g} in {h[0][1]}", lab, h
    return None


def stated_units(text: str) -> tuple:
    """(length, time) unit the request asks the model to be built in ("in metres and seconds", "model units:
    m, d"); (None, None) when it does not say."""
    t = _clean(text)
    m = re.search(r"\b(met(?:er|re)s|feet|centimet(?:er|re)s)\s?(?:and|,|&)\s?(seconds|minutes|hours|days|years)\b", t,
                  re.I) or re.search(r"\bunits?\b[^.;\n]{0,25}?\b(m|ft|cm)\s?(?:and|,|&)\s?(s|min|h|d)\b(?!\s?[=/])", t)
    if not m:
        return None, None
    ln = {"m": "m", "f": "ft", "c": "cm"}[m.group(1)[0].lower()]
    w = m.group(2).lower()
    tn = "s" if w.startswith("s") else "min" if w.startswith("mi") else "h" if w.startswith("h") else \
        "yr" if w.startswith("y") else "d"
    return ln, tn


def _infer_units(qs: list, M: Model, yd, stated=(None, None)) -> None:
    """Model units the labels do not give: the units the request states, else the pair (length, time) under which
    most quantities of the request are in the input as numbers (default m, d; another pair needs two more
    matches). Sets M.lname, M.tname."""
    ln = [M.lname] if M.labelled[0] else [stated[0]] if stated[0] else ["m", "cm", "ft", "mm"]
    tn = [M.tname] if M.labelled[1] else [stated[1]] if stated[1] else ["d", "s", "min", "h", "yr"]
    if len(ln) * len(tn) == 1:
        M.lname, M.tname = ln[0], tn[0]
        return
    best, base, top = (ln[0], tn[0]), None, 0
    for l_ in ln:
        for t_ in tn:
            got = set()
            for q in qs:
                if not q.unit or q.dims is None or not q.value or not (q.dims[0] or q.dims[2]) or q.loose:
                    continue
                mv = model_values(q, l_, t_, yd)
                if mv and M.vals.find(mv[0][0], ok=_fits(q.dims), **_tol(mv[0][0], 1e-3)):
                    got.add(q.label)
            if base is None:
                base, top = got, len(got)
            elif len(got) > top and (len(got) >= len(base) + 2 or got > base):
                best, top = (l_, t_), len(got)       # two more matches, or one more and none lost
    M.lname, M.tname = best


def _sign_hint(words: str) -> int:
    """-1: the request says water is taken out; +1: put in; 0: no hint or both."""
    out = bool(re.search(r"pump(?:s|ed|ing)?\b(?! (?:deliver|feed|inject))|abstract|extract|withdraw|dewater"
                         r"|production well|supply well", words))
    inn = bool(re.search(r"inject|recharge well|infiltrat|reinject|deliver|feeds?\b|leak|into the|enters?\b|inflow"
                         r"|discharges? (?:in)?to|return", words))
    return -1 if out and not inn else 1 if inn and not out else 0


def trace(ws, request_text: str, max_sims: int = 4, max_items: int = 12, answers: dict | None = None,
          sources=None) -> dict:
    """Trace every quantity of the request into the simulations and scripts of ws. Returns a dict with the
    quantities (status, how, flag), the flagged ones (at most max_items), and which of them trace.json answers.
    sources: the answer-source simulations (finish_gate.py passes the ones it chose, e.g. from the answers'
    provenance); None: chosen as finish_gate.choose_sims does without provenance."""
    ws = Path(ws)
    _READ[0] = 0
    qs = extract(request_text)
    yd = year_days_of(request_text)
    res = {"ws": str(ws), "quantities": qs, "flags": [], "more": 0, "answered": [], "unanswered": [],
           "sims": [], "scripts": [], "notes": [], "year_days": yd, "skip": ""}
    try:
        import finish_gate as FG
        sims = FG.find_sims(ws)
        if sources:
            source = {Path(s) for s in sources}
            sims = sims + [s for s in source if s not in sims]
        else:
            chosen, source = FG.choose_sims(ws, sims, max_sims)
    except Exception as e:  # noqa: BLE001
        sims, chosen, source = [], [], set()
        res["notes"].append(f"simulations not found ({e})")
    src = [s for s in sims if s in source]
    if not src:
        res["skip"] = "no simulation (mfsim.nam) below WS: nothing to trace into"
        return res
    M = Model()
    for s in src:
        read_sim(s, M)
    others = sorted((x for x in sims if x not in source), key=lambda d: FG._mtime(d / "mfsim.nam"), reverse=True)
    side_box = []

    def side() -> Model:        # the other simulations of WS (scenarios, side runs): read when first needed
        if not side_box:
            sm = Model()
            for s in others[:8]:
                if _READ[0] < MAX_SIDE:
                    read_sim(s, sm)
            sm.lname, sm.tname = M.lname, M.tname
            side_box.append(sm)
        return side_box[0]
    S, files = read_scripts(ws)
    _infer_units(qs, M, yd, stated_units(request_text))
    res["sims"] = [str(s.relative_to(ws)) if s != ws else "." for s in src]
    res["scripts"] = [str(f.relative_to(ws)) for f in files]
    res["notes"] += M.notes
    res["model_units"] = f"{M.lname}, {M.tname}"
    if not all(M.labelled):
        res["units_note"] = "unit labels undefined: " + ("m and d assumed" if (M.lname, M.tname) == ("m", "d")
                                                         else "inferred from the numbers")

    # lengths that may multiply or divide another quantity: layer thicknesses and the request's widths / thicknesses
    lengths, seen = [], set()
    for th in sorted(M.thick):
        if th > 0 and round(th, 9) not in seen and len(lengths) < 12:
            seen.add(round(th, 9))
            lengths.append((th, None))
    readings = {}                                      # label -> values in model units (every reading)
    for q in qs:
        mv = model_values(q, M.lname, M.tname, yd)
        readings[q.label] = [c for c, _ in mv] if mv else [abs(q.value)]
        if q.dims == DL and q.kind == "value" and q.value and re.search(
                r"thick|wide|width|apert|line[rd]|gouge|sediment|bed\b|of (?:\w+ )?(?:clay|silt|till)", q.near):
            b = readings[q.label][0]
            if round(b, 9) not in seen and len(lengths) < 40:
                seen.add(round(b, 9))
                lengths.append((b, q.label))
    by_label = {q.label: q for q in qs}
    used = {}

    for q in qs:
        if q.value == 0:
            q.status, q.how = "zero", "zero is not traced"
            continue
        raw = abs(q.value)
        mv = model_values(q, M.lname, M.tname, yd)
        # the bare number is a valid reading when the unit is a model unit (or one of the mass units of mg/L, g/L)
        model_unit = not q.unit or not mv or any(abs(c - raw) <= 1e-9 * raw for c, _ in mv)
        convs = [(c, note) for c, note in mv if abs(c - raw) > 1e-9 * max(raw, abs(c))]
        found = None
        if model_unit:
            f = _forms(q, raw, M, 2e-6, lengths)
            if f:
                found = ("model", f)
        if not found:
            for c, note in convs:
                f = _forms(q, c, M, 1e-3, lengths, direct_only=model_unit)
                if f:
                    found = ("converted", (f[0], f"{c:.6g} ({note}): " + f[1], f[2], f[3]))
                    break
        if found and found[1][0] == "role":             # the number is there, in the wrong role
            q.status, q.flag, q.how, q.hits = "unconverted", "UNCONVERTED", found[1][1], found[1][3]
            continue
        if found:
            kind, (form, text, partner, hits) = found
            q.status = {"direct": "as given", "grid": "grid", "time": "time", "sum": "sum", "derived": "derived"}[form] \
                if kind == "model" else {"direct": "converted"}.get(form, form + ", converted")
            q.how = text
            q.hits = hits if form == "direct" else []
            if partner:
                used[partner] = q.label
            # sign: a pumped rate that is positive in every WEL / MAW entry holding it (or the reverse)
            hint = _sign_hint(q.words) if q.dims in D_RATE[:2] else 0
            wm = [h for h in hits if h[2] in ("WEL", "MAW")]
            if hint and wm and all(h[3] == -hint for h in wm) and form in ("direct", "sum"):
                q.flag = "SIGN"
                q.how += f"; the request says {'withdrawal (negative in WEL/MAW)' if hint < 0 else 'injection (positive)'}," \
                         f" the model holds it {'positive' if hint < 0 else 'negative'}"
            continue
        # a grid dimension, a number of steps or a time step length the model states differently
        strict = q.kind == "count" and q.noun in ("rows", "columns", "layers", "steps") and q.noun in M.counts
        if (strict or q.step and len(M.dts)) and not q.loose:
            q.status, q.flag = "not found", "NOT FOUND"
            have = sorted(M.counts[q.noun]) if strict else [float(f"{k:.6g}") for k in sorted(M.dts.d)]
            q.how = (f"the model has {', '.join(str(x) for x in have[:6])} {q.noun}" if strict else
                     f"the model's time steps are {', '.join(str(x) for x in have[:6])} {M.tname}"
                     + (f", not {convs[0][0]:.6g}" if convs else ""))
            continue
        # not in the model in model units: is the bare number there although the unit needs a conversion?
        conv_script = next(((c, n) for c, n in convs if S.find(c, rel=1e-3)), None)
        raw_script = S.find(raw, rel=1e-9)
        if conv_script is None and q.unit and q.dims is not None and not model_unit:
            try:                                           # 200 kW written as 200e3, 25 cm as 0.25 (SI units)
                si = raw * U._parse_unit(_canon(q.unit), yd or 365.25, set())[0]
                if abs(si - raw) > 1e-9 * raw and S.find(si, rel=1e-6):
                    conv_script = (si, "SI units")
            except ValueError:
                pass
        sd0 = None                                         # in another simulation of WS (scenario, side run)
        if others and len(side().vals):
            for c, note in ([(raw, "as given")] if model_unit else []) + convs:
                sd0 = _forms(q, c, side(), 1e-3, lengths)
                if sd0:
                    break
        tm = convs[0][0] if q.dims == DT and convs and not model_unit else raw if q.dims == DT else 0.0
        if 0 < tm <= M.total_time * (1 + 1e-9):
            q.status, q.how = "time", f"{tm:.6g} lies inside the simulated {M.total_time:.6g}"
            continue
        if not model_unit and not q.loose and q.dims != D0:
            f = _forms(q, raw, M, 2e-6, lengths)
            # the same number may be in the model for another quantity of the request ("25 mm" and "25 m")
            other = any(o is not q and o.value and any(abs(r - raw) <= 1e-9 * raw for r in readings[o.label])
                        for o in qs)
            if f and conv_script is None and not other and f[0] not in ("grid", "time"):
                q.status, q.flag = "unconverted", "UNCONVERTED"
                c0, n0 = mv[0]
                q.how = f"{f[1]}; {c0:.6g} ({n0}) is not in the model or the scripts"
                continue
        if q.dims == _K and q.kind == "value" and not q.loose:
            # v2.7 (skill gap G7, step 2b MTR01; kept after the offline evaluation): a flux per area (recharge, ET, infiltration, rain)
            # multiplied by a cell width or area in a package that already takes a flux per area -> UNIT
            unit_hit = None
            for c in ([raw] if model_unit else []) + [c for c, _ in convs]:
                for w in sorted(M.widths | M.areas):
                    if w == 1.0:
                        continue
                    h = M.vals.find(c * w, ok=lambda pt, src="": pt in AREAL, **_tol(c * w, 1e-5))
                    if h:
                        unit_hit = (c, w, h)
                        break
                if unit_hit:
                    break
            if unit_hit:
                c, w, h = unit_hit
                q.status, q.flag = "unit", "UNIT"
                q.how = (f"{c:.6g} x {'cell width' if w in M.widths else 'cell area'} {w:g} = {h[0][0]:.6g} is in "
                         f"{h[0][1]}, which takes a flux per unit area ({M.lname}/{M.tname}): enter {c:.6g} itself")
                q.hits = h
                continue
        if "trace" in candidates() and conv_script and conv_script[1] == "SI units" and not model_unit and \
                not q.loose and q.dims not in (None, D0) and mv and not sd0:
            # candidate "trace" (v2.7, skill gap G7, step 2b HSP06; NOT kept: it blocked 23 right runs offline): only
            # the SI value is a script literal and the value in model units is in no input file
            q.status, q.flag = "script, SI only", "CONVERSION"
            q.how = (f"{conv_script[0]:.6g} (SI units) is a literal of {S.find(conv_script[0], rel=1e-6)[0][1]}, but "
                     f"{mv[0][0]:.6g} ({mv[0][1]}) is not in the model")
            continue
        if raw_script and not conv_script and not model_unit and not q.loose and q.dims == _Q and not sd0:
            q.status, q.flag = "script, as given", "CONVERSION"
            q.how = (f"{raw:.8g} is a literal of {raw_script[0][1]}, but {mv[0][0]:.6g} ({mv[0][1]}) is not in the model "
                     "(no entry, sum of entries or per-cell share) nor in a script")
            continue
        if conv_script or raw_script:
            q.status = "script" if conv_script or model_unit else "script, as given"
            q.how = (f"{conv_script[0]:.6g} ({conv_script[1]})" if conv_script else f"{raw:.8g}") + \
                f" is a literal of {(S.find(conv_script[0], rel=1e-3) if conv_script else raw_script)[0][1]}"
            continue
        sd = sd0
        if sd:
            q.status, q.how = "side run", sd[1] + " (another simulation in WS)"
            continue
        if q.loose:
            q.status, q.how = "bound", "a bound or an approximate size: not traced"
            continue
        q.status, q.flag = "not found", "NOT FOUND"
        q.how = (f"neither {raw:.8g}" + (f" nor {mv[0][0]:.6g} ({mv[0][1]})" if mv and not model_unit else "") +
                 " nor a derived form is in the model or the scripts")
    # sorption: Kd x bulk density has no unit, so the two must be in the same mass unit (L/kg with kg/L,
    # m3/kg with kg/m3): Kd = 0.152 L/kg entered as 1.52e-7 next to 1850 kg/m3 makes R - 1 a thousand times too small
    kd = [q for q in qs if q.dims == (3, -1, 0, 0) and q.value]
    rho = [q for q in qs if q.dims == D_CONC and "bulk" in q.near and q.value]
    foc = [q for q in qs if q.unit == "%" and re.search(r"foc|organic carbon", q.near)]
    kd_read = {}
    if len(kd) == 1 and len(foc) == 1 and "koc" in kd[0].near:          # Kd = Koc x foc
        kd_read[kd[0].label] = [c * abs(foc[0].value) / 100.0 for c in readings[kd[0].label]]
    if len(kd) == 1 and len(rho) == 1 and kd[0].flag in ("", "NOT FOUND"):
        fac = abs(foc[0].value) / 100.0 if kd_read else 1.0

        def in_array(q, name):
            for c in kd_read.get(q.label) or readings[q.label]:
                h = M.vals.find(c, ok=lambda pt, src: name in src, **_tol(c, 1e-3))
                if h:
                    return h[0][0]
            return None
        try:
            a, b = in_array(kd[0], "distcoef"), in_array(rho[0], "bulk_density")
            want = abs(kd[0].value) * fac * U._parse_unit(_canon(kd[0].unit))[0] * abs(rho[0].value) * \
                U._parse_unit(_canon(rho[0].unit))[0]
            if a and b and want > 0 and abs(a * b / want - 1.0) > 2e-3:
                kd[0].status, kd[0].flag = "unconverted", "UNCONVERTED"
                kd[0].how = (f"Kd x bulk density = {a * b:.4g} in the model (distcoef {a:.4g} x bulk_density {b:.6g}), "
                             f"{want:.4g} from the request: the two are not in the same mass unit, R - 1 is off "
                             f"by x{a * b / want:.3g}")
        except ValueError:
            pass
    for lab, by in used.items():                       # a length that enters through another quantity
        q = by_label.get(lab)
        if q is not None and q.flag in ("NOT FOUND", "UNCONVERTED"):
            q.status, q.flag, q.how = "derived", "", f"enters with {by}"

    order = {"UNIT": 0, "UNCONVERTED": 0, "SIGN": 1, "CONVERSION": 2, "NOT FOUND": 3}
    flagged = sorted((q for q in qs if q.flag), key=lambda q: (order[q.flag], q.kind != "value", q.pos))
    res["more"] = max(0, len(flagged) - max_items)
    res["flags"] = flagged[:max_items]
    answers = answers if answers is not None else read_answers(ws / "trace.json")
    for q in res["flags"]:
        a = answer_for(q, answers) if q.flag != "UNIT" else ""      # UNIT: fixed in the model only (candidate)
        (res["answered"] if a else res["unanswered"]).append(q)
        if a:
            q.how += f" | answered: {a}"
    return res


# ------------------------------------------------------------------------------------------------ prescribed steps
# The time steps the request prescribes ("Use 2-hour time steps in periods 2 and 3", "365 daily time steps", "120
# time steps of 1 d", "30 steps with a multiplier of 1.2"), and whether a simulation uses exactly those steps: the
# finish check's convergence test then reports a time-step change as information (finish_gate.py, check 5). Bounds
# and suggestions ("time steps of 5 days or less", "about 10 days", "e.g. 1-day steps", "fine enough") prescribe
# nothing.
_T_UNIT = r"(?:seconds?|secs?|s|minutes?|mins?|min|hours?|hrs?|hr|h|days?|d|weeks?|wk|months?|years?|yrs?|yr)"
_STEP_WORD = r"(?:time[- ]?steps?|timesteps?|steps)\b"
_SNUM = r"\d+(?:\.\d+)?(?:[eE][-+]?\d+)?"
_DAYS = {"s": 1 / 86400.0, "min": 1 / 1440.0, "h": 1 / 24.0, "d": 1.0, "wk": 7.0, "month": 365.25 / 12.0,
         "yr": 365.25}
_ADJ_DT = {"hourly": (1.0, "h"), "daily": (1.0, "d"), "weekly": (1.0, "wk"), "monthly": (1.0, "month"),
           "quarterly": (0.25, "yr"), "yearly": (1.0, "yr"), "annual": (1.0, "yr")}
_SUGGEST = re.compile(r"(?:e\.g\.|for example|such as|for instance|or similar|like)\s*\(?\s*$", re.I)
_LOOSE_STEP = re.compile(r"^\s*\(?\s*(?:or (?:less|shorter|smaller|finer|fewer|more)|at most|or so|max(?:imum)?\b)", re.I)
_PERIODS_AFTER = re.compile(r"^[\s,]*(?:in|for|during|of)\s+(?:the\s+)?(?:stress\s+)?periods?\s+(\d+)"
                            r"((?:\s*(?:,|and|to|-|through)\s*\d+)*)", re.I)


def _tunit(u: str) -> str:
    u = u.lower().rstrip(".")
    return ("s" if u in ("s", "sec", "secs", "second", "seconds") else "min" if u.startswith("min") else
            "h" if u in ("h", "hr", "hrs", "hour", "hours") else "d" if u in ("d", "day", "days") else
            "wk" if u in ("wk", "week", "weeks") else "month" if u.startswith("month") else "yr")


def _periods_after(s: str, end: int) -> list[int] | None:
    m = _PERIODS_AFTER.match(s[end:end + 60])
    if not m:
        return None
    nums = [int(m.group(1))] + [int(x) for x in re.findall(r"\d+", m.group(2) or "")]
    if re.search(r"\b(?:to|through)\b|-", m.group(2) or "") and len(nums) == 2:
        nums = list(range(nums[0], nums[1] + 1))
    return sorted(set(nums))


def prescribed_steps(text: str) -> list[dict]:
    """The time steps a request prescribes: [{"phrase", "dt": (value, unit) | None, "count": int | None,
    "per": "period" | "year" | None, "periods": [1-based] | None, "mult": float | None}]; [] when it prescribes none.
    dt units: s, min, h, d, wk, month, yr."""
    s = _clean(text)
    out = []

    def loose(a: int, b: int) -> bool:
        before = s[max(0, a - 60):a]
        return bool(_LOOSE_BEFORE.search(before) or _SUGGEST.search(before) or _LOOSE_STEP.match(s[b:b + 20])
                    or re.search(r"(?:fine|small|short) enough|so that|choose|chosen", s[max(0, a - 40):b + 30], re.I))

    def add(a, b, **kw):
        if loose(a, b):
            return
        d = {"phrase": " ".join(s[a:b].split()), "dt": None, "count": None, "per": None, "periods": None,
             "mult": None, "pos": a}
        d.update(kw)
        if d["periods"] is None:
            d["periods"] = _periods_after(s, b)
        out.append(d)
    # "2-hour time steps", "15-day steps", "10-s time steps", "quarterly (0.25-yr) time steps"
    for m in re.finditer(r"(?<![\w.])(" + _SNUM + r")\s?-?\s?(" + _T_UNIT + r")\.?\)?\s?(?:long\s|equal\s|uniform\s|"
                         r"constant\s)?" + _STEP_WORD, s, re.I):
        add(m.start(), m.end(), dt=(float(m.group(1)), _tunit(m.group(2))))
    # "time steps of 1 d", "200 time steps of 0.5 d"
    for m in re.finditer(_STEP_WORD + r"\s+of\s+(?:length\s+)?(" + _SNUM + r")\s?-?\s?(" + _T_UNIT + r")\b", s, re.I):
        a = m.start()
        c = re.search(r"(?<![\w.])(\d[\d,]*)\s+(?:equal\s+|uniform\s+)?$", s[max(0, a - 16):a])
        add(a - (len(c.group(0)) if c else 0), m.end(), dt=(float(m.group(1)), _tunit(m.group(2))),
            count=int(c.group(1).replace(",", "")) if c else None)
    # "365 daily time steps", "900 equal time steps", "(20 steps)", "12 equal steps per year"
    for m in re.finditer(r"(?<![\w.,])(\d{1,3}(?:,\d{3})+|\d+)\s+(?:(equal|uniform|daily|hourly|weekly|monthly|"
                         r"yearly|annual)\s+)?" + _STEP_WORD, s, re.I):
        if re.match(r"\s+of\s+" + _SNUM, s[m.end():m.end() + 20]):
            continue                                            # "120 time steps of 1 d": above
        if re.search(r"\b(?:layers?|rows?|columns?|periods?|cells?)\s*$", s[max(0, m.start() - 12):m.start()], re.I):
            continue
        per = re.match(r"\s*(?:per|each|a|in each|in every|every)\s+(?:stress\s+)?(year|yr|period)\b",
                       s[m.end():m.end() + 30], re.I)
        adj = (m.group(2) or "").lower()
        add(m.start(), m.end(), count=int(m.group(1).replace(",", "")), dt=_ADJ_DT.get(adj),
            per=("year" if per.group(1).lower() in ("year", "yr") else "period") if per else
            ("period" if re.search(r"each (?:stress )?period|each with|per (?:stress )?period", s[max(0, m.start() - 40):m.start()], re.I)
             else None))
    # "monthly time steps", "each with daily time steps", "quarterly (0.25-yr) time steps"
    for m in re.finditer(r"(?<![\w.,])(?<!\d )(daily|hourly|weekly|monthly|quarterly|yearly|annual)\s+(?:\([^()]{1,20}"
                         r"\)\s+)?" + _STEP_WORD, s, re.I):
        if re.search(r"\d\s+$", s[max(0, m.start() - 3):m.start()]):
            continue
        add(m.start(), m.end(), dt=_ADJ_DT[m.group(1).lower()])
    mm = re.search(r"(?:time[- ]?step\s+)?multiplier\s+(?:of\s+|=\s*|\(tsmult\)\s*)?(" + _SNUM + r")", s, re.I)
    if out and mm and not loose(mm.start(), mm.end()):
        for d in out:
            d["mult"] = float(mm.group(1))
    seen, res = set(), []
    for d in sorted(out, key=lambda d: d["pos"]):
        k = (d["dt"], d["count"], d["per"], tuple(d["periods"] or ()))
        if k in seen or any(d["pos"] >= e["pos"] and d["pos"] < e["pos"] + len(e["phrase"]) and
                            (d["dt"] is None or d["dt"] == e["dt"]) and (d["count"] is None or d["count"] == e["count"])
                            for e in res):
            continue
        seen.add(k)
        res.append(d)
    return res


def steps_followed(presc: list[dict], perioddata: list, transient: list, time_unit: str) -> tuple[bool, str]:
    """(the simulation uses exactly the prescribed steps, what it has). perioddata [(perlen, nstp, tsmult)];
    transient: per period, whether it is transient (a steady period's single step is never prescribed); time_unit:
    the model's TDIS unit (s, min, h, d, yr; '?' or '' = days)."""
    if not presc or not perioddata:
        return False, "no prescribed time steps"
    per_day = _DAYS.get({"seconds": "s", "minutes": "min", "hours": "h", "days": "d", "years": "yr"}.get(
        str(time_unit).lower(), str(time_unit).lower().rstrip("?")) or "d", 1.0)
    trans = [k for k in range(len(perioddata)) if (transient[k] if k < len(transient) else True)]
    have = "; ".join(f"period {k + 1}: {perioddata[k][1]} x {perioddata[k][0] / max(perioddata[k][1], 1):.6g}"
                     + (f" (x{perioddata[k][2]:g})" if perioddata[k][2] != 1.0 else "") for k in trans[:4]) \
        + (f"; ... ({len(trans)} transient periods)" if len(trans) > 4 else "")
    if not trans:
        return False, "no transient period"
    for d in presc:
        scope = [p - 1 for p in d["periods"] if 0 < p <= len(perioddata)] if d["periods"] else trans
        if not scope:
            return False, f"'{d['phrase']}': its periods are not in the model"
        if d["dt"] is not None:
            v, u = d["dt"]
            for k in scope:
                perlen, nstp, mult = perioddata[k]
                if nstp < 1 or abs(mult - (d["mult"] or 1.0)) > 1e-9:
                    return False, f"'{d['phrase']}': period {k + 1} has the multiplier {mult:g}"
                dt = perlen / nstp * per_day                  # days
                if u == "month":
                    ok = 28.0 - 1e-6 <= dt <= 31.0 + 1e-6
                elif u == "yr":
                    ok = any(abs(dt - v * y) <= 1e-6 * v * y for y in (365.25, 365.0))
                else:
                    want = v * _DAYS[u]
                    ok = abs(dt - want) <= 1e-6 * want
                if not ok:
                    return False, f"'{d['phrase']}': period {k + 1} has steps of {perlen / nstp:.6g} (model time units)"
        if d["count"] is not None:
            n = d["count"]
            if d["per"] == "period":
                if any(perioddata[k][1] != n for k in scope):
                    return False, f"'{d['phrase']}': not {n} steps in every period"
            elif d["per"] == "year":
                for k in scope:
                    perlen, nstp, _ = perioddata[k]
                    yrs = [perlen * per_day / y for y in (365.25, 365.0)]
                    if not any(abs(nstp - n * t) <= 1e-6 * max(n * t, 1.0) for t in yrs):
                        return False, f"'{d['phrase']}': period {k + 1} has {nstp} steps"
            else:
                tot = [sum(perioddata[k][1] for k in scope), sum(p[1] for p in perioddata)]
                if n not in tot and not any(perioddata[k][1] == n for k in scope):
                    return False, f"'{d['phrase']}': the model has {tot[0]} steps in its transient periods"
            if d["mult"] is not None and any(abs(perioddata[k][2] - d["mult"]) > 1e-9 for k in scope):
                return False, f"'{d['phrase']}': the multiplier is not {d['mult']:g}"
    return True, have


# ------------------------------------------------------------------------------------------------ trace.json
def _norm(s: str) -> str:
    return re.sub(r"\s+", " ", str(s).replace("−", "-").replace("×", "x").strip().strip("\"'`")).lower()


def read_answers(path: Path) -> dict:
    try:
        d = json.loads(Path(path).read_text())
    except (OSError, json.JSONDecodeError, UnicodeDecodeError):
        return {}
    return {_norm(k): str(v) for k, v in d.items()} if isinstance(d, dict) else {}


def answer_for(q: Quantity, answers: dict) -> str:
    """The explanation trace.json gives for q ("" if none of 8 characters or more)."""
    for k, v in answers.items():
        ok = k == _norm(q.label)
        if not ok:
            try:
                val, unit = U.parse_quantity(k)
                ok = abs(val - q.value) <= 1e-9 * max(abs(val), 1e-300) and _norm(unit) in (_norm(q.unit), "") \
                    or abs(abs(val) - abs(q.value)) <= 1e-9 * abs(val) and _norm(unit) == _norm(q.unit)
            except ValueError:
                ok = False
        if ok and len(v.strip()) >= 8:
            return v.strip()
    return ""


# ================================================================================================
# 4. report
# ================================================================================================
WHAT_TO_DO = """What to do with each flagged quantity (one line per quantity in {tj}):
  1. Look the number up in your model: in which package and cell does it act, and in which unit?
  2. UNCONVERTED / CONVERSION: the model must hold the value in model units ({mu}). Convert it with
     tools/units.py, rebuild, rerun, update answer.json.  SIGN: MF6 takes withdrawal as a negative rate.
  3. NOT FOUND: if the model needs it and it is missing, add it, rerun, update answer.json.
  4. If the model is right (the value enters in a derived form, is used only to read the results, or is not
     needed), write why in {tj}:
       {{"<quantity as printed>": "<how it enters the model, or why it is not needed>"}}
     then run trace_request.py again: answered quantities are no longer flagged."""


def report(res: dict, strict: bool = False, show_all: bool = False) -> str:
    ws = res["ws"]
    if res.get("skip"):
        return f"trace_request {ws}\n[SKIP] {res['skip']}"
    qs = res["quantities"]
    lines = [f"trace_request {ws}: {len(qs)} quantities in the request; simulation(s) {', '.join(res['sims'])}; "
             f"{len(res['scripts'])} script(s); model units {res.get('model_units', 'm, d')}"
             + (f" ({res['units_note']})" if res.get("units_note") else "")]
    tag = "FAIL" if strict else "WARN"
    for q in res["unanswered"]:
        lines.append(f"[{tag}] {q.flag} \"{q.label}\" (\"...{q.context}...\"): {q.how}"
                     + {"UNCONVERTED": " -> conversion missed?", "NOT FOUND": " -> derived, unused, or forgotten?",
                        "UNIT": " -> a flux per area times a cell size?",
                        "SIGN": " -> wrong sign?", "CONVERSION": " -> mis-converted, or derived?"}[q.flag])
    for q in res["answered"]:
        lines.append(f"[INFO] answered {q.flag} \"{q.label}\": {q.how.split(' | answered: ')[-1]}")
    if res["more"]:
        lines.append(f"[INFO] {res['more']} more quantities were not found (not listed; --max-items)")
    c = {}
    for q in qs:
        c[q.status] = c.get(q.status, 0) + 1
    lines.append("[INFO] traced: " + ", ".join(f"{v} {k}" for k, v in sorted(c.items(), key=lambda kv: -kv[1])))
    if show_all:
        for q in qs:
            lines.append(f"  {q.label:22s} {q.status:20s} {q.how[:150]}")
    for n in res["notes"][:4]:
        lines.append(f"[INFO] note: {n}")
    if res["unanswered"]:
        tj = str(Path(ws) / "trace.json")
        lines.append(WHAT_TO_DO.format(tj=tj, mu=res.get("model_units", "m, d")))
        lines.append("  trace.json to complete:")
        skel = {q.label: "" for q in res["unanswered"]}
        skel.update({q.label: q.how.split(" | answered: ")[-1] for q in res["answered"]})
        lines += ["  " + l for l in json.dumps(skel, indent=1, ensure_ascii=False).splitlines()]
    n_un, n_an = len(res["unanswered"]), len(res["answered"])
    lines.append(f"trace_request: {'FAIL' if strict and n_un else 'FLAGGED' if n_un else 'OK'} "
                 f"({n_un} flagged, {n_an} answered)")
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ws", type=Path)
    ap.add_argument("--request", type=Path, help="request text (default WS/.request.md)")
    ap.add_argument("--trace", type=Path, help="the solver's explanations (default WS/trace.json)")
    ap.add_argument("--strict", action="store_true", help="exit 1 while a flagged quantity is unanswered")
    ap.add_argument("--all", action="store_true", help="list every quantity with where it was found")
    ap.add_argument("--json", type=Path, help="write the full result as JSON")
    ap.add_argument("--max-items", type=int, default=12)
    ap.add_argument("--max-sims", type=int, default=4)
    a = ap.parse_args(argv)
    ws = a.ws.resolve()
    req = a.request or ws / ".request.md"
    try:
        text = req.read_text(errors="replace")
    except OSError:
        print(f"trace_request {ws}\n[SKIP] no request text at {req} (pass --request FILE)")
        return 0
    try:
        res = trace(ws, text, a.max_sims, a.max_items, read_answers(a.trace or ws / "trace.json"))
    except Exception as e:  # noqa: BLE001   (a bug of this tool must not block the solver)
        print(f"trace_request {ws}\n[SKIP] trace_request could not finish ({type(e).__name__}: {e})")
        return 0
    print(report(res, a.strict, a.all))
    if a.json:
        out = {k: v for k, v in res.items() if k not in ("quantities", "flags", "answered", "unanswered")}
        out["quantities"] = [q.to_dict() for q in res["quantities"]]
        for k in ("flags", "answered", "unanswered"):
            out[k] = [q.label for q in res[k]]
        a.json.write_text(json.dumps(out, indent=1, ensure_ascii=False))
    return 1 if a.strict and res["unanswered"] else 0


if __name__ == "__main__":
    sys.exit(main())

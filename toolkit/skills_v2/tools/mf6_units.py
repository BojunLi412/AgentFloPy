"""Model units for the check scripts: read TDIS TIME_UNITS and DIS LENGTH_UNITS, convert instead of assuming m and d.

MF6 converts nothing: TIME_UNITS and LENGTH_UNITS are labels, and every input must already be in them. A check
that compares a rate with a "typical" value (m/d) or with a hard-coded constant (86400 s/d) must therefore
convert the model's own units first, and must not FAIL a model only because its labels are not DAYS / METERS.

  time_units(ws)              -> "SECONDS" | "MINUTES" | "HOURS" | "DAYS" | "YEARS" | "UNDEFINED"
  length_units(ws, model)     -> "METERS" | "FEET" | "CENTIMETERS" | "UNDEFINED"
  days_per_unit(tu)           -> length of one model time unit in days (None if UNDEFINED)
  meters_per_unit(lu)         -> length of one model length unit in metres (None if UNDEFINED)
  to_m_per_d(value, ws, model) -> a velocity / rate (model L per model T) in m/d, (value, note) where note says
                                  what was assumed (UNDEFINED is taken as m and d, and the note says so)
  unit_note(ws, model)        -> "units: DAYS, METERS" for messages
"""

from __future__ import annotations

import re
from pathlib import Path

_DAYS = {"SECONDS": 1.0 / 86400.0, "MINUTES": 1.0 / 1440.0, "HOURS": 1.0 / 24.0, "DAYS": 1.0, "YEARS": 365.25}
_METERS = {"METERS": 1.0, "FEET": 0.3048, "CENTIMETERS": 0.01}
_TU_CODE = {"0": "UNDEFINED", "1": "SECONDS", "2": "MINUTES", "3": "HOURS", "4": "DAYS", "5": "YEARS"}
_LU_CODE = {"0": "UNDEFINED", "1": "FEET", "2": "METERS", "3": "CENTIMETERS"}


def _read(p: Path) -> str:
    try:
        return p.read_text(errors="replace")
    except OSError:
        return ""


def _strip(text: str) -> str:
    return "\n".join(re.split(r"[#!]", line, 1)[0] for line in text.splitlines())


def _norm_time(tok: str) -> str:
    t = tok.strip("'\"").upper()
    t = _TU_CODE.get(t, t)
    if not t.endswith("S"):
        t += "S"                      # DAY -> DAYS, SECOND -> SECONDS
    return t if t in _DAYS else "UNDEFINED"


def _norm_length(tok: str) -> str:
    t = tok.strip("'\"").upper()
    t = _LU_CODE.get(t, t)
    if not t.endswith("S"):
        t += "S"
    if t == "FEETS":
        t = "FEET"
    return t if t in _METERS else "UNDEFINED"


def time_units(ws) -> str:
    """TDIS TIME_UNITS of the simulation in ws (from the TDIS file named in mfsim.nam, else mfsim.lst)."""
    ws = Path(ws)
    nam = _strip(_read(ws / "mfsim.nam"))
    m = re.search(r"^\s*TDIS6\s+(\S+)", nam, re.I | re.M)
    if m:
        txt = _strip(_read(ws / m.group(1).strip("'\"")))
        u = re.search(r"^\s*TIME_UNITS\s+(\S+)", txt, re.I | re.M)
        return _norm_time(u.group(1)) if u else "UNDEFINED"
    m = re.search(r"SIMULATION TIME UNIT IS (\w+)", _read(ws / "mfsim.lst"))
    return _norm_time(m.group(1)) if m else "UNDEFINED"


_SEC = {"SECONDS": 1.0, "MINUTES": 60.0, "HOURS": 3600.0, "DAYS": 86400.0, "YEARS": 31557600.0}


def dfw_time_units(ws) -> str | None:
    """The time unit set by an explicit DFW TIME_CONVERSION of a CHF / OLF / SWF model in ws ("SECONDS" for 1,
    "HOURS" for 3600, ...), when it differs from the TDIS TIME_UNITS label: MF6 uses that factor and never the label
    (v2.6.3). None otherwise (no such model, no TIME_CONVERSION, a factor of no named unit, or the same unit)."""
    ws = Path(ws)
    nam = _strip(_read(ws / "mfsim.nam"))
    blk = re.search(r"BEGIN\s+MODELS(.*?)END\s+MODELS", nam, re.I | re.S)
    if not blk:
        return None
    label = time_units(ws)
    for r in (x.split() for x in blk.group(1).splitlines() if x.strip()):
        if len(r) < 2 or r[0].upper() not in ("CHF6", "OLF6", "SWF6"):
            continue
        mn = _strip(_read(ws / r[1].strip("'\"")))
        m = re.search(r"^\s*DFW6\s+(\S+)", mn, re.I | re.M)
        if not m:
            continue
        t = re.search(r"^\s*TIME_CONVERSION\s+(\S+)", _strip(_read(ws / m.group(1).strip("'\""))), re.I | re.M)
        try:
            tc = float(t.group(1).replace("d", "e").replace("D", "E")) if t else None
        except ValueError:
            tc = None
        if not tc or tc <= 0:
            continue
        unit = next((u for u, v in _SEC.items() if abs(v - tc) <= 1e-9 * v), None)
        if unit and unit != label:
            return unit
    return None


def _model_nam(ws: Path, model: str | None) -> Path | None:
    nam = _strip(_read(ws / "mfsim.nam"))
    blk = re.search(r"BEGIN\s+MODELS(.*?)END\s+MODELS", nam, re.I | re.S)
    if not blk:
        return None
    rows = [r.split() for r in blk.group(1).splitlines() if r.strip()]
    for r in rows:
        if len(r) >= 2:
            name = (r[2] if len(r) > 2 else Path(r[1]).stem).strip("'\"")
            if model is None or name.upper() == model.upper():
                return ws / r[1].strip("'\"")
    return None


def length_units(ws, model: str | None = None) -> str:
    """DIS / DISV / DISU (/ DISV1D / DIS2D / DISV2D) LENGTH_UNITS of model (default: the first model)."""
    ws = Path(ws)
    mn = _model_nam(ws, model)
    if mn is None:
        return "UNDEFINED"
    txt = _strip(_read(mn))
    m = re.search(r"^\s*(DIS6|DISV6|DISU6|DISV1D6|DIS2D6|DISV2D6)\s+(\S+)", txt, re.I | re.M)
    if not m:
        return "UNDEFINED"
    dis = _strip(_read(ws / m.group(2).strip("'\"")))
    u = re.search(r"^\s*LENGTH_UNITS\s+(\S+)", dis, re.I | re.M)
    return _norm_length(u.group(1)) if u else "UNDEFINED"


def days_per_unit(tu: str) -> float | None:
    return _DAYS.get((tu or "").upper())


def meters_per_unit(lu: str) -> float | None:
    return _METERS.get((lu or "").upper())


def to_m_per_d(value, ws, model: str | None = None):
    """(value in m/d, note). value is a velocity in the model's L/T. UNDEFINED labels are taken as m and d."""
    tu, lu = time_units(ws), length_units(ws, model)
    d, m = days_per_unit(tu), meters_per_unit(lu)
    assumed = [s for s, v in (("time unit UNDEFINED taken as days", d), ("length unit UNDEFINED taken as m", m))
               if v is None]
    v = value * (m or 1.0) / (d or 1.0)
    return v, ("; ".join(assumed) if assumed else f"model units {lu}/{tu} converted")


def unit_note(ws, model: str | None = None) -> str:
    return f"units: {time_units(ws)}, {length_units(ws, model)}"


if __name__ == "__main__":
    import sys
    w = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")
    print(time_units(w), length_units(w, sys.argv[2] if len(sys.argv) > 2 else None))

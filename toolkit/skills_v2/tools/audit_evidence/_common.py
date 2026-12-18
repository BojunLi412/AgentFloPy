"""Shared helpers of the audit_defaults evidence models (MF6 6.8.1, flopy 3.11). Not a template.

Every exp_*.py builds minimal MF6 models that differ in ONE setting, runs them with --exe, and returns a dict of
numbers. run_all.py runs them all and writes results.json next to this file; audit_defaults.py cites these numbers.
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
DEFAULT_EXE = str(REPO / ".bin" / "mf6")
DEFAULT_WORK = REPO / "scratch" / "audit_evidence"


def fresh(ws: Path) -> Path:
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    return ws


def run(sim: flopy.mf6.MFSimulation, expect_ok: bool = True) -> tuple[bool, list[str]]:
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if expect_ok and not ok:
        raise RuntimeError("MF6 failed:\n" + "\n".join(buff[-25:]))
    return ok, buff


def error_text(ws: Path, buff: list[str]) -> str:
    """The ERROR lines MF6 printed (mfsim.lst or the run buffer)."""
    lst = (Path(ws) / "mfsim.lst")
    text = lst.read_text(errors="replace") if lst.exists() else ""
    lines = [l.strip() for l in (text.splitlines() + list(buff)) if l.strip()]
    hit = [l for l in lines if "ERROR" in l.upper() or "error" in l]
    i = next((k for k, l in enumerate(lines) if "ERROR REPORT" in l.upper()), None)
    if i is not None:
        hit = lines[i:i + 6]
    return " | ".join(dict.fromkeys(hit))[:400]


def heads(ws: Path, name: str, text: str = "HEAD") -> flopy.utils.HeadFile:
    ext = {"HEAD": "hds", "CONCENTRATION": "ucn", "TEMPERATURE": "ucn"}[text]
    return flopy.utils.HeadFile(str(Path(ws) / f"{name}.{ext}"), text=text)


def last(ws: Path, name: str, text: str = "HEAD") -> np.ndarray:
    return heads(ws, name, text).get_data()


def budget_in(lst: Path, term: str) -> float:
    """Last 'term = value' of the IN part of the last cumulative/rate table (rate column) of a .lst file."""
    import re
    txt = Path(lst).read_text(errors="replace")
    tabs = [m.start() for m in re.finditer(r"BUDGET FOR ENTIRE MODEL", txt)]
    blk = txt[tabs[-1]:] if tabs else txt
    m = re.search(rf"^\s*{re.escape(term)}\s*=\s*([-+0-9.Ee]+)\s+{re.escape(term)}\s*=\s*([-+0-9.Ee]+)", blk, re.M)
    return float(m.group(2)) if m else float("nan")


def save(name: str, res: dict) -> None:
    out = HERE / "results.json"
    allres = json.loads(out.read_text()) if out.exists() else {}
    allres[name] = res
    out.write_text(json.dumps(allres, indent=1, sort_keys=True))


def rnd(x, n=5):
    if isinstance(x, dict):
        return {k: rnd(v, n) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [rnd(v, n) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(f"{float(x):.{n}g}")
    if isinstance(x, (np.integer,)):
        return int(x)
    return x

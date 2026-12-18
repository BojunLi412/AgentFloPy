"""Readers for MODFLOW 6 water-mover output (MVR, MVT, MVE); merged into skills_v2/tools/mf6_read.py
(this module re-exports them). Tested on MF6 6.8.1 / flopy 3.11.0 by `python tools_mvr.py --test [--exe MF6]`.

  mvr_rates(ws_or_file, provider=None, receiver=None, time=None, t0=None, t1=None, kind="water")
      -> {(provider_pname, id1, receiver_pname, id2): value}, value POSITIVE = moved provider -> receiver
         kind="water": m3/d from the GWF MVR budget file (MOVER-FLOW, stored NEGATIVE by MF6)
         kind="mass" / "energy": from the MVT / MVE budget file (MVT-FLOW / MVE-FLOW, stored POSITIVE)
         ids are 1-BASED (the MVR file / MF6 numbers): provider id = WEL/DRN list row, MAW well, UZF
         cell, SFR reach, LAK OUTLET; receiver id = SFR reach, LAK lake, MAW well, UZF cell.
         provider / receiver filter: a pname ("WEL-1") or (pname, id).
         time=None last saved step, a number = nearest saved time, "all" -> (times, {key: array});
         t1 given -> the VOLUME / MASS / ENERGY moved over [t0, t1] (t0 default 0; exact when every
         step is saved, as MVR writes its budget file every step).
  mvr_total(...) -> the sum of mvr_rates(...) over the selected movers (float, or (times, array)).

Why: the MVR budget file has one MOVER-FLOW record per provider x receiver PACKAGE pair per step,
mostly empty (3 packages -> 9 records per step); flopy get_data(text="MOVER-FLOW")[-1] is the last
pair (e.g. SFR-1 -> SFR-1), empty, so it reads 0 moved (details.md P8).

Usage:
    import sys; sys.path.insert(0, "<repo>/skills_v2/mvr-builder"); from tools_mvr import *
    q = mvr_rates("ws", provider="WEL-1")                 # {('WEL-1', 1, 'SFR-1', 1): 600.0}
    v = mvr_total("ws", provider="LAK-1", t0=0, t1=20)    # m3 moved from the lake outlets in 20 d
    m = mvr_total("ws", provider="WEL-1", kind="mass")    # solute mass rate carried by the moved water
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import flopy

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from mf6_read import mvr_rates, mvr_total  # noqa: E402,F401

__all__ = ["mvr_rates", "mvr_total"]


# ------------------------------------------------------------------------------ tests
def _test(exe: str) -> int:
    import importlib.util
    import shutil
    import tempfile
    here = Path(__file__).resolve().parent
    spec = importlib.util.spec_from_file_location("_mvr_tmpl", here / "reference" / "mvr_template.py")
    T = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(T)
    base = Path(tempfile.mkdtemp(prefix="tools_mvr_"))
    nbad = 0

    def ok(name, cond, detail=""):
        nonlocal nbad
        nbad += not cond
        print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))

    try:
        for mode in ("well", "mvt", "mve"):
            sim = T.build(base / mode, exe, mode)
            sim.write_simulation(silent=True)
            assert sim.run_simulation(silent=True)[0], mode
        ws = base / "well"
        r = mvr_rates(ws, provider="WEL-1", time=10.0)
        ok("well: WEL-1 1 -> SFR-1 1 at t=10 is 600 (FACTOR 0.6 of 1000)", abs(r[("WEL-1", 1, "SFR-1", 1)] - 600) < 1e-9, r)
        r = mvr_rates(ws, provider=("WEL-1", 1))
        ok("well: last step 300 (FACTOR 0.3 in period 2)", abs(r[("WEL-1", 1, "SFR-1", 1)] - 300) < 1e-9, r)
        v = mvr_total(ws, provider="WEL-1", t0=0, t1=20)
        ok("well: volume over [0, 20] = 600*10 + 300*10 = 9000", abs(v - 9000) < 1e-6, f"{v}")
        v = mvr_total(ws, provider="WEL-1", t0=5, t1=15)
        ok("well: volume over [5, 15] = 600*5 + 300*5 = 4500", abs(v - 4500) < 1e-6, f"{v}")
        t, a = mvr_total(ws, receiver="SFR-1", time="all")
        ok("well: time='all' gives every step (10) with 1100 then 800", len(t) == 10 and abs(a[0] - 1100) < 1e-9
           and abs(a[-1] - 800) < 1e-9, f"{a}")
        cb = flopy.utils.CellBudgetFile(str(ws / "gwf.mvr.bud"), precision="double")
        last = cb.get_data(text="MOVER-FLOW")[-1]
        ok("flopy get_data(text='MOVER-FLOW')[-1] is an empty pair record (the P8 trap)", len(last) == 0,
           f"{len(cb.get_data(text='MOVER-FLOW'))} records")
        ok("well: file path works as well as ws", mvr_total(ws / "gwf.mvr.bud", provider="MAW-1") == 500.0)
        try:
            mvr_rates(ws, provider="WEL-9")
            ok("unknown provider raises", False)
        except KeyError:
            ok("unknown provider raises KeyError", True)
        ws = base / "mvt"
        q = mvr_total(ws, provider="WEL-1")
        m = mvr_total(ws, provider="WEL-1", kind="mass")
        c = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION").get_data()[0][T.WEL_MVT_CELL]
        ok("mvt: mass rate of the moved well water = Q x C_cell", abs(m - q * c) < 1e-6 * m, f"{m} vs {q}*{c}")
        ok("mvt: mass is positive (MVT-FLOW stored positive, MOVER-FLOW negative)", m > 0 and q > 0)
        ws = base / "mve"
        e = mvr_total(ws, provider="LAK-1", kind="energy")
        q = mvr_total(ws, provider="LAK-1")
        tl = flopy.utils.HeadFile(str(ws / "gwe.lke.bin"), text="TEMPERATURE").get_data().ravel()[0]
        ok("mve: energy = Q x rho_w c_w x T_lake", abs(e - q * T.RHO_W * T.C_W * tl) < 1e-6 * e, f"{e:.6g}")
    finally:
        shutil.rmtree(base, ignore_errors=True)
    print(f"tools_mvr tests: {nbad} failed")
    return 1 if nbad else 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--exe", default=str(Path(__file__).resolve().parents[2] / ".bin" / "mf6"))
    a = ap.parse_args()
    if a.test:
        raise SystemExit(_test(str(Path(a.exe).resolve())))
    ap.print_help()

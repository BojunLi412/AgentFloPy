"""Fast tests of skills_v2/tools/trace_request.py (no MODFLOW run: the simulations are small hand-written MF6 input
files in a temp folder).

  extract            numbers, units, lists, ranges, labels, calendar years and exponents of a request
  unconverted        "60 ft/d" entered as 60 in NPF is flagged UNCONVERTED
  converted          18.288 m/d in NPF is found (converted), no flag
  per-cell rate      1200 m3/d split over the 6 layers of one well (-200 each) is found as a sum, no flag
  derived HFB        hydchr = K / width is found; the same with K left in ft/d is UNCONVERTED
  conversion         a script that holds 250 (gpm) while WEL holds -0.657 is flagged CONVERSION
  steps              "30 steps" against NSTP 2000 is NOT FOUND
  storativity        storativity 4e-4 typed into STO ss is flagged (Ss = S / b)
  seconds            a model labelled SECONDS takes 5e-5 m/s as given
  trace.json         an explanation clears a flag; --strict exits 1 only while a flag is unanswered
  prescribed steps   (v2.6.1) the time steps a request prescribes ("Use 2-hour time steps in periods 2 and 3",
                     "365 daily time steps", "120 time steps of 1 d", "12 equal steps per year", "monthly time
                     steps"), not bounds or suggestions ("time steps of 5 days or less", "e.g. 30 steps", "about 10
                     days"); steps_followed: exactly those steps (periods named, counts, multiplier, model units)

Run:  PYTHONNOUSERSITE=1 python skills_v2/tools/test_trace_request.py      (or: python -m pytest this file)
Exit code 1 if any check fails.
"""
from __future__ import annotations

import contextlib
import io
import json
import shutil
import sys
import tempfile
import traceback
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import trace_request as T  # noqa: E402

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(f"  {'ok  ' if ok else 'FAIL'} {name}" + (f"  ({detail})" if detail and not ok else ""))
    return ok


# ------------------------------------------------------------------------------------------------ fake simulation
def make_ws(root: Path, name: str, *, k="CONSTANT 10.0", nlay=1, wel=(), hfb=(), periods=((1.0, 1, 1.0),),
            sto=None, time_units="days", script=None) -> Path:
    """A one-model MF6 simulation written by hand: 10 x 10 cells of 100 m, top 0, layers 10 m thick."""
    ws = root / name
    ws.mkdir(parents=True)
    pk = ["DIS6 gwf.dis dis", "NPF6 gwf.npf npf", "IC6 gwf.ic ic"]
    w = lambda f, txt: (ws / f).write_text(txt)  # noqa: E731
    w("mfsim.nam", "BEGIN options\nEND options\nBEGIN timing\n  TDIS6 sim.tdis\nEND timing\nBEGIN models\n"
                   "  gwf6 gwf.nam gwf\nEND models\nBEGIN exchanges\nEND exchanges\nBEGIN solutiongroup 1\n"
                   "  ims6 sim.ims gwf\nEND solutiongroup 1\n")
    w("sim.tdis", f"BEGIN options\n  TIME_UNITS {time_units}\nEND options\nBEGIN dimensions\n  NPER {len(periods)}\n"
                  "END dimensions\nBEGIN perioddata\n" + "".join(f"  {a} {b} {c}\n" for a, b, c in periods) +
                  "END perioddata\n")
    w("sim.ims", "BEGIN nonlinear\n  OUTER_DVCLOSE 1e-6\n  OUTER_MAXIMUM 100\nEND nonlinear\n")
    botm = " ".join(f"{-10.0 * (i + 1)}" for i in range(nlay))
    w("gwf.dis", f"BEGIN options\n  LENGTH_UNITS meters\nEND options\nBEGIN dimensions\n  NLAY {nlay}\n  NROW 10\n"
                 f"  NCOL 10\nEND dimensions\nBEGIN griddata\n  delr\n    CONSTANT 100.0\n  delc\n    CONSTANT 100.0\n"
                 f"  top\n    CONSTANT 0.0\n  botm\n    INTERNAL FACTOR 1.0\n      {botm}\nEND griddata\n")
    w("gwf.npf", f"BEGIN griddata\n  icelltype\n    CONSTANT 0\n  k\n    {k}\nEND griddata\n")
    w("gwf.ic", "BEGIN griddata\n  strt\n    CONSTANT 50.0\nEND griddata\n")
    if wel:
        pk.append("WEL6 gwf.wel wel")
        w("gwf.wel", f"BEGIN dimensions\n  MAXBOUND {len(wel)}\nEND dimensions\nBEGIN period 1\n" +
          "".join(f"  {c[0]} {c[1]} {c[2]} {q:.8E}\n" for c, q in wel) + "END period 1\n")
    if hfb:
        pk.append("HFB6 gwf.hfb hfb")
        w("gwf.hfb", f"BEGIN dimensions\n  MAXHFB {len(hfb)}\nEND dimensions\nBEGIN period 1\n" +
          "".join(f"  1 {i} 5 1 {i} 6 {h:.8f}\n" for i, h in hfb) + "END period 1\n")
    if sto:
        opts, ss = sto
        pk.append("STO6 gwf.sto sto")
        w("gwf.sto", f"BEGIN options\n{opts}END options\nBEGIN griddata\n  iconvert\n    CONSTANT 0\n  ss\n"
                     f"    CONSTANT {ss}\n  sy\n    CONSTANT 0.0\nEND griddata\nBEGIN period 1\n  TRANSIENT\nEND period 1\n")
    w("gwf.nam", "BEGIN options\nEND options\nBEGIN packages\n" + "".join(f"  {p}\n" for p in pk) + "END packages\n")
    if script:
        w("build.py", script)
    return ws


def flags(res):
    return {q.label: q.flag for q in res["flags"]}


def status(res, label):
    return next((q.status for q in res["quantities"] if q.label == label), None)


# ------------------------------------------------------------------------------------------------ tests
def case_extract():
    qs = T.extract("Monitoring well MW-12 in layer 2 records K = 60 ft/d and K = 2.9×10⁻⁴ m/s; the well pumps "
                   "350 US gal/min from 1995-2024. The gouge K lies between 1e-4 and 1 m/d. Domain 1,200 m wide, "
                   "base at −26 m, recharge 300 mm/yr (use 365 days per year), a 10-day test, 30 % porosity.\n"
                   "---\nWrite answer.json with exactly these keys: `h_mw12_m`")
    lab = {q.label: q for q in qs}
    check("extract: 60 ft/d with its unit", "60 ft/d" in lab and abs(lab["60 ft/d"].value - 60) < 1e-12)
    check("extract: 2.9x10^-4 m/s is 2.9e-4", any(abs(q.value - 2.9e-4) < 1e-15 and q.unit == "m/s" for q in qs))
    check("extract: 350 US gal/min", "350 US gal/min" in lab)
    check("extract: range shares the unit (1e-4 m/d)", any(q.value == 1e-4 and q.unit == "m/d" for q in qs))
    check("extract: thousands separator 1,200 m", any(q.value == 1200 and q.unit == "m" for q in qs))
    check("extract: unicode minus -26 m", any(q.value == -26 and q.unit == "m" for q in qs))
    check("extract: 10-day", any(q.value == 10 and q.dims == T.DT for q in qs))
    check("extract: 30 %", any(q.value == 30 and q.unit == "%" for q in qs))
    vals = {q.value for q in qs}
    check("extract: labels left out (MW-12, layer 2, 1995-2024, 365 d/yr, key name)",
          not ({12.0, 2.0, 1995.0, 2024.0, 365.0} & vals), str(sorted(vals)))
    check("extract: year length read", T.year_days_of("recharge 300 mm/yr (use 365 days per year)") == 365.0)


def case_unconverted_and_converted(root):
    req = "The aquifer has a hydraulic conductivity of 60 ft/d."
    res = T.trace(make_ws(root, "unconv", k="CONSTANT 60.0"), req, answers={})
    check("unconverted: 60 ft/d entered as 60 is flagged UNCONVERTED", flags(res).get("60 ft/d") == "UNCONVERTED",
          str(flags(res)))
    res = T.trace(make_ws(root, "conv", k="CONSTANT 18.288"), req, answers={})
    check("converted: 18.288 m/d is found, no flag", not res["flags"] and status(res, "60 ft/d") == "converted",
          f"{flags(res)} {status(res, '60 ft/d')}")


def case_per_cell_rate(root):
    req = "The supply well pumps 1200 m3/d, drawing equally from all six layers."
    wel = [((k + 1, 5, 5), -200.0) for k in range(6)]
    res = T.trace(make_ws(root, "percell", nlay=6, wel=wel), req, answers={})
    check("per-cell rate: 6 x -200 m3/d found as the total 1200 m3/d", "1200 m3/d" not in flags(res)
          and (status(res, "1200 m3/d") or "").startswith("sum"), f"{flags(res)} {status(res, '1200 m3/d')}")


def case_hfb_derived(root):
    req = "The fault gouge is 1.8 m wide with K = 0.05 ft/d; represent it with HFB."
    good = [(i, 0.01524 / 1.8) for i in range(1, 11)]
    res = T.trace(make_ws(root, "hfb_ok", hfb=good), req, answers={})
    check("derived: hydchr = K / width found", not res["flags"], str(flags(res)))
    bad = [(i, 0.05 / 1.8) for i in range(1, 11)]
    res = T.trace(make_ws(root, "hfb_bad", hfb=bad), req, answers={})
    check("derived: hydchr with K left in ft/d is UNCONVERTED", flags(res).get("0.05 ft/d") == "UNCONVERTED",
          str(flags(res)))


def case_conversion(root):
    req = "A supply well pumps 250 gpm."
    ws = make_ws(root, "conversion", wel=[((1, 5, 5), -250 * 3.785411784 / 1440)],
                 script="q = -250 * 3.785411784 / 1440\n")
    res = T.trace(ws, req, answers={})
    check("conversion: 250 in the script, 1362.75 m3/d nowhere -> CONVERSION",
          flags(res).get("250 gpm") == "CONVERSION", str(flags(res)))


def case_steps(root):
    req = "Simulate 2 days with 30 steps and a multiplier of 1.2."
    res = T.trace(make_ws(root, "steps", periods=((2.0, 2000, 1.0),)), req, answers={})
    check("steps: 30 steps against NSTP 2000 is NOT FOUND", flags(res).get("30 steps") == "NOT FOUND",
          str(flags(res)))
    res = T.trace(make_ws(root, "steps_ok", periods=((2.0, 30, 1.2),)), req, answers={})
    check("steps: 30 steps x 1.2 found", not res["flags"], str(flags(res)))


def case_prescribed_steps():
    P = T.prescribed_steps
    hp = P("Timing: a 1-day steady-state stress period 1, the storm (period 2, 3 days) and a 12-day recession (period "
           "3). Use 2-hour time steps in periods 2 and 3.\n---\nWrite answer.json with exactly these keys: `q`")
    check("prescribed: '2-hour time steps in periods 2 and 3'", len(hp) == 1 and hp[0]["dt"] == (2.0, "h")
          and hp[0]["periods"] == [2, 3], str(hp))
    hs = P("Initial condition: a 1-day steady-state period with recharge; then 365 daily time steps without recharge.")
    check("prescribed: '365 daily time steps' (count and length)", len(hs) == 1 and hs[0]["count"] == 365
          and hs[0]["dt"] == (1.0, "d"), str(hs))
    mh = P("Use TVD advection and 180 time steps of 1 d.")
    check("prescribed: '180 time steps of 1 d'", len(mh) == 1 and mh[0]["count"] == 180 and mh[0]["dt"] == (1.0, "d"),
          str(mh))
    check("prescribed: '12 equal steps per year'", [(d["count"], d["per"]) for d in P(
        "Simulate 30 years (365.25 days, 12 equal steps per year).")] == [(12, "year")])
    check("prescribed: 'monthly time steps'", [d["dt"] for d in P("TVD advection; monthly time steps.")] ==
          [(1.0, "month")])
    qt = P("Run transport from 1975 through 2100 with quarterly (0.25-yr) time steps and the TVD advection scheme.")
    check("prescribed: 'quarterly (0.25-yr) time steps'", [d["dt"] for d in qt] == [(0.25, "yr")], str(qt))
    check("followed: quarterly steps of 91.3125 d (years of 365.25 d)",
          T.steps_followed(qt, [(7305.0, 80, 1.0), (38351.25, 420, 1.0)], [True, True], "DAYS")[0])
    for txt in ("Run 30 years with time steps of 10 days or less.", "time steps no longer than 5 days",
                "Use time steps fine enough for 1 mm (e.g. 30 steps with a multiplier of 1.2).",
                "time steps of about 10 days", "with 20-day (or shorter) time steps",
                "Choose the time steps so that the peak is converged."):
        check(f"not prescribed: {txt!r}", P(txt) == [], str(P(txt)))
    tr = [False, True, True]
    check("followed: 2-hour steps in periods 2 and 3 (36 and 144 steps)",
          T.steps_followed(hp, [(1.0, 1, 1.0), (3.0, 36, 1.0), (12.0, 144, 1.0)], tr, "DAYS")[0])
    check("not followed: 1-hour steps (72 and 288)",
          not T.steps_followed(hp, [(1.0, 1, 1.0), (3.0, 72, 1.0), (12.0, 288, 1.0)], tr, "DAYS")[0])
    check("followed: 2-hour steps in a model in hours",
          T.steps_followed(hp, [(24.0, 1, 1.0), (72.0, 36, 1.0), (288.0, 144, 1.0)], tr, "HOURS")[0])
    check("not followed: a multiplier of 1.1",
          not T.steps_followed(hp, [(1.0, 1, 1.0), (3.0, 36, 1.1), (12.0, 144, 1.0)], tr, "DAYS")[0])
    check("followed: 365 daily steps after a steady day (366 periods)",
          T.steps_followed(hs, [(1.0, 1, 1.0)] * 366, [False] + [True] * 365, "DAYS")[0])
    check("followed: 365 daily steps in one transient period",
          T.steps_followed(hs, [(1.0, 1, 1.0), (365.0, 365, 1.0)], [False, True], "DAYS")[0])
    check("not followed: 73 steps of 5 d", not T.steps_followed(hs, [(1.0, 1, 1.0), (365.0, 73, 1.0)], [False, True],
                                                                  "DAYS")[0])
    check("not prescribed: nothing to follow", not T.steps_followed([], [(1.0, 1, 1.0)], [True], "DAYS")[0])


def case_storativity(root):
    req = "A confined aquifer, 10 m thick, with storativity 4.0e-4."
    res = T.trace(make_ws(root, "sto_bad", sto=("", "4.0e-4")), req, answers={})
    check("storativity: S typed into STO ss is flagged", flags(res).get("4.0e-4") == "UNCONVERTED", str(flags(res)))
    res = T.trace(make_ws(root, "sto_ok", sto=("", "4.0e-5")), req, answers={})
    check("storativity: Ss = S / b found", not res["flags"], str(flags(res)))
    res = T.trace(make_ws(root, "sto_coef", sto=("  STORAGECOEFFICIENT\n", "4.0e-4")), req, answers={})
    check("storativity: S with STORAGECOEFFICIENT found", not res["flags"], str(flags(res)))


def case_seconds(root):
    req = "Hydraulic conductivity 5e-5 m/s."
    res = T.trace(make_ws(root, "seconds", k="CONSTANT 5.0e-5", time_units="seconds"), req, answers={})
    check("units: a model labelled SECONDS takes 5e-5 m/s as given", not res["flags"]
          and status(res, "5e-5 m/s") == "as given", f"{flags(res)} {status(res, '5e-5 m/s')}")


def case_trace_json(root):
    req = "Porosity 0.31 (for a later transport run)."
    ws = make_ws(root, "answers")
    (ws / ".request.md").write_text(req)
    res = T.trace(ws, req)
    check("trace.json: 0.31 flagged NOT FOUND without an answer", flags(res).get("0.31") == "NOT FOUND"
          and len(res["unanswered"]) == 1, str(flags(res)))
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = T.main([str(ws), "--strict"])
    check("trace.json: --strict exits 1 while unanswered", rc == 1 and "[FAIL] NOT FOUND" in out.getvalue(),
          out.getvalue()[-300:])
    check("trace.json: the instructions name the file and the key", "trace.json" in out.getvalue()
          and '"0.31": ""' in out.getvalue(), out.getvalue()[-300:])
    (ws / "trace.json").write_text(json.dumps({"0.31": "porosity of the later transport model, not used by flow"}))
    res = T.trace(ws, req)
    check("trace.json: an explanation clears the flag", not res["unanswered"] and len(res["answered"]) == 1)
    with contextlib.redirect_stdout(io.StringIO()) as out:
        rc = T.main([str(ws), "--strict"])
    check("trace.json: --strict exits 0 once answered", rc == 0 and "answered" in out.getvalue())
    (ws / "trace.json").write_text(json.dumps({"0.31": "ok"}))
    check("trace.json: a 2-character answer does not count", len(T.trace(ws, req)["unanswered"]) == 1)
    with contextlib.redirect_stdout(io.StringIO()) as out:
        rc = T.main([str(root / "nothing_here"), "--strict"])
    check("no request file: [SKIP], exit 0", rc == 0 and "[SKIP]" in out.getvalue())


def main() -> int:
    root = Path(tempfile.mkdtemp(prefix="test_trace_request_"))
    tests = [case_extract, case_prescribed_steps, case_unconverted_and_converted, case_per_cell_rate, case_hfb_derived, case_conversion,
             case_steps, case_storativity, case_seconds, case_trace_json]
    try:
        for t in tests:
            print(f"== {t.__name__}")
            try:
                t() if t in (case_extract, case_prescribed_steps) else t(root)
            except Exception:  # noqa: BLE001
                check(f"{t.__name__}: ran without exception", False, traceback.format_exc().strip().splitlines()[-1])
                traceback.print_exc()
    finally:
        shutil.rmtree(root, ignore_errors=True)
    nf = sum(not ok for _, ok, _ in RESULTS)
    print(f"\n{len(RESULTS)} checks, {nf} failed")
    return 1 if nf else 0


# pytest entry points (python -m pytest skills_v2/tools/test_trace_request.py)
def _with_root(fn):
    def run(tmp_path):
        RESULTS.clear()
        fn(tmp_path)
        bad = [n for n, ok, _ in RESULTS if not ok]
        assert not bad, bad
    run.__name__ = fn.__name__
    return run


def test_extract():
    RESULTS.clear()
    case_extract()
    assert all(ok for _, ok, _ in RESULTS), [n for n, ok, _ in RESULTS if not ok]


def test_prescribed_steps():
    RESULTS.clear()
    case_prescribed_steps()
    assert all(ok for _, ok, _ in RESULTS), [n for n, ok, _ in RESULTS if not ok]


for _f in (case_unconverted_and_converted, case_per_cell_rate, case_hfb_derived, case_conversion, case_steps,
           case_storativity, case_seconds, case_trace_json):
    globals()[f"test_{_f.__name__[5:]}"] = _with_root(_f)


if __name__ == "__main__":
    sys.exit(main())

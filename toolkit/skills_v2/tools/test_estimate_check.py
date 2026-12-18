"""Tests of skills_v2/tools/estimate_check.py: the solver's WS/estimate.json against WS/answer.json (synthetic files
in a temp folder; no MODFLOW run; < 1 s).

  band        within a factor 3 passes; x5 is a WARN; --band 6 passes it; a per-key band 2 flags x2.5
  sign        an estimate of the opposite sign is a WARN
  baseline    relative_to compares the changes (30 C vs 27 C over 10 C passes; 10.5 vs 12 over 10 is a WARN);
              abs_tol accepts a value near zero
  statement   a missing estimate, a missing method, no inputs, a non-number are WARN; an estimate equal to the
              model's value to 6 digits is a WARN (not independent); a string with a unit is read
  trace.json  a line "estimate:<key>" answers a WARN; --strict exits 1 on an unanswered WARN; invalid JSON is a FAIL
              (exit 1); no estimate.json is a SKIP (exit 0)

Run:  PYTHONNOUSERSITE=1 python skills_v2/tools/test_estimate_check.py      (or: python -m pytest this file)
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
import estimate_check as E  # noqa: E402

RESULTS = []
M = "Theis drawdown with T = K b"
INP = {"Q": "500 m3/d", "T": "250 m2/d"}


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(f"  {'ok  ' if ok else 'FAIL'} {name}" + (f"  ({detail})" if detail and not ok else ""), flush=True)
    return ok


def setup(ws: Path, ans: dict, est, trace=None):
    ws.mkdir(parents=True, exist_ok=True)
    (ws / "answer.json").write_text(json.dumps(ans))
    if est is None:
        (ws / "estimate.json").unlink(missing_ok=True)
    else:
        (ws / "estimate.json").write_text(est if isinstance(est, str) else json.dumps(est))
    (ws / "trace.json").unlink(missing_ok=True)
    if trace:
        (ws / "trace.json").write_text(json.dumps(trace))


def run(ws, **kw):
    with contextlib.redirect_stdout(io.StringIO()):
        return E.check(ws, **kw)


def cli(args):
    with contextlib.redirect_stdout(io.StringIO()):
        return E.main([str(a) for a in args])


def warns(res, key=None):
    return [x for x in res["items"] if x["tag"] == "WARN" and (key is None or x.get("key") == key)]


def case_all(root: Path):
    ws = root / "a"
    setup(ws, {"s_m": 0.5, "q_m3_per_d": 1200.0}, {"s_m": {"estimate": 0.3, "method": M, "inputs": INP},
                                                   "q_m3_per_d": {"estimate": 1000, "method": "Darcy flux x area",
                                                                  "inputs": {"K": 5, "A": 400}}})
    res = run(ws)
    check("band: within x3 passes", not warns(res) and res["code"] == 0, res["text"])
    setup(ws, {"s_m": 2.5}, {"s_m": {"estimate": 0.5, "method": M, "inputs": INP}})
    res = run(ws)
    check("band: x5 is a WARN", bool(warns(res, "s_m")) and "outside" in warns(res, "s_m")[0]["message"], res["text"])
    check("band: --band 6 passes x5", cli([ws, "--band", "6"]) == 0 and not warns(run(ws, band=6.0)))
    setup(ws, {"s_m": 1.25}, {"s_m": {"estimate": 0.5, "method": M, "inputs": INP, "band": 2}})
    check("band: per-key band 2 flags x2.5", bool(warns(run(ws), "s_m")))
    setup(ws, {"q_m3_per_d": -800.0}, {"q_m3_per_d": {"estimate": 900.0, "method": "Darcy flux x area", "inputs": INP}})
    w = warns(run(ws))
    check("sign: an opposite sign is a WARN", bool(w) and "opposite" in w[0]["message"], str(w)[:200])
    setup(ws, {"t_C": 30.0}, {"t_C": {"estimate": 27.0, "method": "1-D conduction", "inputs": {"k": 2}, "relative_to": 10}})
    check("baseline: relative_to 10, 30 vs 27 passes", not warns(run(ws)))
    setup(ws, {"t_C": 10.5}, {"t_C": {"estimate": 12.0, "method": "1-D conduction", "inputs": {"k": 2}, "relative_to": 10}})
    check("baseline: relative_to 10, 10.5 vs 12 is a WARN (changes 0.5 vs 2)", bool(warns(run(ws))))
    setup(ws, {"t_C": 10.5}, {"t_C": {"estimate": 12.0, "method": "1-D conduction", "inputs": {"k": 2}}})
    check("baseline: without relative_to the values themselves (10.5 vs 12) pass", not warns(run(ws)))
    setup(ws, {"c": 1e-6}, {"c": {"estimate": 0.0, "method": "plug flow: not arrived", "inputs": {"v": 1},
                                  "abs_tol": 1e-3}})
    check("baseline: abs_tol accepts a value near zero", not warns(run(ws)))
    setup(ws, {"a_m": 1.0, "b_m": 1.0, "c_m": 1.0, "d_m": 1.0, "e_m": 1.0, "f_m": 0.123456789},
          {"b_m": {"estimate": 1.0}, "c_m": {"estimate": 1.0, "method": M}, "d_m": {"estimate": "about one",
                                                                                     "method": M, "inputs": INP},
           "e_m": {"estimate": "1.2 m", "method": M, "inputs": INP},
           "f_m": {"estimate": 0.1234567891, "method": M, "inputs": INP}})
    res = run(ws)
    msg = {x["key"]: x["message"] for x in warns(res)}
    check("statement: missing estimate, no method, no inputs, non-number are WARN",
          "no estimate" in msg.get("a_m", "") and "no method" in msg.get("b_m", "") and "no inputs" in msg.get("c_m", "")
          and "not a number" in msg.get("d_m", ""), str(msg)[:400])
    check("statement: a string with a unit is read ('1.2 m')", "e_m" not in msg and res["keys"]["e_m"]["estimate"] == 1.2)
    check("statement: an estimate equal to the model's value is a WARN", "equals" in msg.get("f_m", ""))
    setup(ws, {"s_m": 2.5}, {"s_m": {"estimate": 0.5, "method": M, "inputs": INP}},
          trace={"estimate:s_m": "the aquifer is leaky; Theis ignores the leakage that the model has"})
    res = run(ws)
    check("trace.json: a line answers the WARN", not warns(res) and any(x.get("answer") for x in res["items"]))
    setup(ws, {"s_m": 2.5}, {"s_m": {"estimate": 0.5, "method": M, "inputs": INP}})
    check("strict: an unanswered WARN exits 1", cli([ws, "--strict"]) == 1 and cli([ws]) == 0)
    setup(ws, {"s_m": 2.5}, "{oops")
    check("invalid estimate.json is a FAIL (exit 1)", cli([ws]) == 1)
    setup(ws, {"s_m": 2.5}, None)
    res = run(ws)
    check("no estimate.json is a SKIP (exit 0)", res["code"] == 0 and res["items"][0]["tag"] == "SKIP")


def main() -> int:
    root = Path(tempfile.mkdtemp(prefix="test_estimate_check_"))
    try:
        print("== all")
        try:
            case_all(root)
        except Exception:  # noqa: BLE001
            check("all: ran without exception", False, traceback.format_exc().strip().splitlines()[-1])
            traceback.print_exc()
    finally:
        shutil.rmtree(root, ignore_errors=True)
    nf = sum(not ok for _, ok, _ in RESULTS)
    print(f"\n{len(RESULTS)} checks, {nf} failed")
    for n, ok, d in RESULTS:
        if not ok:
            print(f"  FAIL {n}  {d}")
    return 1 if nf else 0


def test_all(tmp_path):
    RESULTS.clear()
    case_all(tmp_path)
    bad = [f"{n}: {d}" for n, ok, d in RESULTS if not ok]
    assert not bad, bad


if __name__ == "__main__":
    sys.exit(main())

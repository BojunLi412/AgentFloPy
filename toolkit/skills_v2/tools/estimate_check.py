"""Estimate check: does the model's answer agree, within a band, with the solver's own independent rough estimate?
(the solver's half of the physics and intent check; the automatic half from the model files and output is
physics.py)

The solver's part is WS/estimate.json, written BEFORE it reads the model's value: for each answer key an
independent rough estimate, the method and its inputs:

  {"h_x750_m":  {"estimate": 31.5, "method": "Dupuit with uniform recharge between two fixed heads",
                 "inputs": {"K": "4.32 m/d", "R": "300 mm/yr", "L": "1500 m", "h1": "25 m", "h2": "18 m"}},
   "s_obs_10d_m": {"estimate": 0.41, "method": "Theis, r = 50 m, T = 250 m2/d, S = 2e-4, t = 10 d, Q = 500 m3/d",
                   "inputs": {...}, "band": 2.0},
   "temp_180d_C": {"estimate": 27.0, "method": "1-D conduction below a 70 C pit for 180 d", "inputs": {...},
                   "relative_to": 10.0}}

  estimate     a number in the key's unit (the unit at the end of the key name); "value" is accepted too (v2.6.3)
  method       how it was made (Theis or Thiem, Darcy flux x area, a mass balance, plug-flow travel time, an
               analytic plume, ...): 8 characters or more
  inputs       the numbers it used ({name: value or "value unit"}): at least one
  band         optional, per key: the factor allowed between estimate and model (default --band, 3)
  relative_to  optional: compare the changes from this baseline (a background temperature, an initial head):
               (model - b) / (estimate - b); otherwise the values themselves
  abs_tol      optional: a difference up to this is always accepted (values near zero)

The tool compares estimate and model value (WS/answer.json): ratio = model / estimate (after relative_to); outside
[1 / band, band], or of opposite sign, it is a [WARN] that the solver fixes (the model, or the estimate if its
method was wrong) or answers in WS/trace.json under "estimate:<key>" with the reason for the difference. A missing
or unusable estimate (no number, no method, no inputs) is a [WARN] too ("estimate:<key>"), and so is an estimate
equal to the model's value to 6 digits (not independent: copied after the run), unless its method states an exact
/ analytical / closed-form solution (INFO, v2.6.3). [FAIL] only when estimate.json is
not valid JSON; [SKIP] without estimate.json or answer.json. Exit 1 only on FAIL (--strict: also on an unanswered
WARN). No reference answers are used.

Usage: python skills_v2/tools/estimate_check.py WS [--band 3] [--keys K ...] [--trace FILE] [--strict] [--json OUT]
Python: import estimate_check as E; res = E.check(ws, band=3.0); print(res["text"])
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

TOOLS = Path(__file__).resolve().parent
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))
import statement_util as SU  # noqa: E402

FILE = "estimate.json"
BAND = 3.0


def _num(x):
    if isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x)):
        return float(x)
    if isinstance(x, str):
        try:
            import units as UN
            return float(UN.parse_quantity(x)[0])
        except Exception:  # noqa: BLE001
            return None
    return None


def compare(model: float, est: float, band: float, ref: float = 0.0, abs_tol: float = 0.0) -> tuple[bool, str]:
    """(inside the band, description)."""
    dm, de = model - ref, est - ref
    if abs(model - est) <= abs_tol:
        return True, f"|difference| {abs(model - est):.4g} <= abs_tol {abs_tol:g}"
    if de == 0.0 or dm == 0.0:
        ok = abs(dm - de) <= abs_tol
        return ok, f"model change {dm:.4g}, estimate change {de:.4g}" + ("" if ok else " (one of them is zero)")
    if (dm > 0) != (de > 0):
        return False, f"opposite signs: model {'change ' if ref else ''}{dm:.4g}, estimate {de:.4g}"
    r = dm / de
    ok = 1.0 / band <= r <= band
    return ok, f"model / estimate = {r:.3g}" + (f" (changes from {ref:g})" if ref else "") + \
        ("" if ok else f", outside [1/{band:g}, {band:g}]")


EXACT_WORDS = ("exact", "analytic", "closed form", "closed-form")


def check(ws, band: float = BAND, keys=None, trace=None, file=None) -> dict:
    ws = Path(ws).resolve()
    rep = SU.Report(f"estimate_check {ws}")
    res = {"items": rep.items, "keys": {}}
    pf = Path(file) if file else ws / FILE
    try:
        ans = json.loads((ws / "answer.json").read_text())
    except (OSError, json.JSONDecodeError, UnicodeDecodeError):
        ans = None
    if not isinstance(ans, dict):
        rep.add("SKIP", "no readable answer.json: nothing to compare")
        res.update(text=rep.text(), code=0)
        return res
    if not pf.exists():
        rep.add("SKIP", f"no {pf.name}: no estimates stated")
        res.update(text=rep.text(), code=0)
        return res
    try:
        est = json.loads(pf.read_text())
    except (OSError, json.JSONDecodeError, UnicodeDecodeError) as e:
        rep.add("FAIL", f"{pf.name} is not valid JSON ({e}): write it with json.dump")
        res.update(text=rep.text(), code=1)
        return res
    if not isinstance(est, dict):
        rep.add("FAIL", f"{pf.name} holds a {type(est).__name__}, not {{key: {{estimate, method, inputs}}}}")
        res.update(text=rep.text(), code=1)
        return res
    tr = trace if trace is not None else SU.read_trace(ws)[0]
    klist = list(keys) if keys else [k for k, v in ans.items() if isinstance(v, (int, float)) and not isinstance(v, bool)]
    for k in klist:
        v = ans.get(k)
        kr = {"value": v, "estimate": None, "ok": None}
        res["keys"][k] = kr
        tk = f"estimate:{k}"
        a = SU.answer_for(tr, tk)

        def flag(msg, kr=kr, tk=tk, a=a, k=k):
            kr["flag"] = msg
            if a:
                rep.add("INFO", f"{k}: answered in trace.json: {a}", key=k, answer=a)
            else:
                rep.add("WARN", f"{k}: {msg} -> fix the model (or the estimate, if its method was wrong), or answer "
                        f"in trace.json: \"{tk}\": \"<why model and estimate differ>\"", key=k, trace_key=tk)
        if not isinstance(v, (int, float)) or isinstance(v, bool):
            continue
        e = est.get(k)
        if e is None:
            flag("no estimate in estimate.json (an independent rough estimate, its method and inputs, made before "
                 "reading the model's value)")
            continue
        if not isinstance(e, dict):
            e = {"estimate": e}
        if e.get("estimate") is None and e.get("value") is not None:
            e = dict(e, estimate=e["value"])          # v2.6.3: the estimate stated under "value" is accepted
        x = _num(e.get("estimate"))
        if x is None:
            flag(f"the estimate {e.get('estimate')!r} is not a number (give it as \"estimate\": <number in the key's "
                 "unit>)")
            continue
        kr["estimate"] = x
        meth = str(e.get("method") or "").strip()
        if len(meth) < SU.MIN_ANSWER:
            flag("the estimate gives no method (Theis, Darcy flux x area, mass balance, plug flow, ...)")
            continue
        if not isinstance(e.get("inputs"), dict) or not e["inputs"]:
            flag("the estimate lists no inputs: give \"inputs\": {\"<name>\": \"<value unit>\"}, the numbers its method "
                 "used (e.g. {\"K\": \"4.32 m/d\", \"Q\": \"500 m3/d\"})")
            continue
        b = _num(e.get("band")) or band
        ref = _num(e.get("relative_to")) or 0.0
        at = _num(e.get("abs_tol")) or 0.0
        if SU.close(x, float(v), 1e-6, 0.0) and x != 0.0:
            if any(w in meth.lower() for w in EXACT_WORDS):
                # v2.6.3: an exact closed form (an analytical solution the model reproduces) can equal the model
                kr["ok"], kr["how"] = True, "equal to the model to 6 digits"
                rep.add("INFO", f"{k}: the estimate {x:.8g} equals the model's value to 6 digits (the method states "
                        "an exact / analytical / closed-form solution)", key=k)
                continue
            flag(f"the estimate {x:.8g} equals the model's value: an independent rough estimate rarely does (copied "
                 "after the run?); give the estimate made from its method and inputs")
            continue
        ok, how = compare(float(v), x, b, ref, at)
        kr["ok"], kr["how"] = ok, how
        if ok:
            rep.info(f"  {k}: model {float(v):.6g}, estimate {x:.6g} ({meth[:60]}): {how}")
        else:
            flag(f"model {float(v):.6g}, estimate {x:.6g} by {meth[:80]}: {how}")
    for k in est:
        if k not in ans:
            rep.add("INFO", f"estimate.json has {k!r}, which answer.json lacks")
    nf, nw = rep.count("FAIL"), rep.count("WARN")
    rep.info(f"estimate_check: {'FAIL' if nf else 'FLAGGED' if nw else 'OK'} ({len(klist)} keys, band x{band:g}; {nf} "
             f"FAIL, {nw} WARN, {sum(1 for x in rep.items if x.get('answer'))} answered)")
    res.update(text=rep.text(), code=rep.code())
    return res


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ws", type=Path)
    ap.add_argument("--band", type=float, default=BAND, help="allowed factor between estimate and model (default 3)")
    ap.add_argument("--keys", nargs="+")
    ap.add_argument("--file", type=Path)
    ap.add_argument("--trace", type=Path)
    ap.add_argument("--strict", action="store_true", help="an unanswered WARN counts as FAIL")
    ap.add_argument("--json", type=Path)
    a = ap.parse_args(argv)
    tr = SU.read_trace(a.ws, a.trace)[0] if a.trace else None
    try:
        res = check(a.ws, a.band, a.keys, tr, a.file)
    except Exception as e:  # noqa: BLE001
        print(f"estimate_check {a.ws}\n[SKIP] estimate_check could not finish ({type(e).__name__}: {e})")
        return 0
    print(res["text"].replace("\n[WARN] ", "\n[FAIL] ") if a.strict else res["text"])
    if a.json:
        a.json.write_text(json.dumps({k: v for k, v in res.items() if k != "text"}, indent=1, default=str))
    return 1 if res["code"] or (a.strict and any(x["tag"] == "WARN" for x in res["items"])) else 0


if __name__ == "__main__":
    sys.exit(main())

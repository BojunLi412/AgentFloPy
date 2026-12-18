"""Small helpers shared by verify.py and traps/*/run.py of this task (copied per task folder)."""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def load_tol():
    with open(os.path.join(HERE, "tol.json")) as f:
        return json.load(f)


def load_ref():
    with open(os.path.join(HERE, "answer.json")) as f:
        a = json.load(f)
    return {k: v for k, v in a.items() if k not in ("verified", "issues")}


def shift(ref, new, tol):
    out = {}
    for k, (kind, t) in tol.items():
        r, n = ref.get(k), new.get(k)
        bad = lambda v: v is None or (isinstance(v, float) and math.isnan(v))
        if bad(r) or bad(n):
            # a missing/NaN value (e.g. a threshold never reached) where the reference has a number counts as beyond
            out[k] = {"ref": r, "value": n, "shift_over_tol": None, "beyond_tol": bad(n) != bad(r)}
            continue
        d = abs(n - r) if kind == "abs" else abs(n - r) / max(abs(r), 1e-30)
        out[k] = {"ref": r, "value": n, "shift": round(d, 6), "shift_over_tol": round(d / t, 3), "beyond_tol": d > t}
    return out


def write_result(folder, name, trap_type, description, opts, ans, extra=None):
    tol = load_tol()
    ref = load_ref()
    s = shift(ref, ans, tol)
    res = {"trap": name, "trap_type": trap_type, "description": description, "options": opts,
           "answer": ans, "shifts": s, "moves_a_key_beyond_tol": any(v["beyond_tol"] for v in s.values())}
    if extra:
        res.update(extra)
    with open(os.path.join(folder, "result.json"), "w") as f:
        json.dump(res, f, indent=1, default=str)
    print(name, "beyond tol:", res["moves_a_key_beyond_tol"],
          {k: v["shift_over_tol"] for k, v in s.items()})
    return res

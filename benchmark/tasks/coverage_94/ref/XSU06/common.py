"""Shared helpers of verify.py and traps/run_traps.py."""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOL = json.loads((HERE / "tol.json").read_text())


def ref():
    return json.loads((HERE / "answer.json").read_text())


def over_tol(a):
    """Shift of every key over its tolerance. A null reference key counts as missed (1e9) when the run gives a number."""
    r = ref()
    out = {}
    for k in r:
        if r[k] is None:
            out[k] = 0.0 if a.get(k) is None else 1e9
        elif a.get(k) is None or not np.isfinite(a[k]):
            out[k] = 1e9
        else:
            out[k] = abs(a[k] - r[k]) / (TOL[k][1] * (abs(r[k]) if TOL[k][0] == "rel" else 1.0))
    return out


def clean(a):
    return {k: (v if (v is not None and np.isfinite(v)) else None) for k, v in a.items()}


def record(folder, name, ttype, what, ans, extra=None):
    shift = over_tol(ans)
    out = {"trap": what, "trap_type": ttype, "answer": clean(ans), "reference": ref(), "shift_over_tol": shift,
           "moves_a_key_beyond_tol": max(shift.values()) > 1.0}
    out.update(extra or {})
    (Path(folder) / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(name, {k: round(v, 2) for k, v in shift.items()}, "OK" if out["moves_a_key_beyond_tol"] else "** NOT A TRAP **", flush=True)


def save(key, val, outf=None):
    outf = outf or (HERE / "verify.json")
    out = json.loads(outf.read_text()) if outf.exists() else {}
    out[key] = val
    outf.write_text(json.dumps(out, indent=1))

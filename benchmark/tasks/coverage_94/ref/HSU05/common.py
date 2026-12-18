"""Shared helpers of verify.py and traps/run_traps.py (HSU05)."""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOL = json.loads((HERE / "tol.json").read_text())


def ref():
    return json.loads((HERE / "answer.json").read_text())


def over_tol(a):
    r = ref()
    out = {}
    for k in r:
        if a[k] is None or not np.isfinite(a[k]):
            out[k] = 1e9
        else:
            out[k] = abs(a[k] - r[k]) / (TOL[k][1] * (abs(r[k]) if TOL[k][0] == "rel" else 1.0))
    return out


def clean(a):
    return {k: (v if (v is not None and np.isfinite(v)) else None) for k, v in a.items()}

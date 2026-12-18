"""Small shared helpers for the TR reference models (copied into each ref/<id>/ so every folder is self-contained)."""
import json
from pathlib import Path

import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
GPM = 3.785411784e-3 * 1440.0      # m3/d per US gpm
YEAR = 365.25


def ims_gwf(sim, model):
    ims = flopy.mf6.ModflowIms(sim, filename=f"{model.name}.ims", complexity="MODERATE", inner_maximum=500,
                               outer_maximum=200, inner_dvclose=1e-8, outer_dvclose=1e-7,
                               rcloserecord=[1e-3, "STRICT"], linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims, [model.name])
    return ims


def ims_gwt(sim, model):
    ims = flopy.mf6.ModflowIms(sim, filename=f"{model.name}.ims", complexity="MODERATE", inner_maximum=1000,
                               outer_maximum=200, inner_dvclose=1e-7, outer_dvclose=1e-6,
                               preconditioner_levels=4, preconditioner_drop_tolerance=1e-5,
                               rcloserecord=[1e-3, "STRICT"], linear_acceleration="BICGSTAB")
    sim.register_ims_package(ims, [model.name])
    return ims


def run_sim(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError(f"MF6 failed in {sim.sim_path}")
    return ok


def first_crossing(times, values, thr, rising=True):
    """Linear-interpolated first time at which values crosses thr (upward if rising, downward otherwise)."""
    t = np.asarray(times, float)
    v = np.asarray(values, float)
    for i in range(1, len(t)):
        a, b = v[i - 1], v[i]
        if (rising and a < thr <= b) or ((not rising) and a > thr >= b):
            return float(t[i - 1] + (thr - a) / (b - a) * (t[i] - t[i - 1]))
    return float("nan")


def run_traps(here, run_fn, traps, tol, extract=lambda r: r):
    """Run each trap variant into here/traps/<name>/ and record shifts relative to the reference answer."""
    here = Path(here)
    ref = json.loads((here / "answer.json").read_text())
    out = {}
    for name, kw in traps.items():
        ws = here / "traps" / name
        try:
            a = extract(run_fn(ws, **kw))
        except Exception as ex:  # a trap that crashes is recorded, but traps should run to normal termination
            out[name] = {"error": repr(ex)}
            continue
        rec = {}
        for k in ref:
            v = a.get(k, float("nan"))
            kind, t = tol[k]
            shift = v - ref[k]
            rel = shift / ref[k] if ref[k] else float("nan")
            ratio = abs(rel) / t if kind == "rel" else abs(shift) / t
            rec[k] = {"value": v, "shift": shift, "rel_shift": rel, "shift_over_tol": ratio,
                      "outside_tol": bool(not np.isfinite(v) or ratio > 1.0)}
        out[name] = rec
        (ws / "trap_result.json").write_text(json.dumps(rec, indent=2))
    (here / "traps" / "summary.json").write_text(json.dumps(out, indent=2))
    return out

"""Small helpers shared by the calibration references (a copy lives in every ref/<id>/ folder)."""
from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, minimize

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
BINARY_SUFFIXES = (".hds", ".cbc", ".ucn", ".bud", ".trk", ".bin", ".grb")


def workspace(tag: str, here: Path) -> Path:
    """Model workspace: $B5_WS/<tag> if the variable is set (parallel trap runs), else <here>/ws/<tag>."""
    root = Path(os.environ.get("B5_WS", here / "ws"))
    ws = root / tag
    ws.mkdir(parents=True, exist_ok=True)
    return ws


def run_mf6(ws: Path) -> None:
    """Run MF6 in ws; raise if it does not end normally."""
    r = subprocess.run([MF6], cwd=ws, capture_output=True, text=True)
    if "Normal termination" not in r.stdout:
        raise RuntimeError(f"MF6 failed in {ws}:\n{r.stdout[-1500:]}")


def read_obs(path: Path) -> dict:
    """Read an MF6 OBS csv file into {NAME: array over time} (plus 'time')."""
    with open(path) as f:
        names = [n.strip().upper() for n in f.readline().split(",")]
    try:
        a = np.atleast_2d(np.loadtxt(path, delimiter=",", skiprows=1))
    except ValueError:                      # Fortran writes 1.0E-142 as 0.1-141: restore the missing E
        import re
        fix = lambda v: float(re.sub(r"(?<=\d)([+-]\d{3})$", r"E\1", v.strip()))
        a = np.atleast_2d(np.loadtxt(path, delimiter=",", skiprows=1, converters=fix, encoding="utf-8"))
    return {n: a[:, i] for i, n in enumerate(names)}


def clean_binaries(folder: Path) -> None:
    for p in Path(folder).rglob("*"):
        if p.is_file() and p.suffix.lower() in BINARY_SUFFIXES:
            p.unlink()


class Fitter:
    """Least squares in transformed (log10 or linear) parameters with bounds.

    resid(p) -> residual vector (already weighted), p in natural units.
    """

    def __init__(self, resid, names, lo, hi, log=None):
        self.resid, self.names = resid, list(names)
        self.lo, self.hi = np.asarray(lo, float), np.asarray(hi, float)
        self.log = np.array([True] * len(names) if log is None else log, bool)
        self.nfev = 0

    def to_t(self, p):
        p = np.asarray(p, float)
        return np.where(self.log, np.log10(np.where(self.log, p, 1.0)), p)

    def to_p(self, t):
        t = np.asarray(t, float)
        return np.where(self.log, 10.0 ** np.where(self.log, t, 0.0), t)

    def r(self, t):
        self.nfev += 1
        return self.resid(self.to_p(t))

    def phi(self, t):
        r = self.r(t)
        return float(r @ r)

    def lsq(self, p0, diff_step=1e-3, **kw):
        t0 = time.time()
        res = least_squares(self.r, self.to_t(p0), bounds=(self.to_t(self.lo), self.to_t(self.hi)), method="trf",
                            x_scale=1.0, diff_step=diff_step, xtol=1e-10, ftol=1e-12, gtol=1e-10, **kw)
        p = self.to_p(res.x)
        return {"p": dict(zip(self.names, map(float, p))), "phi": float(2 * res.cost), "nfev": int(res.nfev),
                "jac": res.jac, "x": res.x, "seconds": time.time() - t0, "status": int(res.status)}

    def nelder_mead(self, p0, **kw):
        t0 = time.time()
        tlo, thi = self.to_t(self.lo), self.to_t(self.hi)

        def f(t):
            if np.any(t < tlo) or np.any(t > thi):
                return 1e30
            return self.phi(t)

        res = minimize(f, self.to_t(p0), method="Nelder-Mead",
                       options={"xatol": 1e-5, "fatol": 1e-9, "maxiter": 800, "maxfev": 800, **kw})
        return {"p": dict(zip(self.names, map(float, self.to_p(res.x)))), "phi": float(res.fun),
                "nfev": int(res.nfev), "seconds": time.time() - t0}


def identifiability(jac: np.ndarray, phi: float, nobs: int) -> dict:
    """Linear statistics at the minimum: sd of each transformed parameter and the correlation matrix."""
    npar = jac.shape[1]
    s2 = phi / max(nobs - npar, 1)
    try:
        cov = s2 * np.linalg.inv(jac.T @ jac)
    except np.linalg.LinAlgError:          # a parameter without any influence (as in some trap runs)
        return {"singular": True}
    sd = np.sqrt(np.abs(np.diag(cov)))
    return {"sd_transformed": sd.tolist(), "corr": (cov / np.outer(sd, sd)).tolist(),
            "cond_JTJ": float(np.linalg.cond(jac.T @ jac))}

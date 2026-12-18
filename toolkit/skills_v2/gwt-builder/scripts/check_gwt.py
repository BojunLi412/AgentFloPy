"""Post-run checks for a GWF + GWT simulation. Exit code 1 if any check fails.

Usage:
  python check_gwt.py WS --gwt trans [--gwf flow] [--cmin 0 --cmax 1]
                         [--ogata X_M V_M_PER_D ALPHA_L C0 [DIFFC]] [--inlet flux|dirichlet] [--x0 X0_M]

Checks:
  1. mfsim.lst reports Normal termination
  2. GWF and GWT budget percent discrepancy <= --tol (default 1 %); SKIP when no budget table is printed
  3. concentrations stay within [cmin, cmax] (+/- 1 % overshoot allowed)
  4. optional: breakthrough at x compared with the 1D analytical solution (NRMSE <= 5 %):
     --inlet flux (default): third-type inlet, van Genuchten & Alves (1982). This is the
       right solution for CHD+SSM inflow or WEL+SSM injection at x0 = 0.
     --inlet dirichlet: Ogata-Banks C(0,t) = C0, for a CNC column (use --x0 0.5*DELR).
     The Dirichlet solution is too steep near a flux inlet (tested on the chd_aux template:
     NRMSE 5.1-12.6 % for x <= 6 m), so the inlet type must match the source.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
from scipy.special import erfc, erfcx


def percent_discrepancies(lst: Path) -> list[float]:
    """|rate PERCENT DISCREPANCY| of every model-level budget table (VOLUME / MASS / ENERGY BUDGET FOR ENTIRE MODEL).

    Package tables (MAW-1, LKT-1, ... BUDGET) are skipped, and so are steps whose total inflow is ~0
    (e.g. a flat pre-pumping period): their percent is round-off, not a model error."""
    text = lst.read_text(errors="replace")
    steps = []
    for blk in re.split(r"\n\s*(?=\S+ BUDGET FOR ENTIRE MODEL)", text):
        if blk.lstrip().split(" ", 1)[0] not in ("VOLUME", "MASS", "ENERGY"):
            continue
        tin = re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", blk)
        pdc = re.findall(r"PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)", blk)
        if tin and pdc:
            steps.append((abs(float(tin[-1])), abs(float(pdc[-1]))))
    big = max((t for t, _ in steps), default=0.0)
    # v2.6.3: each table judged against max(its inflow, 1e-3 x the run's peak inflow): a table with ~zero flow (a
    # decayed tail, the steps before a solute or heat front arrives) no longer turns round-off into tens of percent
    return [p * t / max(t, 1e-3 * big) for t, p in steps if t > 0 and abs(p) / 100.0 * t > 1e-6] or \
        ([0.0] if steps else [])


def ogata_banks(x: float, t: np.ndarray, v: float, d: float, c0: float, inlet: str = "flux") -> np.ndarray:
    """1D continuous source, semi-infinite domain. dirichlet: C(0,t)=c0 (Ogata-Banks 1961).
    flux: third-type inlet v*c0 = v*C - D dC/dx (van Genuchten & Alves 1982), i.e. CHD/WEL + SSM inflow."""
    t = np.maximum(t, 1e-12)
    s = 2.0 * np.sqrt(d * t)
    z = (x + v * t) / s
    tail = erfcx(z) * np.exp(v * x / d - z * z)          # = exp(vx/D) erfc(z), overflow-safe
    if inlet == "dirichlet":
        return 0.5 * c0 * (erfc((x - v * t) / s) + tail)
    return c0 * (0.5 * erfc((x - v * t) / s) + np.sqrt(v * v * t / (np.pi * d)) * np.exp(-((x - v * t) ** 2) / (4 * d * t))
                 - 0.5 * (1 + v * x / d + v * v * t / d) * tail)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default="flow")
    ap.add_argument("--gwt", default="trans")
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--cmin", type=float)
    ap.add_argument("--cmax", type=float)
    ap.add_argument("--ogata", nargs="+", type=float, metavar="X V ALPHA_L C0 [DIFFC]")
    ap.add_argument("--inlet", choices=["flux", "dirichlet"], default="flux",
                    help="flux: CHD/WEL+SSM inflow (default); dirichlet: CNC fixed concentration")
    ap.add_argument("--row", type=int, default=0)
    ap.add_argument("--x0", type=float, default=0.0,
                    help="source location (m): 0 for CHD+SSM inflow in column 0, 0.5*DELR for CNC in column 0")
    a = ap.parse_args()

    results: list[tuple[str, bool, str]] = []

    sim_lst = (a.ws / "mfsim.lst").read_text(errors="replace")
    if "Normal termination" not in sim_lst:
        lines = sim_lst.splitlines()
        start = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), max(len(lines) - 12, 0))
        print("[FAIL] normal termination\n" + "\n".join(lines[start:start + 12]))
        return 1
    results.append(("normal termination", True, ""))

    for name in (a.gwf, a.gwt):
        pd = percent_discrepancies(a.ws / f"{name}.lst")
        if not pd:
            results.append((f"{name} budget |%diff| <= {a.tol}", "SKIP",
                            f"no budget table in {name}.lst: set OC printrecord BUDGET"))
            continue
        results.append((f"{name} budget |%diff| <= {a.tol}", max(pd) <= a.tol, f"max={max(pd):.3g}%"))

    ucn = a.ws / f"{a.gwt}.ucn"
    import flopy

    cobj = flopy.utils.HeadFile(str(ucn), text="CONCENTRATION")
    times = np.array(cobj.get_times())
    call = cobj.get_alldata()
    active = call[call < 1e29]
    if a.cmin is not None and a.cmax is not None:
        slack = 0.01 * max(abs(a.cmax - a.cmin), 1e-12)
        ok = active.min() >= a.cmin - slack and active.max() <= a.cmax + slack
        results.append(("concentration bounds", ok, f"[{active.min():.4g}, {active.max():.4g}]"))

    if a.ogata:
        x, v, alpha_l, c0 = a.ogata[:4]
        diffc = a.ogata[4] if len(a.ogata) > 4 else 0.0
        d = alpha_l * v + diffc
        grb = flopy.mf6.utils.MfGrdFile(str(a.ws / f"{a.gwf}.dis.grb"))
        xc = np.asarray(grb.modelgrid.xcellcenters)[a.row]
        # x is the distance from the source location x0.
        j = int(np.argmin(np.abs(xc - a.x0 - x)))
        sim_bt = call[:, 0, a.row, j]
        ana_bt = ogata_banks(xc[j] - a.x0, times, v, d, c0, a.inlet)
        nrmse = float(np.sqrt(np.mean((sim_bt - ana_bt) ** 2)) / max(c0, 1e-12))
        results.append((f"{a.inlet}-inlet analytical at x-x0={xc[j] - a.x0:.2f} m", nrmse <= 0.05, f"NRMSE={nrmse:.3%}"))

    for name, ok, info in results:
        print(f"[{ok if ok in ('SKIP', 'INFO') else 'PASS' if ok else 'FAIL'}] {name} {info}")
    return 0 if all(ok for _, ok, _ in results) else 1         # "SKIP" / "INFO" are truthy: never a failure


if __name__ == "__main__":
    sys.exit(main())

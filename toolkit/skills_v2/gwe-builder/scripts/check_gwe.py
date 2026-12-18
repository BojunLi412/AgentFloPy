"""Post-run checks for a GWF + GWE simulation. Exit code 1 if any check fails.

Usage:
  python check_gwe.py WS [--gwf flow] [--gwe heat] [--tmin 10 --tmax 25]
                         [--erfc X_M T0 T1]            # no-flow conduction from a CTP step
                         [--ogata X_M T0 T1] [--inlet dirichlet|flux]  # 1D advection-conduction, R
                         [--block X1 X2 T0 T1]         # initial warm/cold zone [X1, X2] advected downstream
                         [--mix X_M] [--aux TEMPERATURE] # T at X == inflow-weighted mean of aux temperatures
                         [--esl RATE_E_PER_T T0]       # closed no-flow box with an ESL source
                         [--x0 X0_M] [--row 0]

Thermal properties (porosity, rho/c of water and solid, KTW, KTS, alpha_L) are read from
the written <gwe>.est / <gwe>.cnd files (CONSTANT or INTERNAL arrays; first value used).

Checks:
  1. mfsim.lst reports Normal termination (else prints the ERROR REPORT and exits)
  2. GWF and GWE budget percent discrepancy <= --tol (default 1 %)
  3. unit sanity: with DAYS, KTW/KTS must be J/d/m/C (W/m/C * 86400), KTS present,
     heat_capacity_solid in J/kg/C (not kJ)
  4. temperatures stay within [tmin, tmax] (+/- 1 % overshoot allowed)
  5. optional analytical comparisons (NRMSE <= 5 %, ESL energy within 2 %):
       erfc:  T = T0 + (T1-T0) erfc(x / (2 sqrt(kappa t))),  kappa = k_bulk / (rho c)_bulk
       ogata: Ogata-Banks with v/R and D_h/R,  v = qx/n (from the .cbc); --inlet dirichlet
              (fixed T, use for CTP) or flux (third-type, van Genuchten-Alves; use for CHD+SSM)
              R = 1 + (1-n) rho_s c_s / (n rho_w c_w),  D_h = alpha_L v + k_bulk / (n rho_w c_w)
       block: T0 + (T1-T0)/2 [erf((x-X1-v't)/(2 sqrt(D't))) - erf((x-X2-v't)/(2 sqrt(D't)))],
              v' = v/R, D' = D_h/R; NRMSE over plume cells (|ana-T0| > 5 % of change) at every
              saved time, plus final peak height (<= 10 % of analytical rise) and position
       mix:   T(X, t_end) == sum(Q_in T_aux) / sum(Q_in) over all inflow boundaries in the
              GWF .cbc (their saved aux TEMPERATURE); needs steady flow and a front that has
              passed X (pick X with (X - x_source) R / v <= ~t_end / 2; a still-changing T(X) is
              reported). A boundary left out of SSM makes this FAIL (it entered at 0 C instead).
       esl:   sum V (rho c)_bulk (T - T0) == RATE * t over active cells (layer thickness from
              top/botm), plus a check that no water enters the GWF model (closed box)
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
from scipy.special import erf, erfc, erfcx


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


def read_values(path: Path) -> dict[str, float]:
    """Keyword -> first value, for OPTIONS scalars and CONSTANT/INTERNAL griddata arrays."""
    vals: dict[str, float] = {}
    lines = [l.split("#")[0].strip() for l in path.read_text().splitlines()]
    for i, l in enumerate(lines):
        tok = l.split()
        if len(tok) == 2 and tok[1].upper() == "LAYERED":
            tok = tok[:1]  # first layer's value is used
        if len(tok) == 2 and re.match(r"^[A-Za-z_]+$", tok[0]):
            try:
                vals[tok[0].lower()] = float(tok[1])
            except ValueError:
                pass
        elif len(tok) == 1 and i + 1 < len(lines):
            nxt = lines[i + 1].split()
            if nxt and nxt[0].upper() == "CONSTANT":
                vals[tok[0].lower()] = float(nxt[1])
            elif nxt and nxt[0].upper() == "INTERNAL" and i + 2 < len(lines):
                vals[tok[0].lower()] = float(lines[i + 2].split()[0])
    return vals


def ogata_banks(x: float, t: np.ndarray, v: float, d: float, inlet: str = "dirichlet") -> np.ndarray:
    """1D semi-infinite column, relative T. dirichlet: T fixed at x=0 (Ogata-Banks 1961).
    flux: third-type inlet v*T_in = v*T - D dT/dx (van Genuchten & Alves 1982), i.e. CHD+SSM inflow."""
    t = np.maximum(t, 1e-12)
    s = 2.0 * np.sqrt(d * t)
    z = (x + v * t) / s
    tail = erfcx(z) * np.exp(v * x / d - z * z)          # = exp(vx/D) erfc(z), overflow-safe
    if inlet == "dirichlet":
        return 0.5 * (erfc((x - v * t) / s) + tail)
    return (0.5 * erfc((x - v * t) / s) + np.sqrt(v * v * t / (np.pi * d)) * np.exp(-((x - v * t) ** 2) / (4 * d * t))
            - 0.5 * (1 + v * x / d + v * v * t / d) * tail)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default="flow")
    ap.add_argument("--gwe", default="heat")
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--tmin", type=float)
    ap.add_argument("--tmax", type=float)
    ap.add_argument("--erfc", nargs=3, type=float, metavar=("X", "T0", "T1"))
    ap.add_argument("--ogata", nargs=3, type=float, metavar=("X", "T0", "T1"))
    ap.add_argument("--block", nargs=4, type=float, metavar=("X1", "X2", "T0", "T1"))
    ap.add_argument("--mix", type=float, metavar="X")
    ap.add_argument("--aux", default="TEMPERATURE", help="aux variable name used in the flow packages")
    ap.add_argument("--esl", nargs=2, type=float, metavar=("RATE", "T0"))
    ap.add_argument("--inlet", choices=["dirichlet", "flux"], default="dirichlet",
                    help="--ogata inlet: dirichlet for CTP, flux (third-type) for CHD/WEL+SSM inflow")
    ap.add_argument("--x0", type=float, default=0.0,
                    help="source location (m): 0 for CHD+SSM inflow, 0.5*DELR for CTP in column 0")
    ap.add_argument("--row", type=int, default=0)
    a = ap.parse_args()
    res: list[tuple[str, bool, str]] = []

    sim_lst = (a.ws / "mfsim.lst").read_text(errors="replace")
    if "Normal termination" not in sim_lst:
        lines = sim_lst.splitlines()
        start = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), max(len(lines) - 12, 0))
        print("[FAIL] normal termination\n" + "\n".join(lines[start:start + 12]))
        return 1
    res.append(("normal termination", True, ""))

    for name in (a.gwf, a.gwe):
        pd = percent_discrepancies(a.ws / f"{name}.lst")
        worst = max(pd) if pd else float("nan")
        if not pd and name == a.gwf:
            # a closed, static flow model (no boundary or storage package) prints no GWF budget table
            res.append((f"{name} budget (none printed: closed static flow model)", True, ""))
            continue
        res.append((f"{name} budget |%diff| <= {a.tol}", bool(pd) and worst <= a.tol,
                    f"max={worst:.3g}%" if pd else "no PERCENT DISCREPANCY: add printrecord BUDGET"))

    try:
        est = read_values(a.ws / f"{a.gwe}.est")
        est["porosity"], est["density_solid"], est["heat_capacity_solid"]
    except KeyError as e:
        print(f"[FAIL] could not read {e} from {a.gwe}.est (EST needs POROSITY, DENSITY_SOLID, HEAT_CAPACITY_SOLID)")
        return 1
    cnd = read_values(a.ws / f"{a.gwe}.cnd")
    n, rs, cs = est["porosity"], est["density_solid"], est["heat_capacity_solid"]
    rw, cw = est.get("density_water", 1000.0), est.get("heat_capacity_water", 4184.0)
    ktw, kts, alh = cnd.get("ktw", 0.0), cnd.get("kts", 0.0), cnd.get("alh", 0.0)
    tdis = next(a.ws.glob("*.tdis")).read_text().lower()
    days = re.search(r"time_units\s+days", tdis) is not None
    ok_u = (not days or min(ktw, kts) > 100.0) and kts > 0 and cs > 10.0
    res.append(("units: KTW/KTS in J/d/m/C, KTS set, c_s in J/kg/C", ok_u,
                f"ktw={ktw:.4g} kts={kts:.4g} c_s={cs:.4g} (DAYS: 0.58 W/m/C -> 5.0e4)"))
    rcb = n * rw * cw + (1 - n) * rs * cs            # bulk volumetric heat capacity
    kb = n * ktw + (1 - n) * kts                     # bulk thermal conductivity
    R = 1.0 + (1 - n) * rs * cs / (n * rw * cw)

    import flopy

    tobj = flopy.utils.HeadFile(str(a.ws / f"{a.gwe}.ucn"), text="TEMPERATURE")
    times = np.array(tobj.get_times())
    tall = tobj.get_alldata()
    act = tall[np.abs(tall) < 1e29]
    if a.tmin is not None and a.tmax is not None:
        slack = 0.01 * max(abs(a.tmax - a.tmin), 1e-12)
        ok = act.min() >= a.tmin - slack and act.max() <= a.tmax + slack
        res.append(("temperature bounds", ok, f"[{act.min():.4g}, {act.max():.4g}]"))

    grb = flopy.mf6.utils.MfGrdFile(str(a.ws / f"{a.gwf}.dis.grb"))
    mg = grb.modelgrid
    xc = np.asarray(mg.xcellcenters)[a.row]
    if a.erfc:
        x, t0, t1 = a.erfc
        j = int(np.argmin(np.abs(xc - a.x0 - x)))
        kap = kb / rcb
        ana = t0 + (t1 - t0) * erfc((xc[j] - a.x0) / (2 * np.sqrt(kap * np.maximum(times, 1e-12))))
        nr = float(np.sqrt(np.mean((tall[:, 0, a.row, j] - ana) ** 2)) / abs(t1 - t0))
        res.append((f"conduction erfc at x-x0={xc[j] - a.x0:.2f} m (kappa={kap:.3g})", nr <= 0.05, f"NRMSE={nr:.3%}"))
    cbc = flopy.utils.CellBudgetFile(str(a.ws / f"{a.gwf}.cbc")) if (a.ogata or a.block or a.mix is not None) else None

    def seepage(j: int) -> tuple[float, float]:
        qx = cbc.get_data(text="DATA-SPDIS")[-1]["qx"].reshape(mg.shape)[0, a.row, j]
        v = abs(qx) / n
        return v, alh * v + kb / (n * rw * cw)

    if a.ogata:
        x, t0, t1 = a.ogata
        j = int(np.argmin(np.abs(xc - a.x0 - x)))
        v, dh = seepage(j)
        ana = t0 + (t1 - t0) * ogata_banks(xc[j] - a.x0, times, v / R, dh / R, a.inlet)
        nr = float(np.sqrt(np.mean((tall[:, 0, a.row, j] - ana) ** 2)) / abs(t1 - t0))
        res.append((f"Ogata-Banks ({a.inlet} inlet) at x-x0={xc[j] - a.x0:.2f} m (v={v:.3g}, R={R:.3g}, Dh={dh:.3g})",
                    nr <= 0.05, f"NRMSE={nr:.3%}"))
    if a.block:
        x1, x2, t0, t1 = a.block
        v, dh = seepage(len(xc) // 2)
        tt = np.maximum(times, 1e-12)[:, None]
        s2 = 2 * np.sqrt(dh / R * tt)
        ana = t0 + 0.5 * (t1 - t0) * (erf((xc[None, :] - x1 - v / R * tt) / s2) - erf((xc[None, :] - x2 - v / R * tt) / s2))
        sim_b = tall[:, 0, a.row, :]
        # Score only the plume (|ana - T0| > 5 % of the change); ambient cells would dilute the error.
        plume = np.abs(ana - t0) > 0.05 * abs(t1 - t0)
        nr = float(np.sqrt(np.mean((sim_b[plume] - ana[plume]) ** 2)) / abs(t1 - t0))
        sgn = 1.0 if t1 > t0 else -1.0
        pk_s, pk_a = float((sgn * sim_b[-1]).max() * sgn), float((sgn * ana[-1]).max() * sgn)
        pk_err = abs(pk_s - pk_a) / abs(pk_a - t0)            # relative to the analytical peak rise
        dx_pk = abs(xc[np.argmax(sgn * sim_b[-1])] - xc[np.argmax(sgn * ana[-1])])
        res.append((f"moving block, plume cells (v/R={v / R:.3g} m/d, Dh/R={dh / R:.3g} m2/d)", nr <= 0.05,
                    f"NRMSE={nr:.3%}"))
        res.append(("moving block, final peak height <= 10 % of peak rise, position <= 2 cells",
                    pk_err <= 0.10 and dx_pk <= 2 * float(np.max(mg.delr)),
                    f"sim={pk_s:.3f} ana={pk_a:.3f} err={pk_err:.1%} shift={dx_pk:.2f} m"))
    if a.mix is not None:
        qin = qt = 0.0
        for rec in cbc.get_unique_record_names():
            name = rec.decode().strip()
            if name in ("FLOW-JA-FACE", "DATA-SPDIS", "DATA-SAT"):
                continue
            d = cbc.get_data(text=name)[-1]
            if a.aux not in (d.dtype.names or ()):
                print(f"  note: {name} has no aux {a.aux} in the .cbc; its inflow is not in the mix")
                continue
            m_in = d["q"] > 0
            qin += float(d["q"][m_in].sum())
            qt += float((d["q"][m_in] * d[a.aux][m_in]).sum())
        tmix = qt / qin
        j = int(np.argmin(np.abs(xc - a.mix)))
        tsim = float(tall[-1, 0, a.row, j])
        span = max(abs(tmix - float(tall[0].min())), abs(tmix - float(tall[0].max())), 1e-12)
        ok = abs(tsim - tmix) <= 0.02 * span
        # Front-arrival diagnostic: T(X) must have stopped changing over the last 10 % of the run.
        i90 = int(np.searchsorted(times, 0.9 * times[-1]))
        drift = abs(tsim - float(tall[i90, 0, a.row, j]))
        hint = "" if ok or drift <= 0.01 * span else \
            f"  T(X) still changing ({drift:.3f} C over the last 10 %): front not arrived, pick X closer to the source"
        res.append((f"flux-weighted mix at x={xc[j]:.2f} m", ok, f"sim={tsim:.3f} mix={tmix:.3f} (Q_in={qin:.4g}){hint}"))
    if a.esl:
        rate, t0 = a.esl
        # Layer thickness = elevation of the cell above minus its bottom (assumes saturated cells, DIS grid).
        elev = np.concatenate([np.asarray(mg.top)[None], np.asarray(mg.botm)], axis=0)
        thick = elev[:-1] - elev[1:]
        vol = np.asarray(mg.delc)[None, :, None] * np.asarray(mg.delr)[None, None, :] * thick
        idom = np.ones(thick.shape, int) if mg.idomain is None else np.asarray(mg.idomain).reshape(thick.shape)
        active = (idom > 0) & (np.abs(tall[-1]) < 1e29)
        stored = float(np.sum((vol * rcb * (tall[-1] - t0))[active]))
        err = abs(stored - rate * times[-1]) / abs(rate * times[-1])
        # The balance only holds for a closed box: no water may enter through any GWF boundary.
        fcbc = flopy.utils.CellBudgetFile(str(a.ws / f"{a.gwf}.cbc"))
        q_in = 0.0
        for r in fcbc.get_unique_record_names():
            name = r.decode().strip()
            if name in ("FLOW-JA-FACE", "DATA-SPDIS", "DATA-SAT") or name.startswith("STO"):
                continue                      # internal flows / storage arrays are not boundary inflow
            d = fcbc.get_data(text=name)[-1]
            if getattr(d, "dtype", None) is not None and d.dtype.names and "q" in d.dtype.names:
                q_in += float(np.clip(d["q"], 0, None).sum())
        res.append(("ESL box closed (GWF boundary inflow ~ 0)", q_in <= 1e-6, f"Q_in={q_in:.3g} m3/T"))
        res.append(("ESL energy stored == rate * t", err <= 0.02, f"stored={stored:.4g} input={rate * times[-1]:.4g} err={err:.2%}"))

    for name, ok, info in res:
        print(f"[{'PASS' if ok else 'FAIL'}] {name} {info}")
    return 0 if all(ok for _, ok, _ in res) else 1


if __name__ == "__main__":
    sys.exit(main())

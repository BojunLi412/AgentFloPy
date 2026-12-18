"""Post-run checks for a MODFLOW 6 GWF model. Exit code 1 if any check FAILs ([WARN] / [INFO] / [SKIP] do not).

Usage:
  python check_gwf.py WS [--gwf gwf] [--tol 1] [--hmin H --hmax H] [--allow-dry]
                         [--expect steady|transient] [--time-units DAYS|SECONDS|...]
                         [--profile linear  --hl HL --hr HR [--rch R --k K --b B]]
                         [--profile dupuit  --hl HL --hr HR [--rch R --k K] [--base Z]]
                         [--ghb BHEAD COND HR K B]
                         [--thiem Q T R1 R2 [R3 ...]]
                         [--theis Q T S H0 R1 [R2 ...] [--tmin T]]

Checks:
  1. mfsim.lst reports Normal termination (prints the ERROR REPORT block if not);
     TDIS time unit and DIS length unit: [INFO] (labels only: any consistent unit set is valid);
     with --time-units U: FAIL if TDIS is not U (the unit your K, Q, RCH were converted to, P4)
  2. worst budget PERCENT DISCREPANCY <= --tol, model-level VOLUME BUDGET tables only; steps
     whose total flow is ~0 are skipped (a step printed with exactly 0.00 % counts as checked);
     [SKIP] when the .lst has no budget table (OC printrecord BUDGET)
  3. heads within [hmin, hmax] (last step); over ALL saved times:
     - dry cells: HDRY (|h| >= 1e29) cells, and with Newton the convertible cells whose head is
       below their bottom (MF6 keeps a head there instead of HDRY). A dry cell ABOVE a wet cell of
       its column is the unsaturated zone above the water table: [INFO]. A dry cell with no wet
       cell below it (the whole column, or the bottom of it, is dry) FAILs unless --allow-dry.
     - confined cells (ICELLTYPE 0) with a head below their bottom: MF6 keeps their full
       transmissivity. [WARN] if the cell started above its bottom (the layer dewaters: should it be
       convertible?), [INFO] if it already started at/below it (heads on an arbitrary datum).
  4. steady/transient as intended, judged from the budget: any nonzero STO-SS/STO-SY
     term, or CSUB storage term (CSUB-CGELASTIC/-ELASTIC/-INELASTIC/-WATERCOMP: with CSUB the
     skeletal storage is booked there, STO ss = 0), = transient. Heuristic: a transient run whose storage is truly zero (ss=0 and
     no convertible cells, or no head change) is reported as steady.
  5. analytical comparisons (all heads in m, x measured between the two
     boundary cell centres of row 0, wells at the model's WEL cell):
     linear/dupuit/ghb profile: max |error| <= 1 % of the head range
     thiem: h(r_i) - h(r_1) vs |Q|/(2 pi T) ln(r_i/r_1), max rel. error <= 5 %
            (if the WEL is off in period 1, drawdowns vs that pre-pumping head are used,
            so a regional gradient cancels)
     theis: s(r, t) for t >= tmin, NRMSE (vs max s) <= 2 %; t counts from the first
            period with pumping, and s is taken against the head at that time; and the --theis T and S
            against the model's own sum K*b and sum SS*b at the well (FAIL > 10 % apart, naming the cause:
            "storage: is SS = S/b?" when the model S is b times the --theis S, gwf P17)
     The WEL cell is the first entry of the first stress period with q != 0.
       (verified template: 0.28 %; T off by 10 % gives 4.97 %)
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import flopy
import numpy as np
from scipy.special import exp1

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from mf6_units import length_units, time_units  # noqa: E402


def lst_numbers(text: str, label: str) -> list[float]:
    return [float(x) for x in re.findall(label + r"\s*=\s*([-+0-9.Ee]+)", text)]


def model_budgets(lst: str):
    """(rate TOTAL IN, rate PERCENT DISCREPANCY) for every model-level budget table.

    Package tables (e.g. 'MAW-1 BUDGET FOR ENTIRE MODEL') are skipped: their percent is not a model error."""
    out = []
    for blk in re.split(r"\n\s*(?=\S+ BUDGET FOR ENTIRE MODEL)", lst):
        if not blk.lstrip().startswith("VOLUME BUDGET FOR ENTIRE MODEL"):
            continue
        tin = re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", blk)
        pdc = re.findall(r"PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)", blk)
        if tin and pdc:
            out.append((abs(float(tin[-1])), float(pdc[-1])))      # last number on each line = rates for the step
    return out


def row_cells(ws: Path, gwf: str, h: np.ndarray, row: int):
    grb = flopy.mf6.utils.MfGrdFile(str(ws / f"{gwf}.dis.grb"))
    xc = np.asarray(grb.modelgrid.xcellcenters)[row]
    return xc, h[0, row, :]


def well_cell(ws: Path, gwf: str):
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), load_only=["dis", "wel"], verbosity_level=0)
    m = sim.get_model(gwf)
    allspd = m.get_package("wel").stress_period_data.get_data()
    for kper in sorted(allspd):
        spd = allspd[kper]
        if spd is not None and len(spd) and np.any(np.asarray(spd["q"]) != 0):
            return tuple(int(v) for v in spd["cellid"][0]), m.modelgrid, int(kper)
    raise SystemExit("no WEL entry with q != 0 in any stress period")


def pumping_start(ws: Path, kper0: int) -> float:
    """Simulation time at the start of stress period kper0."""
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), load_only=["tdis"], verbosity_level=0)
    per = sim.tdis.perioddata.get_data()
    return float(sum(p[0] for p in per[:kper0]))


def radial_heads(h2d, grid, cell, radii):
    """Heads at cell centres along the well row (positive x), matched to radii."""
    _, i, j = cell
    xc = np.asarray(grid.xcellcenters)[i]
    dist = xc - xc[j]
    out = []
    for r in radii:
        jj = int(np.argmin(np.abs(dist - r)))
        out.append((float(dist[jj]), h2d[..., i, jj]))
    return out


def head_file(ws: Path, gwf: str) -> Path | None:
    """The head file the model's OC writes (HEAD FILEOUT name; default <gwf>.hds), or None if missing/empty."""
    names = [f"{gwf}.hds"]
    nam = next((p for p in (ws / f"{gwf}.nam", ws / f"{gwf.lower()}.nam") if p.exists()), None)
    if nam is not None:
        m = re.search(r"^\s*OC6\s+(\S+)", nam.read_text(errors="replace"), re.I | re.M)
        oc = ws / m.group(1).strip("'\"") if m else None
        if oc is not None and oc.exists():
            mm = re.search(r"^\s*HEAD\s+FILEOUT\s+(\S+)", oc.read_text(errors="replace"), re.I | re.M)
            if mm:
                names.insert(0, mm.group(1).strip("'\""))
    for n in names:
        f = ws / n
        if f.exists() and f.stat().st_size > 0:
            return f
    return None


def model_t_s(ws: Path, gwf: str, cell):
    """(T, S, b, SS, convertible) of the well's column from the model input: T = sum K*b, S = sum SS*b (or the
    SS values themselves with STORAGECOEFFICIENT); b the layer thicknesses. None if it cannot be read."""
    try:
        sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), load_only=["dis", "npf", "sto"], verbosity_level=0)
        m = sim.get_model(gwf)
        dis, npf, sto = m.get_package("dis"), m.get_package("npf"), m.get_package("sto")
        if sto is None:
            return None
        top = np.asarray(dis.top.array, float)
        botm = np.asarray(dis.botm.array, float)
        nl = botm.shape[0]
        _, i, j = cell
        tops = np.concatenate([top[None], botm[:-1]])[:, i, j]
        b = tops - botm[:, i, j]
        k = np.asarray(npf.k.array, float).reshape(botm.shape)[:, i, j]
        ss = np.asarray(sto.ss.array, float).reshape(botm.shape)[:, i, j]
        sc = bool(sto.storagecoefficient.get_data())
        ict = np.asarray(npf.icelltype.array).reshape(botm.shape)[:, i, j]
        icv = np.asarray(sto.iconvert.array).reshape(botm.shape)[:, i, j]
        S = float(ss.sum()) if sc else float((ss * b).sum())
        return float((k * b).sum()), S, b, ss, bool(np.any(ict != 0) or np.any(icv != 0)), sc, nl
    except Exception:                                       # noqa: BLE001  (the Theis comparison still runs)
        return None


def newton_on(ws: Path, gwf: str) -> bool:
    """NEWTON in the OPTIONS block of the GWF name file."""
    nam = next((p for p in (ws / f"{gwf}.nam", ws / f"{gwf.lower()}.nam") if p.exists()), None)
    if nam is None:
        m = re.search(rf"^\s*GWF6\s+(\S+)\s+{re.escape(gwf)}\s*$", (ws / "mfsim.nam").read_text(errors="replace"),
                      re.I | re.M)
        nam = ws / m.group(1).strip("'\"") if m else None
    if nam is None or not nam.exists():
        return False
    txt = nam.read_text(errors="replace")
    opt = re.search(r"BEGIN\s+OPTIONS(.*?)END\s+OPTIONS", txt, re.I | re.S)
    return bool(opt and re.search(r"^\s*NEWTON\b", opt.group(1), re.I | re.M))


def initial_heads(ws: Path, gwf: str, shape):
    """IC strt as an array of the head-file shape, or None if it cannot be read."""
    try:
        sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), load_only=["ic", "dis"], verbosity_level=0)
        return np.asarray(sim.get_model(gwf).get_package("ic").strt.array, float).reshape(shape)
    except Exception:                                       # noqa: BLE001  (a missing IC is not this check's job)
        return None


def dry_checks(a, hall, grb, active):
    """Dry cells (HDRY, or with Newton a convertible cell below its bottom) and confined cells below their bottom.

    A dry cell with a wet cell below it in its column lies above the water table (unsaturated zone): INFO. A dry
    cell with no wet cell below it means the bottom of the column (or all of it) has dried: FAIL unless
    --allow-dry. Confined cells (ICELLTYPE 0) keep their transmissivity below the bottom: WARN if they started
    above it, INFO if heads are on a datum below the layer from the start."""
    out = []
    shp = hall.shape[1:]
    botm = np.asarray(grb.modelgrid.botm).reshape(shp)
    ict = grb._datadict.get("ICELLTYPE")
    ict = np.asarray(ict).reshape(shp) if ict is not None else np.ones(shp, int)
    newton = newton_on(a.ws, a.gwf)
    act = active[None]
    hdry = (np.abs(hall) >= 1e29) & act
    below = (~hdry) & act & (hall < botm[None] - 1e-9)
    conv = ict != 0
    dry = hdry | (below & conv[None]) if newton else hdry
    wet = act & ~dry
    if hall.ndim == 4:                                      # (t, lay, row, col): is there a wet cell further down?
        wet_below = np.flip(np.logical_or.accumulate(np.flip(wet, axis=1), axis=1), axis=1)
        wet_below = np.concatenate([wet_below[:, 1:], np.zeros_like(wet_below[:, :1])], axis=1)
    else:
        wet_below = np.zeros_like(wet)
    above_wt = dry & wet_below
    bad = dry & ~wet_below
    n_above, n_bad = int(above_wt.any(axis=0).sum()), int(bad.any(axis=0).sum())
    n_end = int(bad[-1].sum())
    what = "HDRY" + (" or Newton head below the bottom of a convertible cell" if newton else "")
    out.append(("no dry cells below the water table (all times)", n_bad == 0 or a.allow_dry,
                f"{n_bad} active cells dry ({what}) with no wet cell below them at some time, {n_end} at the end"
                + ("  (--allow-dry)" if n_bad and a.allow_dry else "")
                + (f" ({int((~active).sum())} inactive cells ignored)" if (~active).any() else "")))
    if n_above:
        out.append(("dry cells above the water table", "INFO",
                    f"{n_above} cells ({what}) lie above a wet cell of their column at some time: the water table is "
                    "in a lower layer there" + (" (Newton keeps a head below their bottom)" if newton else "")))
    # confined cells below their bottom; without Newton also convertible ones (MF6 would normally write HDRY)
    cbel = below & ~conv[None] if newton else below
    n_cb = int(cbel.any(axis=0).sum())
    if n_cb:
        strt = initial_heads(a.ws, a.gwf, shp)
        start_above = (strt > botm + 1e-9) if strt is not None else np.ones(shp, bool)
        n_dewater = int((cbel.any(axis=0) & start_above).sum())
        if n_dewater:
            out.append(("confined cells stay above their bottom (all times)", "WARN",
                        f"{n_dewater} confined cells (ICELLTYPE 0) started above their bottom and fell below it: MF6 "
                        "keeps their full transmissivity (the layer dewaters); intended (problem says confined), or "
                        "should the layer be convertible (ICELLTYPE 1, P1)?"))
        else:
            out.append(("confined cells below their bottom", "INFO",
                        f"{n_cb} confined cells (ICELLTYPE 0) have heads below their bottom, as their initial heads: "
                        "heads on an arbitrary datum (only drawdowns matter in a confined model)"))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default="gwf")
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--hmin", type=float)
    ap.add_argument("--hmax", type=float)
    ap.add_argument("--allow-dry", action="store_true")
    ap.add_argument("--expect", choices=["steady", "transient"])
    ap.add_argument("--time-units", default=None,
                    help="unit the inputs (K, Q, RCH) were converted to; compared with TDIS (default: report only)")
    ap.add_argument("--profile", choices=["linear", "dupuit"])
    ap.add_argument("--hl", type=float)
    ap.add_argument("--hr", type=float)
    ap.add_argument("--rch", type=float, default=0.0)
    ap.add_argument("--k", type=float)
    ap.add_argument("--b", type=float, help="confined thickness (linear profile with recharge)")
    ap.add_argument("--base", type=float, default=0.0, help="aquifer base elevation (dupuit)")
    ap.add_argument("--ghb", nargs=5, type=float, metavar=("BHEAD", "COND", "HR", "K", "B"))
    ap.add_argument("--thiem", nargs="+", type=float, metavar="Q T R1 R2")
    ap.add_argument("--theis", nargs="+", type=float, metavar="Q T S H0 R1")
    ap.add_argument("--tmin", type=float, default=0.0)
    ap.add_argument("--row", type=int, default=0)
    a = ap.parse_args()
    if a.profile and (a.hl is None or a.hr is None):
        ap.error("--profile needs --hl and --hr")
    if a.profile == "linear" and a.rch and (a.k is None or a.b is None):
        ap.error("--profile linear with --rch needs --k and --b")
    if a.profile == "dupuit" and a.rch and a.k is None:
        ap.error("--profile dupuit with --rch needs --k")
    res: list[tuple[str, bool, str]] = []

    sim_lst = (a.ws / "mfsim.lst").read_text(errors="replace")
    if "Normal termination" not in sim_lst:
        lines = sim_lst.splitlines()
        s = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), max(len(lines) - 15, 0))
        print("[FAIL] normal termination\n" + "\n".join(lines[s:s + 15]))
        return 1
    res.append(("normal termination", True, ""))
    tu, lu = time_units(a.ws), length_units(a.ws, a.gwf)
    if a.time_units:
        want = a.time_units.upper() + ("" if a.time_units.upper().endswith("S") else "S")
        res.append((f"TDIS time_units == {want}", tu == want, f"TDIS says {tu} (a label only: MF6 converts nothing)"))
    else:
        res.append(("model units", "INFO", f"TDIS {tu}, DIS {lu}: labels only, MF6 converts nothing; every input must "
                    "use this one unit set (pass --time-units U to check the unit you converted to, P4)"))

    lst = (a.ws / f"{a.gwf}.lst").read_text(errors="replace")
    steps = model_budgets(lst)
    if steps:
        big = max(t for t, _ in steps)
        # a no-flow step (e.g. flat pre-pumping period) has a meaningless %; a step printed 0.00 % is checked
        live = [(t, p) for t, p in steps if t > 1e-6 * max(big, 1e-30) and (p == 0.0 or abs(p) / 100.0 * t > 1e-6)]
        worst = max(abs(p) for _, p in live) if live else 0.0
        res.append((f"budget |%diff| <= {a.tol}", worst <= a.tol,
                    f"max={worst:.3g}% over {len(live)} steps (model-level tables; "
                    f"{len(steps) - len(live)} steps with ~zero flow skipped)"))
    else:
        res.append((f"budget |%diff| <= {a.tol}", "SKIP", f"no VOLUME BUDGET table in {a.gwf}.lst: not checked "
                    "(add OC printrecord BUDGET ALL to check it)"))

    hfile = head_file(a.ws, a.gwf)
    if hfile is None:
        # no head output (OC saves no HEAD): report what was checked, SKIP the head checks instead of crashing
        res.append(("heads", "SKIP", f"no head file for {a.gwf} (OC head_filerecord + SAVE HEAD): dry-cell, bound, "
                    "profile, Thiem and Theis checks not made"))
        for name, ok, info in res:
            tag = ok if isinstance(ok, str) else ("PASS" if ok else "FAIL")
            print(f"[{tag}] {name} {info}")
        return 1 if any(ok is False for _, ok, _ in res) else 0
    hobj = flopy.utils.HeadFile(str(hfile))
    times = np.array(hobj.get_times())
    hall = hobj.get_alldata()
    h = hall[-1]
    grb = flopy.mf6.utils.MfGrdFile(str(a.ws / f"{a.gwf}.dis.grb"))
    idom = getattr(grb, "idomain", None)
    active = (np.asarray(idom).reshape(h.shape) > 0) if idom is not None else np.ones(h.shape, bool)
    for name, ok, info in dry_checks(a, hall, grb, active):
        res.append((name, ok, info))
    if a.hmin is not None and a.hmax is not None:
        hw = h[(np.abs(h) < 1e29) & active]
        ok = hw.min() >= a.hmin - 1e-6 and hw.max() <= a.hmax + 1e-6
        res.append(("head bounds", ok, f"[{hw.min():.4f}, {hw.max():.4f}]"))

    if a.expect:
        # MF6 6.6.2 prints "IS TRANSIENT" only when a PERIOD block exists, so judge
        # by the storage budget terms: any nonzero STO-SS/STO-SY means storage is active. With CSUB,
        # storage is booked as CSUB-CGELASTIC, CSUB-ELASTIC, CSUB-INELASTIC and CSUB-WATERCOMP.
        sto = [abs(v) for v in lst_numbers(lst, r"(?:STO-S[SY]|CSUB-(?:CGELASTIC|ELASTIC|INELASTIC|WATERCOMP))")]
        active = bool(sto) and max(sto) > 0.0
        ok = active if a.expect == "transient" else not active
        res.append((f"regime {a.expect}", ok,
                    f"STO terms in budget={bool(sto)}, max |STO|={max(sto) if sto else 0:.4g}"
                    + ("" if ok or a.expect == "steady" else "  (missing STO or steady_state flag?)")
                    + ("  (incl. CSUB storage terms)" if "CSUB-" in lst else "")))

    if a.profile or a.ghb:
        xc, hr_ = row_cells(a.ws, a.gwf, h, a.row)
        x = xc - xc[0]
        L = x[-1]
        if a.ghb:
            bh, cond, hrt, k, b = a.ghb
            delc = flopy.mf6.utils.MfGrdFile(str(a.ws / f"{a.gwf}.dis.grb")).modelgrid.delc[a.row]
            caq = k * b * delc / L                     # aquifer conductance between centres
            q = (bh - hrt) / (1.0 / cond + 1.0 / caq)  # series resistance
            h0 = bh - q / cond
            ana = h0 + (hrt - h0) * x / L
            name = f"GHB series profile (Q={q:.4g} m3/d, h0={h0:.4f})"
        elif a.profile == "linear":
            ana = a.hl + (a.hr - a.hl) * x / L
            if a.rch:
                ana = ana + a.rch / (2.0 * a.k * a.b) * x * (L - x)
            name = "linear confined profile" + (" + recharge" if a.rch else "")
        else:
            hl, hr = a.hl - a.base, a.hr - a.base
            h2 = hl**2 + (hr**2 - hl**2) * x / L + (a.rch / a.k) * x * (L - x) if a.rch else \
                hl**2 + (hr**2 - hl**2) * x / L
            ana = np.sqrt(h2) + a.base
            name = "Dupuit h^2 profile" + (" + recharge" if a.rch else "")
        err = np.abs(hr_ - ana)
        rng = max(float(np.ptp(ana)), 1e-9)
        res.append((name, err.max() <= 0.01 * rng,
                    f"max|err|={err.max():.4g} m ({err.max() / rng:.2%} of range) at x={x[err.argmax()]:.1f}"))

    if a.thiem:
        q, t, *radii = a.thiem
        cell, grid, kper0 = well_cell(a.ws, a.gwf)
        if kper0 > 0:     # pre-pumping period exists: compare drawdowns, so a regional gradient cancels
            t0 = pumping_start(a.ws, kper0)
            h_pre = hall[int(np.searchsorted(times, t0 + 1e-9)) - 1]
            field = -(h_pre[0] - h[0])            # minus drawdown, same sign convention as heads
            print(f"  thiem: using drawdown vs the pre-pumping head at t={t0:g} (WEL starts in period {kper0 + 1})")
        else:
            field = h[0]
            print("  thiem: using raw heads (no pre-pumping period; a regional gradient adds to the error)")
        pts = radial_heads(field, grid, cell, radii)
        r1, h1 = pts[0]
        worst = 0.0
        for r, hh in pts[1:]:
            sim_d = float(hh - h1)
            ana_d = abs(q) / (2 * np.pi * t) * np.log(r / r1)
            worst = max(worst, abs(sim_d - ana_d) / abs(ana_d))
            print(f"  thiem r={r:.1f}: h(r)-h(r1) sim={sim_d:.4f} ana={ana_d:.4f}")
        hw = float(field[cell[1], cell[2]])
        re_ = r1 * np.exp(-2 * np.pi * t * (float(h1) - hw) / abs(q))
        dx = float(grid.delr[cell[2]])
        print(f"  well-cell head {hw:.4f} = Thiem head at r_eq={re_:.3f} m "
              f"(Peaceman ~0.20*dx={0.199 * dx:.3f} for square cells); it is NOT the head in a real well bore")
        res.append((f"Thiem differences r1={r1:.0f} m", worst <= 0.05, f"max rel err={worst:.2%}"))

    if a.theis:
        q, t, s, h0, *radii = a.theis
        cell, grid, kper0 = well_cell(a.ws, a.gwf)
        t0 = pumping_start(a.ws, kper0) if kper0 > 0 else 0.0
        tp = times - t0                                   # time since pumping started
        mask = (tp > 0) & (tp >= a.tmin)
        if kper0 > 0:
            h_pre = hall[int(np.searchsorted(times, t0 + 1e-9)) - 1][0]
            print(f"  theis: pumping starts at t={t0:g} (period {kper0 + 1}); drawdown vs the head at that time, H0 ignored")
            base = dict(radial_heads(h_pre, grid, cell, radii))
        errs, smax = [], 0.0
        for r, series in radial_heads(hall[:, 0], grid, cell, radii):
            sim_s = (base[r] if kper0 > 0 else h0) - series[mask]
            u = r * r * s / (4 * t * tp[mask])
            ana_s = abs(q) / (4 * np.pi * t) * exp1(u)
            errs.append(sim_s - ana_s)
            smax = max(smax, float(ana_s.max()))
            print(f"  theis r={r:.1f} t={tp[-1]:.3g}: s sim={sim_s[-1]:.4f} ana={ana_s[-1]:.4f}")
        nrmse = float(np.sqrt(np.mean(np.concatenate(errs) ** 2)) / max(smax, 1e-12))
        res.append((f"Theis drawdown t>={a.tmin}", nrmse <= 0.02, f"NRMSE={nrmse:.2%}"))
        # the model's own T and S at the well: a mismatch names the likely cause of a Theis FAIL (gwf P17, P4)
        ts = model_t_s(a.ws, a.gwf, cell)
        if ts is not None and not ts[4]:
            mt, ms, b, ss, _, sc, nl = ts
            bt = float(b.sum())
            if abs(ms / s - 1) <= 0.1:
                res.append(("Theis S = model storage", True, f"model S = {ms:.4g} vs --theis S = {s:.4g}"))
            else:
                hint = (f"the model's S is {ms / s:.3g} x the --theis S, close to the thickness b = {bt:.4g} m: "
                        f"storage: is SS = S/b? A storativity typed as SS: enter SS = {s / bt:.4g} 1/m or "
                        "storagecoefficient=True (gwf P17)") if not sc and abs(ms / s / bt - 1) <= 0.1 else (
                        "storage: is SS = S/b (or STORAGECOEFFICIENT)? Fix the model or the --theis S (gwf P17)")
                res.append(("Theis S = model storage", False,
                            f"model S = {'SS' if sc else 'sum SS*b'} = {ms:.4g} (SS {', '.join(f'{x:.3g}' for x in ss)}"
                            f"{'' if sc else ' 1/m, b ' + ', '.join(f'{x:.3g}' for x in b) + ' m'}) vs --theis S = "
                            f"{s:.4g}: {hint}"))
            if abs(mt / t - 1) <= 0.1:
                res.append(("Theis T = model sum K*b", True, f"model T = {mt:.4g} vs --theis T = {t:.4g}"))
            else:
                res.append(("Theis T = model sum K*b", False,
                            f"model T = {mt:.4g} m2/d vs --theis T = {t:.4g}: K in the model time unit (ft/d, m/s x "
                            "86400?) and the full confined thickness? Fix the model or the --theis T (gwf P4)"))
        elif ts is not None:
            res.append(("Theis T, S = model", "INFO", "convertible cells at the well: Theis assumes a confined "
                        "aquifer; T and S not compared with the model"))

    for name, ok, info in res:
        tag = ok if isinstance(ok, str) else ("PASS" if ok else "FAIL")
        print(f"[{tag}] {name} {info}")
    return 1 if any(ok is False for _, ok, _ in res) else 0


if __name__ == "__main__":
    sys.exit(main())

"""Post-run checks for a GWF + PRT particle-tracking run. Exit code 1 if any check fails.

Usage:
  python check_prt.py WS [--gwf gwf] [--prt prt] [--well XW YW]
                         [--travel V [V_LAYER2 ...]] [--capture Q B QDARCY]
                         [--allow-dry] [--allow-timeout]

WS is either one simulation folder (GWF6-PRT6 exchange) or a folder holding gwf/ and
prt/ sub-simulations (FMI coupling). Uniform background flow is assumed in +x for the
analytical checks.

Checks:
  1. every mfsim.lst reports Normal termination (prints the ERROR REPORT if not)
  2. GWF and PRT budget |PERCENT DISCREPANCY| <= --tol (needs printrecord BUDGET in both OC)
  3. PRT DIS top/botm/delr/delc identical to the GWF grid (a mismatch runs silently)
  4. physical: records inside the grid, z inside the recorded cell, time never runs
     backwards, every released particle has a terminate record, no dry/inactive stops,
     no particle stopped by the end of the simulation (istatus 10: EXTEND_TRACKING off),
     binary .trk and .trk.csv hold the same records
  5. --well: no particle enters a well cell and then leaves it (weak-sink pass-through).
     Well cells = the cells of the (XW, YW) column that have a WEL entry in the GWF budget
     (so a partially penetrating well counts only its screened layers); also reports
     whether the well cell still has an outflow face (weak sink) from FLOW-JA-FACE
  6. --travel V: travel time to each cell-exit point vs (x - x_release)/v (<= --ttol)
     one V per layer (chosen by the release layer) for layered models. Also checks the
     hand-computed V against the model's own qx/(porosity*retfactor) at the release cell
     (<= 1 %), and --porosity N against the MIP porosity actually used
  7. --capture Q B QDARCY (with --well): end-in-well vs the analytical dividing
     streamline y = Q*theta/(2*pi*B*q), x = y/tan(theta) (band +/- half a cell);
     captured width within max(5 %, 2 release spacings) of 2*y_div (the asymptote
     Q/(B*q) is 7.8 % wider at 400 m and must fail); stagnation point x0 = Q/(2*pi*B*q)
     from the GWF specific discharge within max(10 %, half a cell)
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq


def termination(lst: Path) -> tuple[bool, str]:
    text = lst.read_text(errors="replace")
    if "Normal termination" in text:
        return True, ""
    lines = text.splitlines()
    start = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), max(len(lines) - 12, 0))
    return False, "\n".join(lines[start:start + 12])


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


def particle_keys(trk: np.ndarray) -> np.ndarray:
    # A particle is (iprp, irpt, trelease); irpt alone repeats for every release time.
    return np.array([f"{a}:{b}:{c:.9g}" for a, b, c in zip(trk["iprp"], trk["irpt"], trk["trelease"])])


def dividing_y(x_rel: float, q_well: float, b: float, qd: float) -> float:
    """Half-width of the capture zone at x_rel = x - x_well < 0 (flow in +x, infinite aquifer)."""
    c = q_well / (2 * np.pi * b * qd)
    f = lambda th: c * th / np.tan(th) - x_rel
    return c * brentq(f, np.pi / 2 + 1e-9, np.pi - 1e-9)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default="gwf")
    ap.add_argument("--prt", default="prt")
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--well", nargs=2, type=float, metavar=("XW", "YW"))
    ap.add_argument("--travel", nargs="+", type=float, metavar="V")
    ap.add_argument("--ttol", type=float, default=0.02)
    ap.add_argument("--porosity", type=float, help="porosity stated by the user; must equal MIP porosity")
    ap.add_argument("--capture", nargs=3, type=float, metavar=("Q", "B", "QDARCY"))
    ap.add_argument("--allow-dry", action="store_true")
    ap.add_argument("--allow-timeout", action="store_true", help="accept istatus 10 (e.g. deliberate stoptime)")
    a = ap.parse_args()

    fmi = (a.ws / "prt" / "mfsim.lst").exists()
    gws, pws = (a.ws / "gwf", a.ws / "prt") if fmi else (a.ws, a.ws)
    results: list[tuple[str, bool, str]] = []

    for sim_ws in sorted({gws, pws}):
        ok, err = termination(sim_ws / "mfsim.lst")
        if not ok:
            print(f"[FAIL] normal termination in {sim_ws}\n{err}")
            return 1
    results.append((f"normal termination ({'FMI, 2 sims' if fmi else 'exchange, 1 sim'})", True, ""))

    for tag, lst in (("GWF", gws / f"{a.gwf}.lst"), ("PRT", pws / f"{a.prt}.lst")):
        pd = percent_discrepancies(lst)
        worst = max(pd) if pd else float("nan")
        results.append((f"{tag} budget |%diff| <= {a.tol}", (worst <= a.tol) if pd else "SKIP",
                        f"max={worst:.3g}%" if pd else "no PERCENT DISCREPANCY in .lst: not checked (OC printrecord BUDGET)"))

    import flopy

    grid = flopy.mf6.utils.MfGrdFile(str(gws / f"{a.gwf}.dis.grb")).modelgrid
    psim = flopy.mf6.MFSimulation.load(sim_ws=str(pws), load_only=["dis", "mip"], verbosity_level=0)
    pdis = psim.get_model(a.prt).dis
    pmip = psim.get_model(a.prt).mip
    same = all(np.allclose(np.asarray(x1), np.asarray(x2)) for x1, x2 in (
        (pdis.top.array, grid.top), (pdis.botm.array, grid.botm), (pdis.delr.array, grid.delr), (pdis.delc.array, grid.delc)))
    results.append(("PRT DIS matches GWF DIS (top, botm, delr, delc)", bool(same),
                    "" if same else f"PRT botm range [{pdis.botm.array.min():g}, {pdis.botm.array.max():g}] "
                    f"vs GWF [{grid.botm.min():g}, {grid.botm.max():g}]"))
    trk = np.genfromtxt(pws / f"{a.prt}.trk.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    trk = np.atleast_1d(trk)
    keys = particle_keys(trk)
    nlay, nrow, ncol = grid.nlay, grid.nrow, grid.ncol
    top = np.broadcast_to(np.asarray(grid.top), (nrow, ncol))
    botm = np.asarray(grid.botm)
    elev = np.concatenate([top[None], botm])
    xmin, xmax, ymin, ymax = grid.extent

    # ---- 4. physical bounds -------------------------------------------------------
    node0 = trk["icell"] - 1
    k, rem = np.divmod(node0, nrow * ncol)
    i, j = np.divmod(rem, ncol)
    eps = 1e-6
    ztop, zbot = elev[k, i, j], elev[k + 1, i, j]
    inside = ((trk["x"] >= xmin - eps) & (trk["x"] <= xmax + eps) & (trk["y"] >= ymin - eps)
              & (trk["y"] <= ymax + eps) & (trk["z"] <= ztop + eps) & (trk["z"] >= zbot - eps))
    results.append(("records inside grid and inside their cell's z-range", bool(inside.all()),
                    f"{(~inside).sum()} bad of {len(trk)}"))
    backwards = 0
    released = set(keys[trk["ireason"] == 0])
    ended = set(keys[trk["ireason"] == 3])
    for key in released:
        t = trk["t"][keys == key]
        backwards += int(np.any(np.diff(t) < -1e-9))
    results.append(("time non-decreasing along each path", backwards == 0, f"{backwards} particles"))
    results.append(("every released particle terminated", released <= ended,
                    f"released={len(released)} terminated={len(ended & released)}"))
    ep = trk[trk["ireason"] == 3]
    status = {int(s): int((ep["istatus"] == s).sum()) for s in np.unique(ep["istatus"])}
    dry = sum(v for s, v in status.items() if s in (7, 8))
    results.append(("no inactive/dry terminations (istatus 7/8)", a.allow_dry or dry == 0, f"istatus counts={status}"))
    results.append(("no particle stopped at simulation end (istatus 10)", a.allow_timeout or status.get(10, 0) == 0,
                    f"{status.get(10, 0)} particles (EXTEND_TRACKING missing, or stoptime reached?)"))
    binf = pws / f"{a.prt}.trk"
    if binf.exists():
        names, fmts = (pws / f"{a.prt}.trk.hdr").read_text().split()[:2]
        trb = np.fromfile(binf, dtype=np.dtype(list(zip(names.split(","), fmts.split(",")))))
        same = len(trb) == len(trk) and np.allclose(trb["t"], trk["t"]) and np.allclose(trb["x"], trk["x"])
        results.append(("binary .trk matches .trk.csv", bool(same), f"{len(trb)} vs {len(trk)} records"))

    # ---- 5. weak-sink pass-through ---------------------------------------------------
    cbc = flopy.utils.CellBudgetFile(str(gws / f"{a.gwf}.cbc"), precision="double")
    if a.well:
        iw, jw = grid.intersect(*a.well)
        column = {kk * nrow * ncol + iw * ncol + jw + 1 for kk in range(nlay)}
        wel_nodes = set()
        for rec in cbc.get_unique_record_names():
            if rec.decode().strip().upper().startswith("WEL"):
                wel_nodes |= {int(n) for n in cbc.get_data(text=rec.decode().strip())[-1]["node"]}
        # only the SCREENED cells of this column; fall back to the whole column if no WEL term
        wnodes = (column & wel_nodes) or column
        fja = cbc.get_data(text="FLOW-JA-FACE")[-1].ravel()
        ia = flopy.mf6.utils.MfGrdFile(str(gws / f"{a.gwf}.dis.grb")).ia
        weak = [int(n) for n in sorted(wnodes) if np.any(fja[ia[n - 1] + 1:ia[n]] < -1e-12)]
        print(f"[INFO] well cells (nodes) {sorted(wnodes)}; with an outflow face (weak sink): {weak or 'none'}")
        ep_keys = particle_keys(ep)
        in_well_end = {kk for kk, c in zip(ep_keys, ep["icell"]) if c in wnodes}
        visited = set(keys[np.isin(trk["icell"], list(wnodes))])
        passed = visited - in_well_end
        results.append(("no particle passes through the well cell", not passed,
                        f"entered={len(visited)} ended in well={len(in_well_end)}"))

    # ---- 6. analytical travel time --------------------------------------------------
    if a.travel:
        rel = trk[trk["ireason"] == 0]
        spd0 = cbc.get_data(text="DATA-SPDIS")[-1]
        qxn = np.zeros(grid.nnodes)
        qxn[spd0["node"] - 1] = spd0["qx"]
        por = np.broadcast_to(np.asarray(pmip.porosity.array, dtype=float).ravel(), (grid.nnodes,))
        ret = pmip.retfactor.array
        ret = np.ones(grid.nnodes) if ret is None else np.broadcast_to(np.asarray(ret, dtype=float).ravel(), (grid.nnodes,))
        vbad = []
        for r in rel:
            v_user = a.travel[min(r["ilay"] - 1, len(a.travel) - 1)]
            nd = int(r["icell"]) - 1
            v_mod = qxn[nd] / (por[nd] * ret[nd])
            if abs(v_user - v_mod) > 0.01 * abs(v_mod):
                vbad.append((int(r["irpt"]), v_user, round(float(v_mod), 6)))
        results.append(("hand V == model qx/(porosity*retfactor) at release (1 %)", not vbad,
                        f"mismatch (irpt, V, v_model)={vbad[:5]}" if vbad else f"MIP porosity range "
                        f"[{por.min():g}, {por.max():g}]"))
        if a.porosity is not None:
            okp = np.allclose(por, a.porosity)
            results.append((f"MIP porosity == stated {a.porosity:g}", bool(okp), f"MIP [{por.min():g}, {por.max():g}]"))
        worst, n = 0.0, 0
        for r in rel:
            key = f"{r['iprp']}:{r['irpt']}:{r['trelease']:.9g}"
            v = a.travel[min(r["ilay"] - 1, len(a.travel) - 1)]
            sel = trk[(keys == key) & (trk["ireason"] == 1)]
            dx = sel["x"] - r["x"]
            use = dx > 5 * float(np.max(grid.delr))  # skip the first cells (relative error blows up)
            if use.any():
                t_ana = dx[use] / v
                err = np.abs((sel["t"][use] - sel["trelease"][use]) - t_ana) / t_ana
                worst, n = max(worst, float(err.max())), n + int(use.sum())
        results.append((f"travel time vs L/v (per release layer v={a.travel})", n > 0 and worst <= a.ttol,
                        f"max rel err={worst:.3%} over {n} exit points"))

    # ---- 7. analytical capture zone -------------------------------------------------
    if a.capture:
        if not a.well:
            print("--capture needs --well")
            return 1
        qw, b, qd = abs(a.capture[0]), a.capture[1], a.capture[2]
        rel = trk[trk["ireason"] == 0]
        cap_keys = in_well_end
        tol_y = 0.5 * float(max(np.max(grid.delr), np.max(grid.delc)))
        bad, width_cap, spacing = [], 0, None
        ys = np.sort(rel["y"])
        spacing = float(np.median(np.diff(ys))) if len(ys) > 1 else 0.0
        ydiv = dividing_y(float(rel["x"][0]) - a.well[0], qw, b, qd)
        for r in rel:
            key = f"{r['iprp']}:{r['irpt']}:{r['trelease']:.9g}"
            dy = abs(r["y"] - a.well[1])
            captured = key in cap_keys
            width_cap += captured
            if captured != (dy < ydiv) and abs(dy - ydiv) > tol_y:
                bad.append(round(float(r["y"]), 2))
        results.append((f"capture vs dividing streamline (+/-{tol_y:g} m)", not bad,
                        f"misclassified={bad} ana half-width={ydiv:.1f} m"))
        w_sim = width_cap * spacing
        wtol = max(0.05 * 2 * ydiv, 2 * spacing)
        results.append((f"captured width within {wtol:.1f} m of 2*y_div", abs(w_sim - 2 * ydiv) <= wtol,
                        f"sim={w_sim:.1f} m ana={2 * ydiv:.1f} m (asymptotic Q/(Bq)={qw / (b * qd):.1f} m)"))
        # stagnation point from GWF specific discharge along the well row, downstream
        spd = cbc.get_data(text="DATA-SPDIS")[-1]
        qx = np.zeros(grid.nnodes)
        qx[spd["node"] - 1] = spd["qx"]
        kw = min((n - 1) // (nrow * ncol) for n in wnodes)
        qx = qx.reshape(nlay, nrow, ncol)[kw, iw]
        xc = np.asarray(grid.xcellcenters)[iw]
        down = np.where(xc > a.well[0] + 0.5 * grid.delr[jw])[0]
        s = next((m for m in down[:-1] if qx[m] < 0 <= qx[m + 1]), None)
        x0_ana = qw / (2 * np.pi * b * qd)
        dxw = float(grid.delr[jw])
        if x0_ana < 1.5 * dxw:
            # the stagnation point lies inside (or next to) the well cell: cell-centred qx cannot resolve it
            print(f"[SKIP] stagnation point: ana x0={x0_ana:.2f} m < 1.5 x well-cell width {dxw:.2f} m "
                  f"(refine the well cell to below {x0_ana / 1.5:.2f} m to test it)")
        elif s is None:
            results.append(("stagnation point found downstream", False, "qx never changes sign"))
        else:
            x0 = xc[s] + (xc[s + 1] - xc[s]) * (-qx[s]) / (qx[s + 1] - qx[s]) - a.well[0]
            stol = max(0.1 * x0_ana, 0.5 * dxw)
            results.append((f"stagnation point x0 within {stol:.1f} m", abs(x0 - x0_ana) <= stol,
                            f"sim={x0:.1f} m ana={x0_ana:.1f} m"))

    for name, ok, info in results:
        print(f"[{ok if isinstance(ok, str) else 'PASS' if ok else 'FAIL'}] {name} {info}")
    return 0 if all(ok for _, ok, _ in results) else 1


if __name__ == "__main__":
    sys.exit(main())

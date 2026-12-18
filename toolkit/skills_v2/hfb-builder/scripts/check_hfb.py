"""Post-run checks for a MODFLOW 6 GWF model with HFB (horizontal flow barrier) packages. Exit code 1 on any FAIL
([WARN] / [INFO] / [SKIP] lines do not fail).

Usage:
  python check_hfb.py WS [--gwf gwf] [--tol 1] [--hydchr-tol 1]
                         [--series HL HR L K HYDCHR]
                         [--ref REFWS [--ref-gwf gwf] [--ref-tol 1]]

Needs OC head_filerecord + budget_filerecord with saverecord HEAD/BUDGET ALL and printrecord BUDGET
(as in reference/hfb_template.py); without them the checks that need them are [SKIP]ped with the reason.
DIS and DISV grids (DISU: SKIP of the geometry checks).
HFB has NO budget term: flows through barriers are read from FLOW-JA-FACE (tools_hfb.hfb_flows).

Checks:
  1. mfsim.lst reports Normal termination (prints the ERROR REPORT block if not)
  2. worst PERCENT DISCREPANCY <= --tol over the model VOLUME BUDGET tables (steps with ~zero flow skipped;
     SKIP without a printed budget)
  3. every barrier (every PERIOD block) joins two cells that exist, share a face and are both active
     (idomain > 0); MF6 drops barriers touching inactive cells with only a WARNING (details.md P11)
  4. no face listed twice in one period, in either order: two walls in series (details.md P4)
  5. hydchr sanity: < 0 is a conductance MULTIPLIER (WARN; FAIL if > 1: it increases flow, P1);
     0 < hydchr < 1e-7 1/d (converted from the model's TDIS time unit) looks like K in m/s (WARN, P3);
     a vertical pair blocks vertical flow (WARN, P6)
  0. (before anything else) every HFB entry has a finite hydchr: missing (flopy writes a NaN hydchr as nothing,
     MF6 then stops), NaN or inf (e.g. hydchr times a NaN staircase_factor) FAIL (P5)
  6. barrier pieces per layer: many separate one-face pieces = a line of faces with gaps (incomplete
     staircase, FAIL); open pieces whose ends are within two faces of each other away from the grid edge =
     a possible hole (WARN). Staircases (tools_hfb.staircase_audit, P5): the local trace direction is
     estimated from each piece; ratio = face length / weighted length (how much an UNSCALED staircase
     overstates the wall). Same hydchr on every face with ratio > 1.01 (any angle above ~0.6 deg, curved or
     closed traces too) -> WARN (unscaled, or the superseded uniform factor); per-face weights
     (barriers_along_line) -> PASS; one face family (x- or y-faces) left at the fault value while the other
     is weighted -> FAIL (missing factors); NaN in a piece -> FAIL
  7. XT3D with barriers on non-orthogonal faces (skew > 1 deg): FAIL, the barrier leaks (P9)
  8. flow vs hydraulic characteristic, last saved time: for each barrier with flow, the hydchr that MF6
     applied, back-calculated from q, the heads and the cell-to-cell conductance (face height = mean
     saturated thickness; upstream with NEWTON), equals the input within --hydchr-tol %
     (negative hydchr: the multiplier). Prints the total barrier flow and the head drops.
  9. --series HL HR L K HYDCHR: 1D flow through a full-width wall, boundary heads HL, HR at distance L.
     q = (HL - HR) / (L/K + 1/HYDCHR) (Darcy flux through the wall) and wall drop = q / HYDCHR
     (= q b_wall / K_wall) vs the simulated flux (sum of barrier flows / face area) and head jump
     minus the aquifer part; PASS within 1 %. (template series 0.00 %, disv 0.27 %)
 10. --ref REFWS: the same problem with the wall as fine low-K cells (template partial-lowk,
     multilayer-lowk): total inflow (TOTAL IN) within --ref-tol %, and heads at this model's cell
     centres (cells next to a barrier excluded) within --ref-tol % of the head range.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from tools_hfb import Grid, _grb, barrier_chains, hfb_flows, model_files, read_hfb, staircase_audit  # noqa: E402
from mf6_units import days_per_unit, time_units  # noqa: E402


def model_budgets(lst: str):
    out = []
    for blk in re.split(r"\n\s*(?=\S+ BUDGET FOR ENTIRE MODEL)", lst):
        if not blk.lstrip().startswith("VOLUME BUDGET FOR ENTIRE MODEL"):
            continue
        tin = re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", blk)
        pdc = re.findall(r"PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)", blk)
        if tin and pdc:
            out.append((abs(float(tin[-1])), float(pdc[-1])))
    return out


def periods_in(ws: Path, pk) -> list[int]:
    per = set()
    for fn, _ in pk.get("HFB6", []):
        for l in (ws / fn).read_text(errors="replace").splitlines():
            m = re.match(r"\s*BEGIN\s+PERIOD\s+(\d+)", l, re.I)
            if m:
                per.add(int(m.group(1)))
    return sorted(per)


def nonfinite_hydchr(ws: Path, pk) -> list[str]:
    """PERIOD-block lines of the HFB file(s) whose hydchr is missing or not a finite number (flopy writes a NaN
    hydchr as NOTHING: '1 13 34  1 13 35', which MF6 cannot read)."""
    bad = []
    ntok = 7 if "DIS6" in pk else 5 if "DISV6" in pk else 3 if "DISU6" in pk else None
    for fn, _ in pk.get("HFB6", []):
        inper = False
        for l in (ws / fn).read_text(errors="replace").splitlines():
            s = l.split("#")[0].strip()
            if re.match(r"BEGIN\s+PERIOD", s, re.I):
                inper = True
                continue
            if re.match(r"END\s+PERIOD", s, re.I):
                inper = False
                continue
            if inper and s:
                toks = s.split()
                if ntok is not None and len(toks) < ntok:
                    ok = False                                    # the hydchr column is missing
                else:
                    tok = toks[ntok - 1 if ntok else -1].replace("d", "e").replace("D", "e")
                    try:
                        ok = np.isfinite(float(tok))
                    except ValueError:
                        ok = False
                if not ok:
                    bad.append(f"{fn}: '{s}'")
    return bad


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default=None)
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--hydchr-tol", type=float, default=1.0)
    ap.add_argument("--series", nargs=5, type=float, metavar=("HL", "HR", "L", "K", "HYDCHR"))
    ap.add_argument("--ref", type=Path)
    ap.add_argument("--ref-gwf", default=None)
    ap.add_argument("--ref-tol", type=float, default=1.0)
    a = ap.parse_args()
    res: list[tuple[str, str, str]] = []            # (status, name, info)

    sim_lst = (a.ws / "mfsim.lst").read_text(errors="replace") if (a.ws / "mfsim.lst").exists() else ""
    try:
        bad_h = nonfinite_hydchr(a.ws, model_files(a.ws, a.gwf)[1])
    except Exception:                                             # noqa: BLE001  (unreadable name file: later checks say so)
        bad_h = []
    if bad_h:
        print(f"[FAIL] hydchr is a finite number {len(bad_h)} HFB entries have a missing or NaN/inf hydchr: " + "; ".join(bad_h[:3])
              + " -> a NaN staircase factor? staircase_factor is NaN for closed, branched, several or deeper-only "
              "barriers: use tools_hfb.barriers_along_line (per-face hydchr, P5)")
    if "Normal termination" not in sim_lst:
        lines = sim_lst.splitlines()
        s = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), max(len(lines) - 15, 0))
        print("[FAIL] normal termination\n" + "\n".join(lines[s:s + 15]))
        print("  (non-adjacent pair: 'HFB no. N is between two unconnected cells', details.md P14)")
        return 1
    res.append(("PASS", "normal termination", ""))
    if bad_h:
        res.append(("FAIL", "hydchr is a finite number", f"{len(bad_h)} HFB entries are NaN/inf (see above, P5)"))
    tu = time_units(a.ws)
    tdays = days_per_unit(tu) or 1.0                    # UNDEFINED: taken as days

    name, pk, _ = model_files(a.ws, a.gwf)
    lst = (a.ws / f"{name}.lst").read_text(errors="replace")
    steps = model_budgets(lst)
    if steps:
        big = max(t for t, _ in steps)
        # a no-flow step has a meaningless %; a step printed 0.00 % counts as checked (as check_gwf)
        live_s = [(t, p) for t, p in steps if t > 1e-6 * max(big, 1e-30) and (p == 0.0 or abs(p) / 100.0 * t > 1e-6)]
        worst = max((abs(p) for _, p in live_s), default=0.0)
        res.append(("PASS" if worst <= a.tol else "FAIL", f"model budget |%diff| <= {a.tol}",
                    f"max={worst:.3g}% over {len(live_s)} steps ({len(steps) - len(live_s)} with ~zero flow skipped)"))
    else:
        res.append(("SKIP", f"model budget |%diff| <= {a.tol}",
                    f"no VOLUME BUDGET table in {name}.lst: not checked (OC printrecord BUDGET)"))
    if "HFB6" not in pk:
        print("[FAIL] no HFB6 package in model " + name)
        return 1
    try:
        grid = Grid(_grb(a.ws, name, pk))
    except NotImplementedError as e:
        print(f"[SKIP] geometry checks: {e}")
        grid = None

    # ---- 3-7: input vs grid, every period block
    if grid is not None:
        warn_inact = re.findall(r"HFB connection between inactive cell\(s\) will be excluded:\s*(\S+)\s*to\s*(\S+)",
                                sim_lst.replace("\n", " "))
        pers = periods_in(a.ws, pk) or [1]
        bad_adj, bad_act, dups, neg, negup, tiny, vert, skewed = [], [], [], [], [], [], [], []
        xt3d = False
        try:
            from tools_hfb import _npf
            xt3d = _npf(a.ws, name)[4]
        except Exception:
            pass
        allbars = []
        if grid.type == "DIS":
            _lo, _hi = (0.0, 0.0), (float(np.sum(grid.delr)), float(np.sum(grid.delc)))
        else:
            _lo, _hi = tuple(grid.verts.min(0)), tuple(grid.verts.max(0))

        def on_edge(p, tol=1e-6):
            return min(abs(p[0] - _lo[0]), abs(p[0] - _hi[0]), abs(p[1] - _lo[1]), abs(p[1] - _hi[1])) <= tol * max(
                _hi[0] - _lo[0], _hi[1] - _lo[1])
        for kper in pers:
            bars = read_hfb(a.ws, name, kper, grid=grid)
            allbars.append((kper, bars))
            seen = {}
            for b in bars:
                n, m, h = b["node1"], b["node2"], b["hydchr"]
                tag = f"P{kper} {b['cellid1']}-{b['cellid2']}"
                if n is None or m is None:
                    bad_adj.append(tag + " (outside the grid)")
                    continue
                if grid.idomain[n] <= 0 or grid.idomain[m] <= 0:
                    bad_act.append(tag)                    # inactive cells have no connections in the .grb
                    continue
                if not grid.connected(n, m):
                    bad_adj.append(tag)
                    continue
                key = (min(n, m), max(n, m))
                if key in seen:
                    dups.append(tag)
                seen[key] = True
                if h < 0:
                    (negup if -h > 1 else neg).append(f"{tag} x{-h:g}")
                elif 0 < h / tdays < 1e-7:                # hydchr is 1/T: per day = h / (days per T)
                    tiny.append(f"{tag} {h:.3g}")
                if n // grid.ncpl != m // grid.ncpl:
                    vert.append(tag)
                elif xt3d and grid.skew_deg(n, m) > 1.0:
                    skewed.append(f"{tag} {grid.skew_deg(n, m):.1f} deg")
        nb = sum(len(b) for _, b in allbars)

        def few(x):
            return ", ".join(x[:4]) + (f" ... ({len(x)})" if len(x) > 4 else "")
        res.append(("FAIL" if bad_adj else "PASS", "barriers join two cells that share a face",
                    few(bad_adj) if bad_adj else f"{nb} barrier entries in {len(pers)} period block(s)"))
        res.append(("FAIL" if (bad_act or warn_inact) else "PASS", "both cells of every barrier active",
                    (few(bad_act) + (f"; MF6 WARNING: {len(warn_inact)} barrier(s) excluded" if warn_inact else ""))
                    + " -> the barrier does nothing: move it to the active face (P11)" if (bad_act or warn_inact) else ""))
        res.append(("FAIL" if dups else "PASS", "no face listed twice",
                    few(dups) + " -> two walls in series, resistance doubled (P4)" if dups else ""))
        if negup:
            res.append(("FAIL", "negative hydchr multiplier <= 1", few(negup) + ": this INCREASES the conductance (P1)"))
        if neg:
            res.append(("WARN", "negative hydchr = conductance multiplier", few(neg) + " (P1): intended?"))
        if tiny:
            res.append(("WARN", "hydchr units", few(tiny) + f" 1/{tu.lower()[:-1] if tu != 'UNDEFINED' else 'T'} "
                        "(< 1e-7 1/d): K in m/s not converted? hydchr = K/b in the model's units (P3)"))
        if vert:
            res.append(("WARN", "vertical barrier pairs", few(vert) + ": they block VERTICAL flow (P6): intended?"))
        if xt3d:
            res.append(("FAIL" if skewed else "PASS", "XT3D: barrier faces orthogonal",
                        few(skewed) + ": XT3D + HFB on skewed faces leaks through the wall; turn XT3D off (P9)"
                        if skewed else "all barrier faces orthogonal (XT3D + HFB is exact there)"))
        # 6. pieces
        for kper, bars in allbars:
            ch = barrier_chains(grid, bars)
            for k in sorted({c["layer"] for c in ch}):
                cl = [c for c in ch if c["layer"] == k]
                singles = [c for c in cl if c["nfaces"] == 1]
                if len(cl) >= 4 and len(singles) >= 0.5 * len(cl):
                    res.append(("FAIL", f"P{kper} layer {k + 1}: barrier faces form a continuous wall",
                                f"{len(cl)} separate pieces ({len(singles)} single faces): the gaps between them "
                                "let water through; a diagonal wall needs BOTH faces of every step (P5)"))
                # possible holes: ends of two open pieces within one face of each other, away from the grid edge
                ends = [(i, np.array(p)) for i, c in enumerate(cl) for p in c["ends"]]
                lmax = max((c["face_length"] / max(c["nfaces"], 1) for c in cl), default=0.0)
                close_ends = sorted({(i, j) for i, p in ends for j, q in ends
                                     if i < j and np.hypot(*(p - q)) <= 2.05 * lmax and not on_edge(p) and not on_edge(q)})
                if close_ends:
                    res.append(("WARN", f"P{kper} layer {k + 1}: barrier pieces end next to each other",
                                f"{len(close_ends)} pair(s) of pieces end within two faces of each other: a hole in "
                                "the wall? (an old pairs_along_line trace through a cell centre left one; "
                                "barriers_along_line does not). Ignore for an intended gate (P5)"))
            groups = {}                                   # the same piece in several layers: one line
            for c in staircase_audit(grid, bars):
                key = (c["pattern"], c["nfaces"], round(c["face_length"], 3), round(c["ratio"], 4), c["n_missing"])
                groups.setdefault(key, []).append(c)
            for cs in groups.values():
                c = cs[0]
                lays = ",".join(str(x["layer"] + 1) for x in cs)
                tag = f"P{kper} layer{'s' if len(cs) > 1 else ''} {lays}: staircase ({c['nfaces']} faces, face length " \
                      f"{c['face_length']:.4g} m, weighted length {c['effective_length']:.4g} m)"
                if c["pattern"] == "nan":
                    res.append(("FAIL", tag, f"{c['n_nan']} faces with NaN/inf hydchr (P5)"))
                elif c["pattern"] == "missing":
                    res.append(("FAIL", tag, f"factor missing on {c['n_missing']} faces: one face family carries the "
                                f"fault value {c['hydchr_fault']:.4g} while the other is weighted; every face needs "
                                "hydchr x |n_trace . n_face| (barriers_along_line, P5)"))
                elif c["ratio"] <= 1.01 or c["pattern"] in ("impermeable", "multiplier"):
                    continue
                elif c["pattern"] == "uniform":
                    res.append(("WARN", tag, f"the same hydchr {c['hydchr_fault']:.4g} on every face: unscaled, this "
                                f"staircase is {c['ratio']:.3f} x the trace length and passes up to {c['ratio']:.3f} x "
                                "too much across the wall (P5). Use barriers_along_line (per-face hydchr). Ignore if "
                                f"hydchr already includes a uniform factor (x{1 / c['ratio']:.3f}; a straight 45 deg "
                                "trace's per-face weights are all 0.707)"))
                elif c["pattern"] == "weighted":
                    res.append(("PASS", tag, f"per-face weighted hydchr (fault value {c['hydchr_fault']:.4g}, "
                                f"unscaled it would be {c['ratio']:.3f} x too long)"))
                else:
                    res.append(("WARN", tag, f"hydchr varies along the staircase but not as hydchr x |n_trace . n_face| "
                                "(estimated): check the factors, or ignore if the wall's K/b really varies (P5)"))

    # ---- 8. flow vs hydchr
    try:
        fl = hfb_flows(a.ws, model=name)
    except Exception as e:                                        # noqa: BLE001
        res.append(("SKIP", "flow through barriers vs hydchr", f"barrier flows not readable, not checked: {e}"))
        fl = []
    live = [b for b in fl if b["adjacent"] and b["active"] and np.isfinite(b["hydchr_eff"])
            and abs(b["dh"]) > 1e-6]
    if fl:
        qtot = sum(abs(b["q"]) for b in fl if np.isfinite(b["q"]))
        dhs = [b["dh"] for b in live]
        print(f"  barriers at t={fl[0]['time']:g}: {len(fl)}, total |flow| through them {qtot:.6g} m3/d"
              + (f", head drop across them {min(np.abs(dhs)):.4g}..{max(np.abs(dhs)):.4g} m" if dhs else ""))
        errs = []
        for b in live:
            if b["hydchr"] > 0:
                errs.append((abs(b["hydchr_eff"] / b["hydchr"] - 1) * 100, b))
            elif b["hydchr"] < 0:
                errs.append((abs(b["hydchr_eff"] / b["hydchr"] - 1) * 100, b))
            else:
                errs.append((0.0 if abs(b["q"]) < 1e-9 * max(1.0, qtot) else 100.0, b))
        if errs:
            e, b = max(errs, key=lambda x: x[0])
            xt = any(x["xt3d"] for x in fl)
            status = "PASS" if e <= a.hydchr_tol else ("WARN" if xt else "FAIL")
            res.append((status, f"flow through barriers vs hydchr (<= {a.hydchr_tol} %)",
                        f"worst {e:.3g} % at {b['cellid1']}-{b['cellid2']}: input {b['hydchr']:.5g}, applied "
                        f"{b['hydchr_eff']:.5g} (q {b['q']:.5g} m3/d, dh {b['dh']:.5g} m, face height {b['thk']:.4g} m)"
                        + (" [XT3D: two-point part only]" if xt else "")))
        else:
            res.append(("SKIP", "flow through barriers vs hydchr", "no barrier with a head difference: nothing to test"))

    # ---- 9. series
    if a.series:
        hl, hr, L, k, hc = a.series
        hz = [b for b in live if not b["vertical"] and b["hydchr"] > 0]
        area = sum(b["width"] * b["thk"] for b in hz)
        q_sim = sum(b["q"] for b in hz) / area if area > 0 else np.nan
        q_an = (hl - hr) / (L / k + 1.0 / hc)
        drop_sim = np.mean([b["dh"] - b["q"] / b["c_aq"] for b in hz]) if hz else np.nan
        drop_an = q_an / hc
        e1, e2 = abs(q_sim / q_an - 1) * 100, abs(drop_sim / drop_an - 1) * 100
        res.append(("PASS" if e1 <= 1 else "FAIL", "series: flux through the wall vs (HL-HR)/(L/K+1/HYDCHR)",
                    f"sim {q_sim:.6g} vs {q_an:.6g} m/d ({e1:.3g} %)"))
        res.append(("PASS" if e2 <= 1 else "FAIL", "series: head drop inside the wall vs q*b/K_wall",
                    f"sim {drop_sim:.6g} vs {drop_an:.6g} m ({e2:.3g} %)"))

    # ---- 10. reference low-K model
    if a.ref:
        import flopy
        from mf6_read import value_at
        rname, rpk, _ = model_files(a.ref, a.ref_gwf)
        rlst = (a.ref / f"{rname}.lst").read_text(errors="replace")
        tin = [float(x) for x in re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", lst)]
        rin = [float(x) for x in re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", rlst)]
        if tin and rin:
            e = abs(tin[-1] / rin[-1] - 1) * 100
            res.append(("PASS" if e <= a.ref_tol else "FAIL", f"ref: total inflow within {a.ref_tol} %",
                        f"{tin[-1]:.6g} vs low-K reference {rin[-1]:.6g} m3/d ({e:.3g} %)"))
        if grid is not None:
            h = flopy.utils.HeadFile(str(a.ws / f"{name}.hds")).get_alldata()[-1].ravel()
            rh = a.ref / f"{rname}.hds"
            rgrb = _grb(a.ref, rname, rpk)
            near = {b["node1"] for b in fl} | {b["node2"] for b in fl}
            d, rng = [], float(np.ptp(h[np.abs(h) < 1e29]))
            for n in range(grid.nodes):
                if n in near or grid.idomain[n] <= 0 or abs(h[n]) >= 1e29:
                    continue
                x, y = grid.centre(n)
                d.append(abs(h[n] - value_at(rh, rgrb, x, y, layer=n // grid.ncpl)))
            if d:
                e = max(d) / rng * 100 if rng > 0 else 0.0
                res.append(("PASS" if e <= a.ref_tol else "FAIL", f"ref: heads within {a.ref_tol} % of the range",
                            f"max |dh| {max(d):.4g} m = {e:.3g} % of {rng:.4g} m over {len(d)} cells"))

    for st, nm, info in res:
        print(f"[{st}] {nm} {info}".rstrip())
    return 1 if any(st == "FAIL" for st, _, _ in res) else 0


if __name__ == "__main__":
    sys.exit(main())

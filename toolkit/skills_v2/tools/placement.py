"""Placement check, the automatic half (no WS/placement.json needed): is each boundary, stream, lake and stress where
the model and its results say it acts? Reads the model's input files and its MF6 output, and (only for the
pumping question below) reruns the flow model once on a copy without its extraction wells. Never uses a reference
answer. Exit code 1 only if a check FAILs.

Usage:
  python skills_v2/tools/placement.py WS [--sim DIR]... [--max-sims 4] [--all-sims] [--no-rerun]
                                         [--budget-s 120] [--json OUT] [--no-info]
  import placement; result = placement.check_ws(WS)

WS and the choice of simulations as in physics.py / converge.py (the answer sources, as finish_gate chooses them).
Tags: [FAIL] near-certain error (exit 1); [WARN] likely error, look at it; [INFO] a fact; [SKIP] not checked.

Checks (id: what -> tag). Thresholds from the 798 development runs of benchmark 3 (scratch/physics_eval).
  inflow          every GWF package through which water ENTERS a coupled GWT / GWE model (cell-by-cell budget,
                  period ends) and how its concentration / temperature is set: SSM AUX / AUXMIXED (the values in
                  the inflow cells), an SPC file, an advanced transport package, a CNC / CTP cell, or nothing (C = 0
                  / T = 0 C; audit_defaults ssm-missing judges that case) -> INFO table. Then:
    pumping       which part of that inflow exists only because of the extraction wells: the flow model is rerun
                  on a copy with every WEL q < 0 and MAW rate < 0 set to 0 (or an earlier period without pumping
                  and otherwise equal stresses is used); inflow cells that are not inflow cells without pumping
                  are "inflow under pumping only" -> INFO with share and value (induced river infiltration is the
                  purpose of many models). WARN only when such a boundary brings >= 5 % of the inflow at the value
                  of a boundary that is an inflow without pumping AND not at the initial (ambient) value of its
                  cells: the up-gradient value copied to a boundary that normally drains. (bench3 HTR07 gave the east
                  boundary 3.0 mg/L, the west value but also the initial one: INFO only.)
    first-type    CNC / CTP cells on >= 50 % of the inflow of a CHD / GHB / RIV / WEL boundary, >= 50 % of them on
                  that boundary's cells (a source zone that only touches the boundary is not judged) -> WARN: the
                  value is imposed on the cell (first type), not carried by the inflowing water (SSM, third type);
                  the mass entering then also depends on the dispersion out of that cell. If the request gives the
                  concentration of the inflowing water, use SSM AUX (bench3 ETR02, ETR03, MPK08, HTR05).
  sfr-direction   SFR CONNECTIONDATA (negative = downstream) and DIVERSIONS against the reach elevations RTP and the
                  simulated STAGE: >= 50 % of the downstream connections run uphill (by more than 1 cm) -> FAIL
                  (connections reversed); an upstream INFLOW given to an outlet reach that has upstream reaches ->
                  FAIL; >= 20 % (and >= 3) uphill by stage -> WARN; fewer -> INFO (a shallow tributary meeting a
                  deeper main stem has a lower stage at the confluence: SFR routes kinematically).
  lak-connections LAK CONNECTIONDATA against the grid, when the lake is drawn as inactive cells (a lake connected
                  to a grid that holds no lake cells is not judged): a VERTICAL connection below an ACTIVE cell, a
                  HORIZONTAL one with no inactive (lake) neighbour in its layer (cells on the grid edge excepted: the
                  lake may lie beyond it), one whose cell lies wholly below the lake floor (the top of the
                  vertical-connection cells), or HORIZONTAL BELEV / TELEV outside the cell -> WARN; MVR transfers between SFR reaches and lakes that run uphill
                  (provider RTP / outlet invert below the receiver's RTP / lake floor) -> WARN.
  cells           stresses in cells where they cannot act as stated: an extraction WEL in a CHD cell (its water
                  comes from the fixed head: no drawdown) -> WARN; a stress cell that is dry at a saved period end ->
                  INFO (the applied rate is judged by physics.py balance-applied); an elevation that puts the
                  feature in another layer than its cell, with an active cell there: DRN elevation, RIV bottom, SFR
                  streambed (the whole bed RTP - RBTH .. RTP above or below the cell), MAW screen (when given as
                  non-trivial values), a CHD head below the bottom of a convertible cell
                  -> WARN; a DRN in layer 1 whose full-conductance level (ELEV + DDRN, AUXDEPTHNAME) lies above the
                  land surface -> WARN (seepage starts at or above the surface; bench3 HPK03).
                  (MF6 itself stops for list-package cells outside the grid or in inactive cells: tested.)
  species         transport models of the workspace (all answer sources): a species name is taken from the model
                  name, its simulation folder and its output file; an SSM / SPC auxiliary named after another
                  model's species -> WARN; the same non-zero boundary / source value entering two models of
                  different species through the same cells -> WARN with both names (bench3 MTR05: the lagoon's
                  ammonium also given to the nitrate model). Flag only: the request decides.

Evidence (scratch/physics_eval/SUMMARY.txt; 798 bench3 development runs, outputs regenerated with MF6 6.8.1):
  - first-type: WARN on 9 wrong runs (ETR02, ETR03 x2, MPK08, HTR05, MSP01, MTR01: CNC on the inflow cells) and on
    5 right runs, all in tasks whose request gives the concentration / temperature of the INFLOWING water (the
    difference stayed inside the answer tolerance); a CNC source zone that only touches the boundary (MTR07, 6
    right runs) is not flagged.
  - pumping: 89 boundaries in 80 right runs become inflows only under pumping (induced river infiltration, a far
    boundary drawn in): INFO. A WARN for every one with >= 5 % of the inflow would hit 52 right runs (7.5 %);
    "same value as a natural inflow" alone 13 right runs (HHT01 / HHT04 ambient temperature, HTR06) for 5 wrong
    ones (2 of them HTR07); the rule above (not the ambient value either) leaves 0 right runs and 2 wrong ones
    (MTR06, an HTR07 sensitivity copy). HTR07's east boundary at 3.0 mg/L = the initial value: INFO only.
  - sfr-direction: FAIL on the 2 reversed wrong runs (HPK04, MPK02) and 1 right run with the same reversal whose
    answer did not use the stream (EPK07); confluences of a shallow tributary made 2 of 65 connections run
    uphill by stage in 9 right runs: INFO.
  - cells / lak-connections / species: 0 right runs; WARN on HPK03 (drain), MPT02 (MAW screen), MTR05 (species).
  - time per run folder: median 0.15 s, p90 5.6 s, max 160 s (130 runs with a rerun: median 5.3 s; the slowest
    open a 3 GB budget file, 47 s).

Known limits: the "under pumping" split needs the flow budget file (OC SAVE BUDGET) and a rerun within --budget-s
(a copy in the system temp dir, removed after); a density-coupled flow model (BUY) is rerun with its transport
models. Stated coordinates ("the west boundary", "x = 410 m") are not known here: that is the solver's
WS/placement.json part, not this tool.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
import audit_defaults as A  # noqa: E402
import physics as PH  # noqa: E402

DRY = PH.DRY
PUMP_SHARE = 0.05          # pumping-only inflow share (of the model's boundary inflow) that can WARN
FIRST_TYPE_SHARE = 0.5     # share of a boundary's inflow in CNC / CTP cells -> WARN
UPHILL_TOL = 0.01          # m: a downstream reach higher than this is uphill
UPHILL_FAIL = 0.5          # share of uphill downstream connections -> FAIL
STAGE_WARN = 0.2           # share of downstream connections uphill by simulated stage -> WARN (>= 3 of them)
ELEV_TOL = 0.01            # m: elevation outside a cell by more than this


_cbc = PH.cbc_open
cbc_package_flows = PH.cbc_package_flows
cbc_times = PH.cbc_times


# ================================================================================================
# reports (same as physics.Report)
# ================================================================================================
Report = PH.Report
_g, _pct = PH._g, PH._pct


# ================================================================================================
# 1. inflow boundaries of transport models
# ================================================================================================
AUX_NVAL = {"CHD6": 1, "WEL6": 1, "RCH6": 1, "GHB6": 2, "RIV6": 3, "DRN6": 2, "EVT6": 3}
HEAD_BND = ("CHD6", "GHB6", "RIV6")
EXTRACT = ("WEL6", "MAW6")


def aux_by_node(gwf, p, aux: str, kper: int) -> dict:
    """{node: aux value} of the rows active in period kper (list input; READASARRAYS RCH: the aux array)."""
    names = p.text.aux()
    if aux is None or aux.upper() not in names:
        return {}
    g = gwf.grid
    nper = PH.nper_of(gwf.sim)
    if "READASARRAYS" in p.text.options():
        arrs = PH.period_arrays(p, aux.lower(), gwf.ws, g.ncpl, nper)
        a = arrs.get(kper)
        if a is None:
            return {}
        irch = PH.period_arrays(p, "irch", gwf.ws, g.ncpl, nper).get(kper)
        out = {}
        for c in range(g.ncpl):
            lay = int(irch[c]) - 1 if irch is not None and np.isfinite(irch[c]) else 0
            out[lay * g.ncpl + c] = float(a[c])
        return out
    nval = AUX_NVAL.get(p.ftype)
    if nval is None:
        return {}
    j = names.index(aux.upper())
    rows = PH.period_lists(p, gwf.ws, nper).get(kper, [])
    out = {}
    for r in rows:
        n, nc = PH.cellnode(gwf, r)
        if n is None or len(r) <= nc + nval + j:
            continue
        v = A._num(r[nc + nval + j])
        out[n] = v if v is not None else float("nan")
    return out


def cell_values(sim, t, nper: int) -> dict:
    """{node: value} of the CNC / CTP cells of transport model t over all periods (last value wins)."""
    out = {}
    for p in t.pkgs("CNC6", "CTP6"):
        for k, rows in PH.period_lists(p, t.ws, nper).items():
            for r in rows:
                n, nc = PH.cellnode(t, r)
                if n is not None and len(r) > nc:
                    v = A._num(r[nc])
                    out[n] = v if v is not None else float("nan")
    return out


def _vals_str(vals) -> str:
    v = np.asarray([x for x in vals if x is not None and math.isfinite(x)], float)
    if v.size == 0:
        return "?"
    lo, hi = float(v.min()), float(v.max())
    return _g(lo, 4) if np.isclose(lo, hi, rtol=1e-9, atol=1e-12) else f"{_g(lo, 4)}..{_g(hi, 4)}"


def _extraction_present(gwf) -> bool:
    for p in gwf.pkgs("WEL6"):
        a, b = PH._wel_signs(gwf, p)
        if b:
            return True
    for p in gwf.pkgs("MAW6"):
        for rows in A.period_rows(p.text, gwf.ws).values():
            for r in rows:
                if len(r) >= 3 and r[1].upper() == "RATE":
                    v = A._num(r[2])
                    if v is None or v < 0:
                        return True
    return False


def _pumping_by_period(gwf, nper: int) -> dict:
    """{kper: True if any WEL q < 0 / MAW rate < 0 is active}."""
    out = {k: False for k in range(1, nper + 1)}
    for p in gwf.pkgs("WEL6"):
        for k, rows in PH.period_lists(p, gwf.ws, nper).items():
            for r in rows:
                n, nc = PH.cellnode(gwf, r)
                v = A._num(r[nc]) if n is not None and len(r) > nc else None
                if v is None or v < 0:
                    out[k] = True
    for p in gwf.pkgs("MAW6"):
        cur = {}
        blocks = A.period_rows(p.text, gwf.ws)
        for k in range(1, nper + 1):
            if k in blocks:
                for r in blocks[k]:
                    if len(r) >= 3 and r[1].upper() == "RATE":
                        cur[r[0]] = A._num(r[2])
            if any(v is None or v < 0 for v in cur.values()):
                out[k] = True
    return out


def _blocks_between(gwf, a: int, b: int, skip=EXTRACT) -> bool:
    """True if a package other than the extraction ones has a PERIOD block in (a, b]."""
    for p in gwf.packages:
        if p.ftype in skip or p.ftype in ("OC6", "STO6"):
            continue
        for k in PH._period_blocks(p):
            if a < k <= b:
                return True
    return False


# ---- rerun without extraction ------------------------------------------------------------------------------------
def _rewrite_lines(path: Path, lines: list[str]):
    path.unlink(missing_ok=True)
    path.write_text("\n".join(lines) + "\n")


def nopump_rerun(sim_dir: Path, sim, gwf, budget_s: float, tmp: Path) -> tuple:
    """Rerun the flow model of sim on a copy with extraction set to zero. Returns (CellBudgetFile, note) or
    (None, reason)."""
    import converge as C
    try:
        L = C.read_layout(sim_dir)
    except Exception as e:  # noqa: BLE001
        return None, f"layout not read ({e})"
    if L.problems:
        return None, L.problems[0][:120]
    if L.missing:
        return None, f"input file missing: {L.missing[0]}"
    dst = tmp.joinpath(*C.NEST)
    C.copy_inputs(L, sim_dir, dst)
    keep_transport = bool(gwf.pkgs("BUY6", "VSC6"))
    # mfsim.nam: only the GWF models (unless density / viscosity couple them to transport)
    if not keep_transport:
        gwfs = {m.name.upper() for m in sim.models.values() if m.mtype == "GWF6"}
        out, blk = [], ""
        for l in C._lines(dst / "mfsim.nam"):
            t = C._tok(l)
            u = [x.upper() for x in t]
            if u and u[0] == "BEGIN":
                blk = u[1] if len(u) > 1 else ""
                out.append(l)
                continue
            if u and u[0] == "END":
                blk = ""
                out.append(l)
                continue
            if blk == "MODELS" and t:
                if len(t) > 2 and t[2].upper() not in gwfs:
                    continue
            if blk == "EXCHANGES" and t:
                if u[0] != "GWF6-GWF6":
                    continue
            if blk == "SOLUTIONGROUP" and t and u[0] != "MXITER":
                ms = [x for x in t[2:] if x.upper() in gwfs]
                if not ms:
                    continue
                l = "  " + " ".join(t[:2] + ms)
            out.append(l)
        _rewrite_lines(dst / "mfsim.nam", out)
    # zero the extraction
    n_zero = 0
    for p in gwf.packages:
        if p.ftype not in EXTRACT:
            continue
        rel = os.path.relpath(p.path, sim_dir)
        f = dst / rel
        lines = C._lines(f)
        new, blk = [], ""
        nc = gwf.grid.ncid() if gwf.grid else 3
        for l in lines:
            t = C._tok(l)
            u = [x.upper() for x in t]
            if u and u[0] == "BEGIN":
                blk = u[1] if len(u) > 1 else ""
            elif u and u[0] == "END":
                blk = ""
            elif blk == "PERIOD" and t:
                if u[0] in ("OPEN/CLOSE", "OPEN_CLOSE"):
                    return None, f"{p.pname}: OPEN/CLOSE period input"
                if p.ftype == "WEL6" and len(t) > nc:
                    v = A._num(t[nc])
                    if v is None:
                        return None, f"{p.pname}: time-series rate"
                    if v < 0:
                        t[nc] = "0.0"
                        l = "  " + " ".join(t)
                        n_zero += 1
                elif p.ftype == "MAW6" and len(t) >= 3 and u[1] == "RATE":
                    v = A._num(t[2])
                    if v is None:
                        return None, f"{p.pname}: time-series rate"
                    if v < 0:
                        t[2] = "0.0"
                        l = "  " + " ".join(t)
                        n_zero += 1
            new.append(l)
        _rewrite_lines(f, new)
    if not n_zero:
        return None, "no extraction rate to remove"
    oc = gwf.pkg("OC6")
    if oc is not None:                       # save the budget at period ends only: a small file, read fast
        f = dst / os.path.relpath(oc.path, sim_dir)
        out, blk = [], ""
        for l in C._lines(f):
            u = [x.upper() for x in C._tok(l)]
            if u and u[0] == "BEGIN":
                blk = u[1] if len(u) > 1 else ""
                if blk == "PERIOD":
                    continue
            elif u and u[0] == "END" and blk == "PERIOD":
                blk = ""
                continue
            elif blk == "PERIOD":
                continue
            out.append(l)
        out += ["BEGIN PERIOD 1", "  SAVE BUDGET LAST", "END PERIOD 1"]
        _rewrite_lines(f, out)
    exe = C.find_exe(None)
    r = C.run_mf6(dst, exe, budget_s)
    if not r["ok"]:
        return None, ("rerun stopped at the time budget" if r["timed_out"] else f"rerun failed: {r['why'][:100]}")
    rel = None
    for row in (oc.text.rows("OPTIONS") if oc is not None else []):
        if len(row) >= 3 and row[0].upper() == "BUDGET" and row[1].upper() == "FILEOUT":
            rel = os.path.normpath(os.path.join(os.path.relpath(gwf.ws, sim_dir), row[2]))
    if rel is None or not (dst / rel).is_file():
        return None, "rerun saved no budget file"
    try:
        import flopy
        return flopy.utils.CellBudgetFile(str(dst / rel), precision="double"), (
            f"flow rerun without extraction ({n_zero} rates set to 0, {r['seconds']:.1f} s)")
    except Exception as e:  # noqa: BLE001
        return None, f"rerun budget not read ({e})"


def check_inflow(rep: Report, sim, sim_dir: Path, rerun: bool, budget_s: float, cache: dict):
    nper = PH.nper_of(sim)
    for t in sim.models.values():
        if t.mtype not in ("GWT6", "GWE6"):
            continue
        gwf, fsim = PH.flow_model_of(sim, t)
        if gwf is None:
            continue
        q = "concentration" if t.mtype == "GWT6" else "temperature"
        where = t.name
        cb = _cbc(gwf)
        if cb is None:
            rep.add("SKIP", "inflow", where, f"flow model {gwf.name} saved no budget file (OC SAVE BUDGET): the "
                    "inflow boundaries are not checked")
            continue
        times = cbc_times(cb)
        if not times:
            continue
        entries = A._ssm_entries(t)
        cvals = cell_values(sim, t, nper)
        pump_k = _pumping_by_period(gwf, nper)
        # inflow per package and cell at every period end
        per_t = {}
        for ks, kp in times[-12:]:
            per_t[(ks, kp)] = cbc_package_flows(cb, (ks, kp))
        # the judged time: the last period end with pumping if any, else the last
        judged = [x for x in per_t if pump_k.get(x[1])] or list(per_t)
        tk = judged[-1]
        flows = per_t[tk]
        pk = {p.pname.upper(): p for p in gwf.packages}
        inflow = {}
        for pn, d in flows.items():
            p = pk.get(pn)
            if p is None or p.ftype in ("STO6", "CSUB6", "MVR6"):
                continue
            cin = {n: v for n, v in d.items() if v > 0}
            if cin:
                inflow[pn] = cin
        total = sum(sum(c.values()) for c in inflow.values())
        if total <= 0:
            continue
        # carried values
        info = {}
        for pn, cin in inflow.items():
            p = pk[pn]
            e = entries.get(pn)
            how, vals = "none", []
            if e is not None:
                kind, aux = e
                if kind.startswith("SSM") and aux:
                    av = aux_by_node(gwf, p, aux, tk[1])
                    vals = [av.get(n) for n in cin if n in av]
                    how = f"SSM {kind.split()[-1] if len(kind.split()) > 1 else 'AUX'} {aux}"
                elif kind == "SPC":
                    how = "SPC file"
                else:
                    how = kind
            cnc_q = sum(v for n, v in cin.items() if n in cvals)
            on_bnd = len(set(cvals) & set(cin)) / max(len(cvals), 1)     # CNC cells that are this boundary's cells
            if how == "none" and cnc_q > 0:
                how = "CNC/CTP cells"
                vals = [cvals[n] for n in cin if n in cvals]
            info[pn] = {"share": sum(cin.values()) / total, "how": how, "vals": vals,
                        "cnc_share": cnc_q / sum(cin.values()), "cnc_on_bnd": on_bnd,
                        "cnc_vals": [cvals[n] for n in cin if n in cvals],
                        "ftype": p.ftype}
        # pumping-only inflow
        pump_note = ""
        if pump_k.get(tk[1]) and _extraction_present(gwf) and any(info[p]["ftype"] in HEAD_BND for p in info):
            ref = None
            for ks, kp in sorted(per_t, key=lambda x: x[1]):
                if kp < tk[1] and not pump_k.get(kp) and not _blocks_between(gwf, kp, tk[1]):
                    ref = per_t[(ks, kp)]
            if ref is not None:
                pump_note = "an earlier period without pumping"
            elif rerun:
                key = (str(sim_dir), gwf.name)
                if key not in cache:
                    tmp = Path(tempfile.mkdtemp(prefix="placement_"))
                    try:
                        cb2, note = nopump_rerun(sim_dir if fsim is sim else Path(fsim.ws), fsim, gwf, budget_s, tmp)
                        cache[key] = (cbc_package_flows(cb2, tk) if cb2 is not None else None, note)
                        if cb2 is not None:
                            try:
                                cb2.close()
                            except Exception:  # noqa: BLE001
                                pass
                    finally:
                        shutil.rmtree(tmp, ignore_errors=True)
                ref, pump_note = cache[key]
                if ref is not None and not ref:
                    ref = None
                    pump_note = "rerun without extraction saved no flows at the judged time"
            else:
                pump_note = "not rerun (--no-rerun)"
            if ref is not None:
                for pn, cin in inflow.items():
                    if info[pn]["ftype"] not in HEAD_BND:
                        continue
                    r0 = ref.get(pn, {})
                    only = {n: v for n, v in cin.items() if r0.get(n, 0.0) <= 0}
                    info[pn]["pump_share"] = sum(only.values()) / total
                    info[pn]["pump_nodes"] = only
                    if p_aux := entries.get(pn):
                        kind, aux = p_aux
                        if kind.startswith("SSM") and aux:
                            av = aux_by_node(gwf, pk[pn], aux, tk[1])
                            info[pn]["pump_vals"] = [av.get(n) for n in only if n in av]
                            info[pn]["nat_vals"] = [av.get(n) for n in cin if n not in only and n in av]
            elif pump_note:
                rep.add("SKIP", "inflow", where, f"inflow under pumping only not determined ({pump_note})")
        # initial value of the transport model in the pumping-only inflow cells (ambient water?)
        icp = t.pkg("IC6")
        strt = PH.arr_n(icp, "strt", t.grid.nodes, t.ws, t.grid.nlay) if icp is not None and t.grid else None
        for pn, d in info.items():
            if d.get("pump_nodes") and strt is not None:
                d["ic_pump"] = [float(strt[n]) for n in d["pump_nodes"] if 0 <= n < strt.size][:50]
        # report
        parts = []
        for pn, d in sorted(info.items(), key=lambda x: -x[1]["share"]):
            s = f"{pn} {_pct(d['share'])} ({d['how']}{': ' + _vals_str(d['vals']) if d['vals'] else ''})"
            if d.get("pump_share", 0) > 0:
                s += f", {_pct(d['pump_share'])} of the inflow only under pumping"
            parts.append(s)
        rep.add("INFO", "inflow", where, f"water entering at period {tk[1]} (step {tk[0]}) and its {q}: "
                + "; ".join(parts[:8]) + (f" (pumping split: {pump_note})" if pump_note else ""))
        rep.measure("inflow", where, packages={pn: {k: (v if not isinstance(v, (list, dict)) else
                                                        ([float(x) if x is not None else None for x in v][:50]
                                                         if isinstance(v, list) else len(v)))
                                                    for k, v in d.items()} for pn, d in info.items()},
                    pump_note=pump_note, kper=tk[1])
        # pumping-only boundaries
        natural_vals = []
        for pn, d in info.items():
            if d["ftype"] in HEAD_BND:
                natural_vals += [v for v in d.get("nat_vals", d["vals"] if "pump_share" not in d else [])
                                 if v is not None]
            elif d["vals"]:
                natural_vals += [v for v in d["vals"] if v is not None]
        for pn, d in info.items():
            ps = d.get("pump_share", 0.0)
            if ps <= 0:
                continue
            pv = [v for v in d.get("pump_vals", []) if v is not None and math.isfinite(v)]
            nv = [v for v in natural_vals if math.isfinite(v)]
            same = bool(pv) and any(abs(x) > 0 for x in pv) and all(
                any(np.isclose(x, y, rtol=1e-6, atol=1e-12) for y in nv) for x in pv) and bool(nv)
            ic = [x for x in d.get("ic_pump", []) if math.isfinite(x)]
            ambient = bool(ic) and bool(pv) and all(any(np.isclose(x, y, rtol=1e-6, atol=1e-12) for y in ic)
                                                    for x in pv)
            txt = (f"{pn} becomes an inflow only under pumping: {_pct(ps)} of the water entering the model at "
                   f"period {tk[1]} comes in through cells that drain without the wells, at {q} "
                   f"{_vals_str(pv) if pv else ('0 (not in SSM)' if d['how'] == 'none' else d['how'])}")
            if same and not ambient and ps >= PUMP_SHARE:
                rep.add("WARN", "inflow", where,
                        txt + f": the value of the boundaries that bring water in without pumping, not the initial "
                        f"(ambient) {q} there ({_vals_str(ic)}). Water drawn in through a normally draining boundary "
                        "comes from beyond it: give it the value the request states for that side (if none, the "
                        "ambient water's), and say which")
            else:
                rep.add("INFO", "inflow", where, txt + (f" (= the initial {q} there)" if ambient else "")
                        + ": check that the request gives this value for that side")
        # first-type at inflow cells
        for pn, d in info.items():
            if (d["ftype"] in ("CHD6", "GHB6", "RIV6", "WEL6") and d["cnc_share"] >= FIRST_TYPE_SHARE
                    and d["cnc_on_bnd"] >= FIRST_TYPE_SHARE):
                rep.add("WARN", "inflow", where,
                        f"{pn} brings {_pct(d['share'])} of the inflow, and {_pct(d['cnc_share'])} of it enters "
                        f"cells whose {q} is FIXED by CNC/CTP ({_vals_str(d['cnc_vals'])}): a first-type value is "
                        "imposed on the cell, not carried by the inflowing water; the mass entering then also "
                        "depends on dispersion out of that cell. If the request gives the "
                        f"{q} of the inflowing water, give {pn} an auxiliary and use SSM AUX instead")


# ================================================================================================
# 2. streams and lakes
# ================================================================================================
def sfr_reaches(gwf, p) -> dict:
    """{rno: {"node", "rtp", "rbth", "rlen"}} of SFR PACKAGEDATA."""
    g = gwf.grid
    nc = g.ncid() if g else 3
    out = {}
    for r in p.text.rows("PACKAGEDATA"):
        try:
            rno = int(r[0])
        except (ValueError, IndexError):
            continue
        if len(r) > 1 and r[1].upper() == "NONE":
            node, off = None, 2
        else:
            node, off = (g.node(r[1:1 + nc]) if g else None), 1 + nc
        if len(r) < off + 5:
            continue
        out[rno] = {"node": node, "rlen": A._num(r[off]), "rtp": A._num(r[off + 3]), "rbth": A._num(r[off + 4])}
    return out


def sfr_downstream(p) -> tuple[list, dict]:
    """([(rno, rno_down)] from CONNECTIONDATA and DIVERSIONS, {rno: (n upstream, n downstream)})."""
    pairs, cnt = [], {}
    for r in p.text.rows("CONNECTIONDATA"):
        try:
            rno = int(r[0])
            ics = [int(float(x)) for x in r[1:]]
        except (ValueError, IndexError):
            continue
        up = sum(1 for x in ics if x > 0)
        dn = [-x for x in ics if x < 0]
        cnt[rno] = (up, len(dn))
        pairs += [(rno, d) for d in dn]
    for r in p.text.rows("DIVERSIONS"):
        try:
            pairs.append((int(r[0]), int(r[2])))
        except (ValueError, IndexError):
            pass
    return pairs, cnt


def sfr_stage(gwf, p):
    """Stages (nreaches,) at the last saved time from the SFR STAGE FILEOUT, or None."""
    o = p.text.rows("OPTIONS")
    for r in o:
        if len(r) >= 3 and r[0].upper() == "STAGE" and r[1].upper() == "FILEOUT":
            f = gwf.ws / r[2]
            if f.is_file() and f.stat().st_size > 0:
                hf = PH.open_dv(f, "STAGE")
                if hf is None:
                    return None
                try:
                    return np.asarray(hf.get_data(totim=hf.get_times()[-1]), float).ravel()
                except Exception:  # noqa: BLE001
                    return None
    return None


def check_sfr(rep: Report, sim):
    for m in sim.models.values():
        if m.mtype != "GWF6":
            continue
        for p in m.pkgs("SFR6"):
            where = f"{m.name}/{p.pname}"
            reach = sfr_reaches(m, p)
            pairs, cnt = sfr_downstream(p)
            if not pairs or not reach:
                continue
            up_e, n_e = [], 0
            for a, b in pairs:
                ra, rb = reach.get(a), reach.get(b)
                if ra is None or rb is None or ra["rtp"] is None or rb["rtp"] is None:
                    continue
                n_e += 1
                if rb["rtp"] - ra["rtp"] > UPHILL_TOL:
                    up_e.append((a, b, rb["rtp"] - ra["rtp"]))
            st = sfr_stage(m, p)
            up_s, n_s = [], 0
            if st is not None:
                for a, b in pairs:
                    if 1 <= a <= st.size and 1 <= b <= st.size:
                        sa, sb = st[a - 1], st[b - 1]
                        if not (np.isfinite(sa) and np.isfinite(sb)) or abs(sa) >= DRY or abs(sb) >= DRY:
                            continue
                        n_s += 1
                        if sb - sa > UPHILL_TOL:
                            up_s.append((a, b, sb - sa))
            # INFLOW at outlets
            bad_in = []
            for rows in A.period_rows(p.text, m.ws).values():
                for r in rows:
                    if len(r) >= 3 and r[1].upper() == "INFLOW":
                        try:
                            rno = int(r[0])
                        except ValueError:
                            continue
                        v = A._num(r[2])
                        u, d = cnt.get(rno, (0, 0))
                        if (v is None or v > 0) and d == 0 and u > 0:
                            bad_in.append(rno)
            fe = len(up_e) / n_e if n_e else 0.0
            fs = len(up_s) / n_s if n_s else 0.0
            rep.measure("sfr-direction", where, n_pairs=n_e, uphill_elev=len(up_e), uphill_stage=len(up_s),
                        n_stage=n_s, inflow_at_outlet=len(set(bad_in)))
            ex = lambda L: ", ".join(f"{a}->{b} (+{_g(d)})" for a, b, d in L[:4])  # noqa: E731
            if (n_e >= 3 and fe >= UPHILL_FAIL) or (n_s >= 3 and fs >= UPHILL_FAIL) or bad_in:
                txt = []
                if n_e and up_e:
                    txt.append(f"{len(up_e)} of {n_e} downstream connections run uphill by streambed elevation "
                               f"({ex(up_e)})")
                if n_s and up_s:
                    txt.append(f"{len(up_s)} of {n_s} by simulated stage ({ex(up_s)})")
                if bad_in:
                    txt.append(f"upstream INFLOW given to reach(es) {sorted(set(bad_in))[:5]}, which have upstream "
                               "reaches and no downstream one (an outlet: the inflow leaves at once)")
                rep.add("FAIL", "sfr-direction", where, "; ".join(txt) + ". In CONNECTIONDATA a POSITIVE number is "
                        "an UPSTREAM reach, a NEGATIVE one a DOWNSTREAM reach: the connections look reversed")
            elif up_s and len(up_s) >= 3 and fs >= STAGE_WARN:
                rep.add("WARN", "sfr-direction", where, f"{len(up_s)} of {n_s} downstream connections run uphill by "
                        f"simulated stage ({ex(up_s)}): water routed uphill; check the connection signs and RTP")
            elif up_e or up_s:
                rep.add("INFO", "sfr-direction", where, f"{len(up_e)} of {n_e} downstream connections rise in "
                        f"streambed elevation ({ex(up_e)}), {len(up_s)} of {n_s} in simulated stage ({ex(up_s)}): "
                        "local (a confluence of a shallow tributary, a bed step)")
            else:
                rep.add("INFO", "sfr-direction", where, f"{n_e} downstream connections run downhill")
        check_lak(rep, sim, m)


def lak_connections(gwf, p) -> list[dict]:
    g = gwf.grid
    nc = g.ncid() if g else 3
    out = []
    for r in p.text.rows("CONNECTIONDATA"):
        try:
            lake = int(r[0])
        except (ValueError, IndexError):
            continue
        if len(r) < 2 + nc + 4:
            continue
        node = g.node(r[2:2 + nc]) if g else None
        out.append({"lake": lake, "iconn": r[1], "node": node, "type": r[2 + nc].upper(),
                    "belev": A._num(r[4 + nc]), "telev": A._num(r[5 + nc])})
    return out


def check_lak(rep: Report, sim, m):
    lakes = m.pkgs("LAK6")
    if not lakes:
        return
    geo = PH.Geom(m)
    if not geo.ok:
        return
    idm = geo.idomain
    for p in lakes:
        where = f"{m.name}/{p.pname}"
        conns = lak_connections(m, p)
        bad = {"vert_active_above": [], "horiz_no_lake": [], "below_floor": [], "elev_outside": []}
        floor = {}
        for c in conns:
            n = c["node"]
            if n is None or not 0 <= n < geo.nodes:
                continue
            if c["type"] == "VERTICAL":
                floor[c["lake"]] = min(floor.get(c["lake"], np.inf), geo.top[n])
        nh = 0
        drawn = False                     # is the lake drawn as inactive cells next to / above its connections?
        for c in conns:
            n = c["node"]
            if n is None or not 0 <= n < geo.nodes:
                continue
            k, c2 = geo.layer(n), geo.node2d(n)
            if c["type"] == "VERTICAL" and k > 0 and idm[n - geo.ncpl] <= 0:
                drawn = True
            if c["type"].startswith("HORIZ") and any(idm[k * geo.ncpl + nb] <= 0 for nb in geo.nbr[c2]):
                drawn = True
        for c in conns:
            n = c["node"]
            if n is None or not 0 <= n < geo.nodes:
                continue
            k, c2 = geo.layer(n), geo.node2d(n)
            if c["type"] == "VERTICAL":
                if drawn and k > 0 and idm[n - geo.ncpl] > 0:
                    bad["vert_active_above"].append(n)
            elif c["type"].startswith("HORIZ"):
                nh += 1
                full = 4 if geo.kind == "DIS6" else 3
                edge = len(geo.nbr[c2]) < full                     # a lake beyond the grid edge is allowed
                if drawn and geo.kind != "DISU6" and not edge and not any(idm[k * geo.ncpl + nb] <= 0
                                                                          for nb in geo.nbr[c2]):
                    bad["horiz_no_lake"].append(n)
                fl = floor.get(c["lake"])
                if fl is not None and np.isfinite(fl) and geo.top[n] <= fl + ELEV_TOL:
                    bad["below_floor"].append(n)
                be, te = c["belev"], c["telev"]
                if be is not None and te is not None and not (be == 0 and te == 0) and te > be:
                    if te < geo.bot[n] - ELEV_TOL or be > geo.top[n] + ELEV_TOL:
                        bad["elev_outside"].append(n)
        rep.measure("lak-connections", where, n=len(conns), **{k: len(v) for k, v in bad.items()})
        msgs = []
        cid = lambda L: ", ".join(str(x + 1) for x in L[:5])  # noqa: E731
        if bad["vert_active_above"]:
            msgs.append(f"{len(bad['vert_active_above'])} VERTICAL connection(s) lie below an ACTIVE cell (nodes "
                        f"{cid(bad['vert_active_above'])}): the lake bottom should be the top of the cell under the "
                        "inactive lake cells")
        if bad["horiz_no_lake"]:
            msgs.append(f"{len(bad['horiz_no_lake'])} HORIZONTAL connection(s) have no inactive (lake) neighbour in "
                        f"their layer (nodes {cid(bad['horiz_no_lake'])}): they face aquifer, not the lake")
        if bad["below_floor"]:
            msgs.append(f"{len(bad['below_floor'])} HORIZONTAL connection(s) lie wholly below the lake floor "
                        f"(nodes {cid(bad['below_floor'])}): the lake reaches one layer too deep?")
        if bad["elev_outside"]:
            msgs.append(f"{len(bad['elev_outside'])} HORIZONTAL connection(s) give BELEV/TELEV outside their cell "
                        f"(nodes {cid(bad['elev_outside'])})")
        if msgs:
            rep.add("WARN", "lak-connections", where, "; ".join(msgs))
        else:
            rep.add("INFO", "lak-connections", where, f"{len(conns)} lake connections consistent with the inactive "
                    "lake cells")
    check_mvr(rep, sim, m)


def check_mvr(rep: Report, sim, m):
    mv = m.pkg("MVR6")
    if mv is None:
        return
    pk = {p.pname.upper(): p for p in m.packages}
    elev = {}

    def feat_elev(pname: str, fid: int, provider: bool):
        p = pk.get(pname.upper())
        if p is None:
            return None
        if p.ftype == "SFR6":
            key = ("SFR", pname)
            if key not in elev:
                elev[key] = sfr_reaches(m, p)
            r = elev[key].get(fid)
            return None if r is None else r["rtp"]
        if p.ftype == "LAK6":
            if provider:
                for r in p.text.rows("OUTLETS"):
                    try:
                        if int(r[0]) == fid and len(r) >= 5:
                            return A._num(r[4])
                    except ValueError:
                        continue
                return None
            geo = PH.Geom(m)
            tops = [geo.top[c["node"]] for c in lak_connections(m, p) if c["lake"] == fid and c["node"] is not None
                    and c["type"] == "VERTICAL"]
            return min(tops) if tops else None
        return None

    bad, n = [], 0
    for rows in A.period_rows(mv.text, m.ws).values():
        for r in rows:
            if len(r) < 6:
                continue
            try:
                a, ia, b, ib = r[0], int(r[1]), r[2], int(r[3])
            except ValueError:
                continue
            ea, eb = feat_elev(a, ia, True), feat_elev(b, ib, False)
            if ea is None or eb is None:
                continue
            n += 1
            if eb - ea > 0.1:
                bad.append(f"{a} {ia} ({_g(ea)}) -> {b} {ib} ({_g(eb)})")
    if n:
        rep.measure("mvr-direction", m.name, n=n, uphill=len(bad))
    if bad:
        rep.add("WARN", "lak-connections", f"{m.name}/{mv.pname}",
                f"{len(bad)} of {n} mover transfers between streams / lakes run uphill: {'; '.join(bad[:3])}")


# ================================================================================================
# 3. stress cells: CHD overlap, dry cells, elevations in another layer
# ================================================================================================
def _rows_all(m, p) -> list:
    out = []
    for rows in A.period_rows(p.text, m.ws).values():
        out += rows
    return out


def check_cells(rep: Report, sim):
    nper = PH.nper_of(sim)
    for m in sim.models.values():
        if m.mtype != "GWF6":
            continue
        geo = PH.Geom(m)
        if not geo.ok:
            continue
        idm = geo.idomain
        chd = set()
        for p in m.pkgs("CHD6"):
            for r in _rows_all(m, p):
                n, _ = PH.cellnode(m, r)
                if n is not None:
                    chd.add(n)
        # WEL in CHD cells
        for p in m.pkgs("WEL6"):
            hits = set()
            for r in _rows_all(m, p):
                n, nc = PH.cellnode(m, r)
                v = A._num(r[nc]) if n is not None and len(r) > nc else None
                if n in chd and (v is None or v < 0):
                    hits.add(n)
            if hits:
                rep.add("WARN", "cells", f"{m.name}/{p.pname}",
                        f"{len(hits)} extraction well cell(s) are also CHD cells (nodes {', '.join(str(x + 1) for x in sorted(hits)[:5])}): "
                        "the fixed head supplies the pumped water, the well causes no drawdown and its water is "
                        "booked to the CHD. Move the well off the boundary or the boundary off the well")
            rep.measure("cells-wel-chd", f"{m.name}/{p.pname}", n=len(hits))
        # elevations against the cell
        ict = None
        npf = m.pkg("NPF6")
        if npf is not None:
            ict = PH.arr_n(npf, "icelltype", geo.nodes, m.ws, geo.nlay)

        def other_layer(n, z, below_ok=False):
            """'above' / 'below' when elevation z is outside cell n and an active cell exists on that side."""
            k, c2 = geo.layer(n), geo.node2d(n)
            if z > geo.top[n] + ELEV_TOL and k > 0 and idm[n - geo.ncpl] > 0:
                return "above"
            if z < geo.bot[n] - ELEV_TOL and k < geo.nlay - 1 and idm[n + geo.ncpl] > 0 and not below_ok:
                return "below"
            return None

        for p in m.pkgs("DRN6", "RIV6", "CHD6"):
            bad, n_rows = [], 0
            names = p.text.aux()
            dep = (p.text.options().get("AUXDEPTHNAME") or [None])[0]
            jd = names.index(dep.upper()) if dep and dep.upper() in names else None
            surf = []
            for r in _rows_all(m, p):
                n, nc = PH.cellnode(m, r)
                if n is None or len(r) <= nc:
                    continue
                n_rows += 1
                if p.ftype == "DRN6":
                    z = A._num(r[nc])
                    if z is None:
                        continue
                    side = other_layer(n, z)
                    if side:
                        bad.append((n, z, side))
                    if jd is not None and len(r) > nc + 2 + jd and geo.layer(n) == 0:
                        d = A._num(r[nc + 2 + jd])
                        if d is not None and z + max(d, 0.0) > geo.top[n] + ELEV_TOL:
                            surf.append((n, z, d))
                elif p.ftype == "RIV6":
                    rb = A._num(r[nc + 2]) if len(r) > nc + 2 else None
                    if rb is None:
                        continue
                    side = other_layer(n, rb)
                    if side == "below":
                        bad.append((n, rb, side))
                elif p.ftype == "CHD6":
                    h = A._num(r[nc])
                    if h is None:
                        continue
                    conv = ict is None or ict[n] != 0
                    if conv and h < geo.bot[n] - ELEV_TOL:
                        bad.append((n, h, "below"))
            what = {"DRN6": "drain elevation", "RIV6": "river bottom", "CHD6": "specified head"}[p.ftype]
            rep.measure("cells-elev", f"{m.name}/{p.pname}", n=n_rows, bad=len({b[0] for b in bad}),
                        surf=len(surf))
            if bad:
                ex = "; ".join(f"node {n + 1} (layer {geo.layer(n) + 1}): {_g(z, 5)} {side} the cell "
                               f"[{_g(geo.bot[n], 5)}, {_g(geo.top[n], 5)}]" for n, z, side in bad[:3])
                tail = (" (a convertible cell whose head is fixed below its bottom is dry)" if p.ftype == "CHD6"
                        else ", with an active cell there: the feature sits in another layer than its cell")
                rep.add("WARN", "cells", f"{m.name}/{p.pname}",
                        f"{len({b[0] for b in bad})} of {n_rows} rows put the {what} outside their cell: {ex}{tail}")
            if surf:
                n, z, d = surf[0]
                rep.add("WARN", "cells", f"{m.name}/{p.pname}",
                        f"{len(surf)} drain(s) in layer 1 reach full conductance at ELEV + DDRN = {_g(z + d, 5)}, "
                        f"above the land surface {_g(geo.top[n], 5)} (node {n + 1}): seepage starts at "
                        f"{_g(z, 5)}. If the request puts the drain (seepage) depth BELOW land surface, set ELEV "
                        "lower (or DDRN negative)")
        for p in m.pkgs("SFR6"):
            reach = sfr_reaches(m, p)
            bad = []
            for rno, r in reach.items():
                n = r["node"]
                if n is None or r["rtp"] is None:
                    continue
                bed_bot = r["rtp"] - (r["rbth"] or 0.0)
                side = other_layer(n, bed_bot) if bed_bot > geo.top[n] else (      # whole bed above the cell
                    other_layer(n, r["rtp"]) if r["rtp"] < geo.bot[n] else None)     # whole bed below it
                if side:
                    bad.append((rno, n, r["rtp"], side))
            rep.measure("cells-elev", f"{m.name}/{p.pname}", n=len(reach), bad=len(bad))
            if bad:
                ex = "; ".join(f"reach {rno} RTP {_g(z, 5)} {side} cell {n + 1} [{_g(geo.bot[n], 5)}, "
                               f"{_g(geo.top[n], 5)}]" for rno, n, z, side in bad[:3])
                rep.add("WARN", "cells", f"{m.name}/{p.pname}",
                        f"{len(bad)} of {len(reach)} reaches have their streambed in another layer than their cell "
                        f"(with an active cell there): {ex}")
        for p in m.pkgs("MAW6"):
            cond = {}
            for r in p.text.rows("PACKAGEDATA"):
                if len(r) >= 5:
                    cond[r[0]] = r[4].upper()
            nc = m.grid.ncid()
            bad, n_c = [], 0
            for r in p.text.rows("CONNECTIONDATA"):
                if len(r) < 2 + nc + 2:
                    continue
                n = m.grid.node(r[2:2 + nc])
                st, sb = A._num(r[2 + nc]), A._num(r[3 + nc])
                if n is None or st is None or sb is None:
                    continue
                n_c += 1
                trivial = (st == sb) or (st == 0 and sb == 0)
                if trivial:
                    continue
                if sb > geo.top[n] + ELEV_TOL or st < geo.bot[n] - ELEV_TOL:
                    bad.append((r[0], n, st, sb))
            rep.measure("cells-elev", f"{m.name}/{p.pname}", n=n_c, bad=len(bad))
            if bad:
                ex = "; ".join(f"well {w} screen {_g(sb, 5)}..{_g(st, 5)} vs cell {n + 1} (layer {geo.layer(n) + 1}) "
                               f"[{_g(geo.bot[n], 5)}, {_g(geo.top[n], 5)}]" for w, n, st, sb in bad[:3])
                rep.add("WARN", "cells", f"{m.name}/{p.pname}",
                        f"{len(bad)} MAW connection(s) state a screen that does not reach their cell: {ex}. The "
                        "screen elevations put the well in another layer (THIEM / SKIN / CUMULATIVE ignore them: "
                        "the connection opens the whole cell)")
        # stresses in dry cells at period ends
        f, _ = PH.dv_file(m)
        hf = PH.open_dv(f, "HEAD") if f is not None else None
        if hf is None:
            continue
        times = PH.saved_times(hf)
        ends = {}
        for t, ks, kp in times:
            ends[kp] = (ks, kp)
        dry_hits = {}
        for kp, (ks, _) in list(ends.items())[-6:]:
            h = PH.read_field(hf, ks, kp, geo.nodes)
            if h is None:
                continue
            dry = (np.abs(h) >= DRY) & (idm > 0)
            if not dry.any():
                continue
            for p in m.pkgs("WEL6", "RCH6", "GHB6", "RIV6", "DRN6"):
                if "READASARRAYS" in p.text.options():
                    continue
                rows = PH.period_lists(p, m.ws, nper).get(kp, [])
                nd = [PH.cellnode(m, r)[0] for r in rows]
                hit = [n for n in nd if n is not None and dry[n]]
                if hit:
                    dry_hits.setdefault(p.pname, set()).update(hit)
        for pn, s in dry_hits.items():
            rep.add("INFO", "cells", f"{m.name}/{pn}", f"{len(s)} stress cell(s) dry at a saved period end (nodes "
                    f"{', '.join(str(x + 1) for x in sorted(s)[:5])}): the stress does not act there (see physics "
                    "balance-applied)")


# ================================================================================================
# 4. species names
# ================================================================================================
SPECIES = {
    "no3": "nitrate", "nitrate": "nitrate", "no3n": "nitrate", "nh4": "ammonium", "ammonium": "ammonium",
    "nh3": "ammonium", "cl": "chloride", "chloride": "chloride", "salt": "salt", "salinity": "salt", "tds": "salt",
    "nacl": "salt", "na": "sodium", "sodium": "sodium", "so4": "sulfate", "sulfate": "sulfate", "tce": "tce",
    "pce": "pce", "dce": "dce", "vc": "vc", "benzene": "benzene", "btex": "btex", "mtbe": "mtbe", "tracer": "tracer",
    "bromide": "bromide", "br": "bromide", "tritium": "tritium", "h3": "tritium", "age": "age", "heat": "heat",
    "temp": "heat", "temperature": "heat", "u": "uranium", "uranium": "uranium", "cr": "chromium",
    "chromium": "chromium", "as": "arsenic", "arsenic": "arsenic", "pfas": "pfas", "pfoa": "pfoa", "pfos": "pfos",
    "o2": "oxygen", "oxygen": "oxygen", "doc": "doc", "fe": "iron", "iron": "iron", "parent": "parent",
    "daughter": "daughter", "mcpp": "mcpp", "atrazine": "atrazine", "nitrogen": "nitrogen", "boron": "boron",
    "b": "boron", "sr": "strontium", "cs": "cesium", "i": "iodine", "co2": "co2", "ch4": "methane",
}


def species_of(t, sim_dir: Path) -> tuple:
    """(species name or None, the words it came from)."""
    words = []
    f, _ = PH.dv_file(t)
    for src in (t.name, sim_dir.name, f.stem if f is not None else ""):
        words += [w for w in re.split(r"[^a-z0-9]+", src.lower()) if w]
        words += re.findall(r"(no3|nh4|nh3|tce|pce|dce|cl|so4|nacl)", src.lower())
    for w in words:
        if w in SPECIES:
            return SPECIES[w], words
    return None, words


def species_entries(sim, sim_dir: Path) -> list[dict]:
    """One entry per (transport model, flow package with an SSM aux): species, aux, {node: value}."""
    out = []
    nper = PH.nper_of(sim)
    for t in sim.models.values():
        if t.mtype not in ("GWT6", "GWE6"):
            continue
        gwf, _ = PH.flow_model_of(sim, t)
        sp, words = species_of(t, sim_dir)
        ent = A._ssm_entries(t)
        for pn, (kind, aux) in ent.items():
            vals = {}
            if gwf is not None and kind.startswith("SSM") and aux:
                p = next((x for x in gwf.packages if x.pname.upper() == pn), None)
                if p is not None:
                    for k in range(1, nper + 1):
                        for n, v in aux_by_node(gwf, p, aux, k).items():
                            vals[(k, n)] = v
                    ftype = p.ftype
                else:
                    ftype = "?"
            else:
                ftype = "?"
            out.append({"sim": sim_dir, "model": t.name, "mtype": t.mtype, "species": sp, "words": words,
                        "pkg": pn, "ftype": ftype, "aux": aux, "kind": kind, "vals": vals})
        for p in t.pkgs("SRC6", "CNC6"):
            vals = {}
            for k, rows in PH.period_lists(p, t.ws, nper).items():
                for r in rows:
                    n, nc = PH.cellnode(t, r)
                    if n is not None and len(r) > nc:
                        v = A._num(r[nc])
                        if v is not None:
                            vals[(k, n)] = v
            out.append({"sim": sim_dir, "model": t.name, "mtype": t.mtype, "species": sp, "words": words,
                        "pkg": p.pname, "ftype": p.ftype, "aux": None, "kind": p.ftype[:-1], "vals": vals})
    return out


def check_species(rep: Report, entries: list[dict]):
    trans = {}
    for e in entries:
        if e["mtype"] == "GWT6":
            trans.setdefault((str(e["sim"]), e["model"]), e["species"])
    named = {sp for sp in trans.values() if sp}
    # 1. aux named after another species
    for e in entries:
        if e["mtype"] != "GWT6" or not e["aux"]:
            continue
        a = SPECIES.get(re.sub(r"[^a-z0-9]", "", e["aux"].lower()))
        if a and e["species"] and a != e["species"] and a in named:
            rep.add("WARN", "species", f"{Path(e['sim']).name}/{e['model']}",
                    f"SSM takes {e['pkg']}'s auxiliary '{e['aux']}' (species {a}) into model '{e['model']}' "
                    f"(species {e['species']}): the value of one species given to another?")
    # 2. the same non-zero values into two species through the same cells
    by = {}
    for e in entries:
        if e["mtype"] != "GWT6" or not e["vals"]:
            continue
        cells = frozenset(n for (k, n) in e["vals"])
        by.setdefault((e["ftype"], cells), []).append(e)
    flagged = set()
    for (ftype, cells), es in by.items():
        for i in range(len(es)):
            for j in range(i + 1, len(es)):
                a, b = es[i], es[j]
                if (str(a["sim"]), a["model"]) == (str(b["sim"]), b["model"]):
                    continue
                sa, sb = a["species"], b["species"]
                if not sa or not sb or sa == sb:
                    continue
                va = np.array([a["vals"][k] for k in sorted(a["vals"]) if k in b["vals"]], float)
                vb = np.array([b["vals"][k] for k in sorted(a["vals"]) if k in b["vals"]], float)
                if va.size == 0 or not np.all(np.isfinite(va)) or not np.any(va != 0):
                    continue
                if np.allclose(va, vb, rtol=1e-9, atol=0):
                    key = tuple(sorted([(str(a["sim"]), a["model"]), (str(b["sim"]), b["model"])]))
                    if key in flagged:
                        continue
                    flagged.add(key)
                    rep.add("WARN", "species", f"{Path(a['sim']).name}/{a['model']}",
                            f"{a['pkg']} brings the same {_vals_str(va)} into '{a['model']}' ({Path(a['sim']).name}, "
                            f"species {sa}) and through {b['pkg']} into '{b['model']}' ({Path(b['sim']).name}, "
                            f"species {sb}), in the same {len(cells)} cell(s): does the request give this value to "
                            "both species?")
    rep.measure("species", "ws", n_models=len(trans), named=len(named), flagged=len(flagged))


# ================================================================================================
# driver
# ================================================================================================
def check_sim(sim_dir: Path, rerun: bool = True, budget_s: float = 120.0, cache: dict | None = None):
    rep = Report()
    sim_dir = Path(sim_dir)
    cache = {} if cache is None else cache
    try:
        sim = A.load_sim(sim_dir)
    except Exception as e:  # noqa: BLE001
        rep.add("SKIP", "placement", sim_dir.name, f"simulation not read: {e}")
        return rep, None
    for name, fn in (("inflow", lambda r, s: check_inflow(r, s, sim_dir, rerun, budget_s, cache)),
                     ("sfr", check_sfr), ("cells", check_cells)):
        t0 = time.time()
        try:
            fn(rep, sim)
        except Exception as e:  # noqa: BLE001
            rep.add("SKIP", name, sim_dir.name, f"check stopped: {type(e).__name__}: {e}")
        rep.measure("_time", name, seconds=round(time.time() - t0, 3))
    return rep, sim


def check_ws(ws: Path, max_sims: int = 4, all_sims: bool = False, rerun: bool = True, budget_s: float = 120.0,
             sims: list | None = None) -> dict:
    ws = Path(ws).resolve()
    note = ""
    if sims is None:
        sims, note = PH.pick_sims(ws, max_sims, all_sims)
    out, worst, entries = [], "ok", []
    t_start = time.time()
    for s in sims:
        t0 = time.time()
        left = max(budget_s - (time.time() - t_start), 5.0)
        rep, sim = check_sim(s, rerun, left)
        if sim is not None:
            try:
                entries += species_entries(sim, s)
            except Exception as e:  # noqa: BLE001
                rep.add("SKIP", "species", s.name, f"species not read: {e}")
        lines = rep.text_lines()
        lv = PH.level(lines)
        worst = "FAIL" if "FAIL" in (worst, lv) else ("WARN" if "WARN" in (worst, lv) else worst)
        out.append({"sim": str(s.relative_to(ws)) if s != ws else ".", "lines": lines, "measures": rep.measures,
                    "seconds": round(time.time() - t0, 3)})
    sp = Report()
    try:
        check_species(sp, entries)
    except Exception as e:  # noqa: BLE001
        sp.add("SKIP", "species", ws.name, f"check stopped: {e}")
    lines = sp.text_lines()
    if lines or sp.measures:
        lv = PH.level(lines)
        worst = "FAIL" if "FAIL" in (worst, lv) else ("WARN" if "WARN" in (worst, lv) else worst)
        out.append({"sim": "(workspace)", "lines": lines, "measures": sp.measures, "seconds": 0.0})
    return {"level": worst, "note": note, "sims": out}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ws", type=Path)
    ap.add_argument("--sim", type=Path, action="append", default=[])
    ap.add_argument("--max-sims", type=int, default=4)
    ap.add_argument("--all-sims", action="store_true")
    ap.add_argument("--no-rerun", action="store_true", help="do not rerun the flow model without extraction")
    ap.add_argument("--budget-s", type=float, default=120.0, help="seconds for the reruns of this call")
    ap.add_argument("--json", type=Path)
    ap.add_argument("--no-info", action="store_true")
    a = ap.parse_args(argv)
    ws = a.ws.resolve()
    r = check_ws(ws, a.max_sims, a.all_sims, not a.no_rerun, a.budget_s,
                 sims=[s.resolve() for s in a.sim] or None)
    if r["note"]:
        print(f"placement: {r['note']}")
    for s in r["sims"]:
        print(f"== {s['sim']}")
        for l in s["lines"]:
            if a.no_info and l.startswith("[INFO]"):
                continue
            print(l)
    print(f"placement: {len(r['sims'])} part(s) -> {r['level'].upper() if r['level'] != 'ok' else 'PASS'}")
    if a.json:
        a.json.write_text(json.dumps(r, indent=1, default=float))
    return 1 if r["level"] == "FAIL" else 0


if __name__ == "__main__":
    sys.exit(main())

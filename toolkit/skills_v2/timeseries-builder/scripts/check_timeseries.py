"""Post-run checks for time-varying MF6 input: TS, TAS, ATS and SPC/SPCA. Exit code 1 if any check fails.

Usage:
  python check_timeseries.py WS [--gwf gwf] [--gwt GWT] [--tol 0.01] [--budget-tol 1]
                                [--report-times T [T ...]] [--courant 1.0]
                                [--ref REFWS [--ref-tol 0.5] [--tmin 0.1]]

Needs OC saverecord BUDGET ALL (and HEAD ALL) and printrecord BUDGET ALL in every model, as in
reference/timeseries_template.py. Grids: DIS (DISV/DISU: the TS checks run, Courant is skipped).

Checks:
  1. mfsim.lst reports Normal termination (prints the ERROR REPORT block if not)
  2. worst PERCENT DISCREPANCY <= --budget-tol over every model budget table (GWF and GWT .lst)
  3. coverage: every TS / TAS series starts at or before t = 0 and ends at or after the end of the
     simulation (MF6 stops otherwise; TS times are simulation times, not period-relative)
  4. applied value = MF6 semantics, every saved step, for rows linked to a TS (WEL q, RCH, CHD head)
     and RCHA cells linked to a TAS: STEPWISE / LINEAR = time average over the step, LINEAREND = value at
     the end of the step (x sfac)
  5. integral check: volume pumped (WEL) / recharged (RCH, RCHA) over [0, t_end] from the budget
     (mf6_read.budget_term) = exact integral of the series; FAIL above --tol % (LINEAREND fails this)
     CHD/RIV/GHB/DRN heads and stages: WARN when LINEAR/STEPWISE (step average, lags the series)
  6. SPC / SPCA / aux concentrations (GWT SSM): every inflow row of the flow package has a concentration
     (SPC rows are numbered by flow-package ROW; a missing row enters at C = 0), the SSM mass of every
     step = Q x C(step), and the injected mass over [0, t_end] = exact integral of Q*C (FAIL above --tol %;
     WARN only when Q is itself a time series: MF6 multiplies the two step averages)
  7. ATS: one ATS row per period (WARN otherwise: the period runs its fixed nstp), steps per period,
     retries, dt pinned at dtmin (WARN: the solver struggled, outer_maximum too small), GWF and GWT
     saved times identical, and with GWT: max Courant number <= max(--courant, ADV ATS_PERCEL) (FAIL:
     no ATS_PERCEL, so ATS does not see the transport Courant number, or a period without an ATS row)
  8. --report-times: every requested time is a saved time of the head (and concentration) file
     (otherwise value_at() silently returns the nearest saved time)
  9. --ref REFWS: heads at every saved time vs a fixed-step reference run (interpolated in time), max
     |dh| <= --ref-tol % of the reference head range, t >= --tmin
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent))                     # tools_timeseries
sys.path.insert(0, str(HERE.parents[1] / "tools"))       # mf6_read
import tools_timeseries as TS                            # noqa: E402

MAIN_COLS = {"WEL6": ["Q"], "CHD6": ["HEAD"], "RCH6": ["RECHARGE"], "RIV6": ["STAGE", "COND", "RBOT"],
             "GHB6": ["BHEAD", "COND"], "DRN6": ["ELEV", "COND"], "EVT6": ["SURFACE", "RATE", "DEPTH"]}
CBC_TEXT = {"WEL6": "WEL", "CHD6": "CHD", "RCH6": "RCH", "RIV6": "RIV", "GHB6": "GHB", "DRN6": "DRN",
            "EVT6": "EVT"}
STATE = {("CHD6", "HEAD"), ("RIV6", "STAGE"), ("RIV6", "RBOT"), ("GHB6", "BHEAD"), ("DRN6", "ELEV"),
         ("EVT6", "SURFACE")}
RES: list = []


def out(tag, name, info=""):
    RES.append(tag)
    print(f"[{tag}] {name} {info}".rstrip())


def isnum(s):
    try:
        float(s)
        return True
    except ValueError:
        return False


# ------------------------------------------------------------------------------------------ layout
def models(ws: Path):
    """{name_upper: (mtype, name, [(ftype, Path, pname)])}"""
    res = {}
    for name, _, body in TS._blocks(ws / "mfsim.nam"):
        if name != "MODELS":
            continue
        for r in body:
            mtype, mfile = r[0].upper(), r[1]
            mname = r[2] if len(r) > 2 else Path(mfile).stem
            pk, cnt = [], {}
            for bn, _, b2 in TS._blocks(ws / mfile):
                if bn != "PACKAGES":
                    continue
                for p in b2:
                    ft = p[0].upper()
                    cnt[ft] = cnt.get(ft, 0) + 1
                    pn = p[2] if len(p) > 2 else f"{ft[:-1]}-{cnt[ft]}"
                    pk.append((ft, ws / p[1], pn.upper()))
            res[mname.upper()] = (mtype, mname, pk)
    return res


def grid_dims(pk):
    for ft, f, _ in pk:
        if ft in ("DIS6", "DISV6", "DISU6"):
            d = {}
            for bn, _, body in TS._blocks(f):
                if bn == "DIMENSIONS":
                    for r in body:
                        d[r[0].upper()] = int(r[1])
            if ft == "DIS6":
                return ft, (d["NLAY"], d["NROW"], d["NCOL"]), d["NROW"] * d["NCOL"]
            if ft == "DISV6":
                return ft, (d["NLAY"], d["NCPL"]), d["NCPL"]
            return ft, (d["NODES"],), d["NODES"]
    raise ValueError("no DIS/DISV/DISU package")


def node_of(cellid, shape):
    c = [int(x) for x in cellid]                      # MF6 files: 1-based
    if len(shape) == 3:
        return (c[0] - 1) * shape[1] * shape[2] + (c[1] - 1) * shape[2] + c[2]
    if len(shape) == 2:
        return (c[0] - 1) * shape[1] + c[1]
    return c[0]


def cbc_open(path):
    import flopy
    try:
        return flopy.utils.CellBudgetFile(str(path), precision="double")
    except Exception:            # noqa: BLE001
        return flopy.utils.CellBudgetFile(str(path))


def cbc_records(cbc, text, pname=None):
    """{(kper, kstp): data} (1-based) of one record text (and paknam2 = pname)."""
    outd = {}
    for i, r in enumerate(cbc.recordarray):
        if r["text"].decode().strip().upper() != text.upper():
            continue
        if pname is not None and r["paknam2"].decode().strip().upper() != pname.upper():
            continue
        outd[(int(r["kper"]), int(r["kstp"]))] = cbc.get_record(i)
    return outd


def load_series(pkgfile, ncpl):
    o = TS.package_options(pkgfile)
    ts, tas = {}, {}
    for f in o["TS6"]:
        ts.update({k: (v, pkgfile.parent / f) for k, v in TS.read_ts(pkgfile.parent / f).items()})
    for f in o["TAS6"]:
        s = TS.read_tas(pkgfile.parent / f, ncpl)
        tas[s.name.upper()] = (s, pkgfile.parent / f)
    return o, ts, tas


# ------------------------------------------------------------------------------------------ checks
def check_termination(ws):
    lst = ws / "mfsim.lst"
    if not lst.exists():
        out("FAIL", "normal termination", "(no mfsim.lst: the simulation was not run)")
        return False
    txt = lst.read_text(errors="replace")
    if "Normal termination" in txt:
        out("PASS", "normal termination")
        return True
    i = txt.find("ERROR REPORT:")
    rep = " ".join(l.strip() for l in txt[i:].splitlines()[1:8] if l.strip()) if i >= 0 else "(none printed)"
    out("FAIL", "normal termination", "ERROR REPORT: " + rep[:400])
    return False


def check_discrepancy(ws, mods, tol):
    """Worst rate PERCENT DISCREPANCY of the model-level tables (VOLUME / MASS), each table judged against the run's
    flow (mf6_read.lst_balance, v2.6.3): 100 |IN - OUT| / max(own flow, 1e-3 x the run's peak or mean flow), so a
    recession-tail table at 1.5e-6 of the storm peak no longer fails on round-off; MF6's own percent wherever the
    table carries at least 1e-3 of the run's flow. Also the cumulative column of the last table."""
    import mf6_read as R
    for key, (mtype, mname, pk) in mods.items():
        lst = ws / f"{mname}.lst"
        if not lst.exists():
            continue
        b = R.lst_balance(lst, kinds=("VOLUME", "MASS"))
        if b is None:
            out("SKIP", f"{mname} budget discrepancy", "no budget table printed (OC printrecord BUDGET ALL)")
            continue
        w = max(b["worst"], abs(b["cum_pct"]))
        out("PASS" if w <= tol else "FAIL", f"{mname} worst percent discrepancy <= {tol:g} %",
            f"{w:.3g} % over {b['n']} tables (cumulative {b['cum_pct']:.3g} %"
            + (f"; {b['low']} tables with < 1e-3 of the run's flow judged against it, printed max "
               f"{b['worst_raw']:.3g} %" if b["low"] else "") + ")")


def check_coverage(ws, mods, tend):
    seen = set()
    for key, (mtype, mname, pk) in mods.items():
        try:
            _, _, ncpl = grid_dims(pk)
        except ValueError:
            continue
        files = [f for ft, f, _ in pk]
        if mtype == "GWT6":
            files += spc_files(ws, pk)
        for f in files:
            if not f.exists():
                continue
            try:
                o, ts, tas = load_series(f, ncpl)
            except Exception as e:      # noqa: BLE001
                out("FAIL", f"time series of {f.name} readable", str(e)[:200])
                continue
            for name, (s, src) in list(ts.items()) + list(tas.items()):
                if (src, name) in seen:
                    continue
                seen.add((src, name))
                tol = TS.TIME_TOL * max(1.0, tend)
                ok = s.t_first <= tol and s.t_last >= tend - tol
                out("PASS" if ok else "FAIL", f"{src.name} series {s.name} ({s.method}, sfac {s.sfac:g}) covers "
                    f"[0, {tend:g}]", f"series times [{s.t_first:g}, {s.t_last:g}]" + (
                        "" if ok else "  (TS times are SIMULATION times from 0; MF6 stops outside them: P13)"))


def spc_files(ws, gwt_pk):
    res = []
    for ft, f, _ in gwt_pk:
        if ft == "SSM6" and f.exists():
            for bn, _, body in TS._blocks(f):
                if bn == "FILEINPUT":
                    for r in body:
                        if len(r) >= 4:
                            res.append(ws / r[3])
    return res


def rows_by_period(pkgfile, nper):
    """[rows in force] for kper 1..nper (MF6 carries blocks forward)."""
    b = TS.period_blocks(pkgfile)
    res, cur = [], []
    for k in range(1, nper + 1):
        if k in b:
            cur = b[k]
        res.append(cur)
    return res


def list_links(ft, pkgfile, o, ts, nper, ncid):
    """[(kper, row index, column name, Series)] for every main/aux column filled by a TS name."""
    cols = MAIN_COLS.get(ft, []) + o["AUXILIARY"]
    res = []
    for k, rows in enumerate(rows_by_period(pkgfile, nper), start=1):
        for i, r in enumerate(rows):
            vals = r[ncid:]
            for j, v in enumerate(vals[:len(cols)]):
                if not isnum(v):
                    s = ts.get(v.upper())
                    if s is not None:
                        res.append((k, i, cols[j], s[0]))
    return res


def check_list_package(ws, mname, ft, pkgfile, pname, shape, steps, cbc, hds, tend, tol, nper):
    o, ts, _ = load_series(pkgfile, 1)
    if not ts:
        return
    ncid = len(shape)
    links = list_links(ft, pkgfile, o, ts, nper, ncid)
    if not links:
        return
    text = CBC_TEXT.get(ft, ft[:-1])
    rows_per = rows_by_period(pkgfile, nper)
    recs = cbc_records(cbc, text, pname) if cbc is not None else {}
    import mf6_read as R
    # group links by row (assumes the same row keeps its TS through the periods)
    by_col = {}
    for k, i, col, s in links:
        by_col.setdefault((i, col, s.name.upper()), []).append(k)
    for (i, col, sname), kpers in by_col.items():
        if col in o["AUXILIARY"]:
            continue                      # aux concentrations: checked with the GWT SSM (check_ssm)
        s = ts[sname][0]
        node = node_of(rows_per[kpers[0] - 1][i][:ncid], shape)
        what = f"{pname} row {i + 1} {col} = TS {s.name} ({s.method}, sfac {s.sfac:g})"
        if (ft, col) in STATE:
            # heads / stages: value at the end of the step is what the implicit solution represents
            lag = max(abs(float(TS.step_value(s, t0, t1)) - float(TS.value_at(s, t1)))
                      for kp, ks, t0, t1 in steps if kp in kpers) if steps else 0.0
            if ft == "CHD6" and hds is not None:
                diffs = []
                for kp, ks, t0, t1 in steps:
                    if kp not in kpers:
                        continue
                    h = hds.get_data(totim=t1).ravel()[node - 1]
                    diffs.append(abs(float(h) - float(TS.step_value(s, t0, t1))))
                if diffs:
                    d = max(diffs)
                    out("PASS" if d <= 1e-6 * max(1.0, abs(float(s.values.max()))) else "FAIL",
                        f"{what}: CHD cell head = MF6 step value", f"max diff {d:.2e} m over {len(diffs)} steps")
            if s.method != "LINEAREND" and lag > 1e-9:
                out("WARN", f"{what}: a {col.lower()} is a state",
                    f"{s.method} applies the step AVERAGE: up to {lag:.4g} from the series at the end of the step; "
                    "use LINEAREND for heads and stages (P2)")
            continue
        if ft not in ("WEL6", "RCH6") or col not in ("Q", "RECHARGE") or cbc is None:
            out("SKIP", f"{what}: not checked", "only WEL q, RCH recharge, CHD head are compared with the output")
            continue
        area = 1.0
        if ft == "RCH6":
            area = cell_area(ws, mname, node)
        worst, nstep, missing = 0.0, 0, 0
        for kp, ks, t0, t1 in steps:
            if kp not in kpers:
                continue
            d = recs.get((kp, ks))
            if d is None:
                missing += 1
                continue
            sel = np.asarray(d["node"]) == node
            if not sel.any():
                continue
            q = np.asarray(d["q"], float)[sel]
            q = q[min(i, q.size - 1)] if q.size > 1 else q[0]
            exp = float(TS.step_value(s, t0, t1)) * area
            worst = max(worst, abs(q - exp) / max(abs(exp), 1e-12) if abs(exp) > 1e-12 else abs(q))
            nstep += 1
        if missing:
            out("SKIP", f"{what}: budget saved every step", f"{missing} steps missing (OC saverecord BUDGET ALL)")
        if nstep:
            out("PASS" if worst <= 1e-6 else "FAIL", f"{what}: applied rate = MF6 step value",
                f"max rel. diff {worst:.2g} over {nstep} steps" + ("" if worst <= 1e-6 else
                                                                   "  (rate reduced: dry cell / auto_flow_reduce?)"))
        t0s = min(t0 for kp, ks, t0, t1 in steps if kp in kpers)
        t1s = max(t1 for kp, ks, t0, t1 in steps if kp in kpers)
        try:
            vb = R.budget_term(cbc.filename, text, t0s, t1s, package=pname, node=node)
        except Exception as e:          # noqa: BLE001
            out("SKIP", f"{what}: integral check", f"budget_term failed: {e}")
            continue
        ve = float(TS.series_integral(s, t0s, t1s)) * area
        err = 100 * (vb - ve) / ve if abs(ve) > 1e-12 else 0.0
        hint = ""
        if abs(err) > tol and s.method == "LINEAREND":
            hint = "  (LINEAREND applies the END-of-step value to the whole step; use LINEAR or STEPWISE for rates: P1)"
        out("PASS" if abs(err) <= tol else "FAIL",
            f"{what}: volume over [{t0s:g}, {t1s:g}] from budget_term = integral of the series",
            f"budget {vb:.6g}  series {ve:.6g}  err {err:+.4f} %{hint}")


_AREA = {}


def cell_area(ws, mname, node):
    import flopy
    key = (str(ws), mname)
    if key not in _AREA:
        g = flopy.mf6.utils.MfGrdFile(str(ws / f"{mname}.{grid_ext(ws, mname)}.grb")).modelgrid
        if g.grid_type == "structured":
            a = np.outer(g.delc, g.delr).ravel()
        else:
            a = np.array([abs(_poly_area(np.asarray(v))) for v in g.get_cell_vertices(range(g.ncpl))])
        _AREA[key] = a
    a = _AREA[key]
    return float(a[(node - 1) % a.size])


def _poly_area(v):
    x, y = v[:, 0], v[:, 1]
    return 0.5 * (np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def grid_ext(ws, mname):
    for e in ("dis", "disv", "disu"):
        if (ws / f"{mname}.{e}.grb").exists():
            return e
    return "dis"


def chd_nodes(cbc):
    nodes = set()
    for d in cbc_records(cbc, "CHD").values():
        nodes |= set(int(n) for n in d["node"])
    return nodes


def check_rcha_tas(ws, mname, pkgfile, pname, ncpl, steps, cbc, tend, tol, nper):
    o, _, tas = load_series(pkgfile, ncpl)
    if not o["READASARRAYS"] or not tas:
        return
    import mf6_read as R
    blocks = TS.period_blocks(pkgfile)
    link = None
    for k in sorted(blocks):
        for r in blocks[k]:
            if r[0].upper() == "RECHARGE" and len(r) >= 3 and r[1].upper() == "TIMEARRAYSERIES":
                link = (k, tas.get(r[2].upper()))
    if link is None or link[1] is None:
        return
    s = link[1][0]
    what = f"{pname} recharge = TAS {s.name} ({s.method}, sfac {s.sfac:g})"
    recs = cbc_records(cbc, "RCHA", pname) or cbc_records(cbc, "RCH", pname)
    text = "RCHA" if cbc_records(cbc, "RCHA", pname) else "RCH"
    fixed = chd_nodes(cbc)
    worst, nstep = 0.0, 0
    for kp, ks, t0, t1 in steps:
        d = recs.get((kp, ks))
        if d is None:
            continue
        nodes = np.asarray(d["node"], int)
        q = np.asarray(d["q"], float)
        exp = np.asarray(TS.step_value(s, t0, t1), float)
        ex = np.array([exp[(n - 1) % ncpl] * cell_area(ws, mname, n) for n in nodes])
        keep = np.array([n not in fixed for n in nodes])
        sc = max(np.abs(ex[keep]).max() if keep.any() else 0.0, 1e-30)
        worst = max(worst, float(np.abs(q[keep] - ex[keep]).max() / sc) if keep.any() else 0.0)
        nstep += 1
    if nstep:
        out("PASS" if worst <= 1e-6 else "FAIL", f"{what}: applied recharge = MF6 step value, every cell",
            f"max rel. diff {worst:.2g} over {nstep} steps (CHD cells excluded: recharge there is not applied)")
    any_rec = next(iter(recs.values()))
    nodes = [int(n) for n in any_rec["node"] if int(n) not in fixed]
    t1s = max(t1 for *_, t1 in steps)
    vb = R.budget_term(cbc.filename, text, 0.0, t1s, package=pname)
    integ = np.asarray(TS.series_integral(s, 0.0, t1s), float)
    ve = float(sum(integ[(n - 1) % ncpl] * cell_area(ws, mname, n) for n in nodes))
    err = 100 * (vb - ve) / ve if abs(ve) > 1e-12 else 0.0
    out("PASS" if abs(err) <= tol else "FAIL", f"{what}: volume over [0, {t1s:g}] from budget_term = integral "
        "of the TAS", f"budget {vb:.6g}  series {ve:.6g}  err {err:+.4f} %")


def ssm_blocks(d):
    """Split one SOURCE-SINK MIX record into per-package blocks (node2 restarts at 1)."""
    node, node2, q = (np.asarray(d[k]) for k in ("node", "node2", "q"))
    starts = [i for i in range(len(node2)) if node2[i] == 1] or [0]
    starts.append(len(node2))
    return [(node[a:b], node2[a:b], q[a:b].astype(float)) for a, b in zip(starts[:-1], starts[1:])]


def flow_records_in_order(gcbc, kp, ks):
    """[(pname, data)] of the boundary-package records of one step, in file order."""
    res = []
    for i, r in enumerate(gcbc.recordarray):
        if (int(r["kper"]), int(r["kstp"])) != (kp, ks):
            continue
        t = r["text"].decode().strip().upper()
        if int(r["imeth"]) != 6 or t.startswith("DATA-") or t == "FLOW-JA-FACE" or not r["paknam2"].decode().strip():
            continue
        res.append((r["paknam2"].decode().strip().upper(), gcbc.get_record(i)))
    return res


def check_ssm(ws, gwf, gwt, mods, steps, tend, tol, nper):
    """Concentrations of SSM inflows (SPC, SPCA, AUX), possibly time series."""
    _, gname, gpk = mods[gwf.upper()]
    _, tname, tpk = mods[gwt.upper()]
    ftype, shape, ncpl = grid_dims(gpk)
    ssm = next((f for ft, f, _ in tpk if ft == "SSM6"), None)
    if ssm is None:
        return
    srcs = []                                           # (flow pname, kind, file or aux name, mixed)
    for bn, _, body in TS._blocks(ssm):
        if bn == "SOURCES":
            srcs += [(r[0].upper(), "AUX", r[2].upper(), False) for r in body if len(r) >= 3]
        elif bn == "FILEINPUT":
            srcs += [(r[0].upper(), "SPC", ws / r[3], "MIXED" in [x.upper() for x in r[4:]]) for r in body
                     if len(r) >= 4]
    gcbc = cbc_open(ws / f"{gname}.cbc")
    tcbc_p = ws / f"{tname}.cbc"
    if not tcbc_p.exists():
        out("SKIP", "SSM concentration checks", f"no {tcbc_p.name} (GWT OC budget_filerecord)")
        return
    tcbc = cbc_open(tcbc_p)
    ssm_recs = cbc_records(tcbc, "SOURCE-SINK MIX")
    flow = {pn: (ft, f) for ft, f, pn in gpk}
    for pname, kind, ref, mixed in srcs:
        if pname not in flow:
            out("FAIL", f"SSM source {pname} is a GWF package", f"no package {pname} in {gname}")
            continue
        ft, ffile = flow[pname]
        fo, fts, ftas = load_series(ffile, ncpl)
        arrays = fo["READASARRAYS"]
        # concentration of each flow row/cell for one step: function (kper, t0, t1, nrows) -> array
        if kind == "SPC":
            so, sts, stas = load_series(ref, ncpl)
            if so["READASARRAYS"]:
                blocks = TS.period_blocks(ref)

                def conc(kp, t0, t1, nodes, blocks=blocks, stas=stas, ref=ref):
                    ks = [k for k in blocks if k <= kp]
                    if not ks:
                        return np.zeros(len(nodes))
                    body = blocks[max(ks)]
                    for j, r in enumerate(body):
                        if r[0].upper() == "CONCENTRATION":
                            if len(r) >= 3 and r[1].upper() == "TIMEARRAYSERIES":
                                a = np.asarray(TS.step_value(stas[r[2].upper()][0], t0, t1), float)
                            else:
                                a, _ = TS._read_array(body, j + 1, ncpl, ref.parent)
                            return np.array([a[(n - 1) % ncpl] for n in nodes])
                    return np.zeros(len(nodes))
                cover_msg = None
            else:
                spc_rows = rows_by_period(ref, nper)
                flow_rows = rows_by_period(ffile, nper)
                miss = []
                for k in range(nper):
                    have = {int(r[0]) for r in spc_rows[k] if r and r[1].upper() == "CONCENTRATION"}
                    lack = [i + 1 for i in range(len(flow_rows[k])) if i + 1 not in have]
                    if lack:
                        miss.append((k + 1, lack))
                cover_msg = miss

                def conc(kp, t0, t1, nodes, spc_rows=spc_rows, sts=sts):
                    c = np.zeros(len(nodes))
                    for r in spc_rows[kp - 1]:
                        if len(r) >= 3 and r[1].upper() == "CONCENTRATION":
                            b = int(r[0]) - 1
                            if b < len(c):
                                c[b] = float(r[2]) if isnum(r[2]) else float(TS.step_value(sts[r[2].upper()][0], t0, t1))
                    return c
        else:
            if arrays:
                out("SKIP", f"SSM {pname} AUX {ref}", "array-based aux concentrations are not checked")
                continue
            cols = MAIN_COLS.get(ft, []) + fo["AUXILIARY"]
            if ref not in cols:
                out("FAIL", f"SSM {pname} AUX {ref}", f"{ref} is not an auxiliary variable of {pname}")
                continue
            jc = cols.index(ref)
            flow_rows = rows_by_period(ffile, nper)
            cover_msg = None

            def conc(kp, t0, t1, nodes, flow_rows=flow_rows, jc=jc, fts=fts, nc=len(shape)):
                c = np.zeros(len(nodes))
                for b, r in enumerate(flow_rows[kp - 1][:len(c)]):
                    v = r[nc + jc]
                    c[b] = float(v) if isnum(v) else float(TS.step_value(fts[v.upper()][0], t0, t1))
                return c
        label = f"SSM {pname} ({'SPCA' if kind == 'SPC' and cover_msg is None else kind})"
        if kind == "SPC" and cover_msg is not None:
            if cover_msg:
                k, lack = cover_msg[0]
                out("FAIL", f"{label}: every {pname} row has an SPC concentration",
                    f"period {k}: {pname} rows {lack} have none -> they enter at C = 0 (SPC is numbered by ROW: P10)")
            else:
                out("PASS", f"{label}: every {pname} row has an SPC concentration")
        # per step: SSM mass of this package's inflows = q x C
        q_ts = any(not isnum(r[len(shape)]) for rows in rows_by_period(ffile, nper) for r in rows if
                   len(r) > len(shape)) if not arrays else bool(ftas)
        worst, nstep, msum, esum, nostep = 0.0, 0, 0.0, 0.0, 0
        for kp, ks, t0, t1 in steps:
            recs = flow_records_in_order(gcbc, kp, ks)
            names = [p for p, _ in recs]
            d = ssm_recs.get((kp, ks))
            if pname not in names or d is None:
                nostep += 1
                continue
            blocks = ssm_blocks(d)
            ib = names.index(pname)
            fd = recs[ib][1]
            if ib >= len(blocks) or len(blocks[ib][0]) != len(fd):
                nostep += 1
                continue
            nodes = np.asarray(fd["node"], int)
            qf = np.asarray(fd["q"], float)
            c = conc(kp, t0, t1, nodes)
            inflow = qf > 0
            exp = np.where(inflow, qf * c, 0.0)
            got = np.where(inflow, blocks[ib][2], 0.0)
            sc = max(np.abs(exp).max(), 1e-30)
            worst = max(worst, float(np.abs(got - exp).max() / sc) if np.abs(exp).max() > 0 else float(np.abs(got).max()))
            dt = t1 - t0
            msum += float(got.sum()) * dt
            # exact: integral of Q(t) C(t) over the step, Q step-constant unless Q itself is a series
            if q_ts and not arrays:
                tt = np.linspace(t0, t1, 401)
                qq = np.array([[qrow_value(ffile, fts, kp, b, x, len(shape)) for b in range(len(nodes))] for x in tt])
                cc = np.array([conc_point(conc, kp, x, nodes) for x in tt])
                esum += float(np.trapezoid((qq * cc * (qq > 0)).sum(axis=1), tt))
            else:
                cint = conc_integral(conc, kp, t0, t1, nodes, kind, ref, stas if kind == "SPC" else {}, sts if kind == "SPC" else fts)
                esum += float(np.sum(np.where(inflow, qf * cint, 0.0)))
            nstep += 1
        if nostep and not nstep:
            out("SKIP", f"{label}: SSM mass per step", "could not match the GWT SOURCE-SINK MIX record to the "
                "GWF package records (save BUDGET ALL in both OC)")
            continue
        out("PASS" if worst <= 1e-6 else "FAIL", f"{label}: SSM mass of every inflow = Q x C(step)",
            f"max rel. diff {worst:.2g} over {nstep} steps")
        err = 100 * (msum - esum) / esum if abs(esum) > 1e-30 else 0.0
        tag = "PASS" if abs(err) <= tol else ("WARN" if q_ts else "FAIL")
        note = ""
        if tag == "WARN":
            note = "  (Q and C both vary within steps: MF6 multiplies their step averages; shorten the steps: P11)"
        elif tag == "FAIL":
            note = "  (LINEAREND concentrations apply the END-of-step value: use LINEAR for inflow C: P11)"
        out(tag, f"{label}: injected mass over [0, {tend:g}] = integral of Q*C",
            f"budget {msum:.6g}  exact {esum:.6g}  err {err:+.4f} %{note}")
        try:
            import mf6_read as R
            ml = R.budget_term(ws / f"{tname}.lst", ft[:-1], 0.0, tend, package=f"SSM_{pname}", part="in")
            print(f"    cross-check: budget_term({tname}.lst, '{ft[:-1]}', 0, {tend:g}, package='SSM_{pname}', "
                  f"part='in') = {ml:.6g} (5 significant digits)")
        except Exception:      # noqa: BLE001
            pass


def qrow_value(ffile, fts, kp, b, t, ncid):
    r = TS.period_blocks(ffile)
    ks = [k for k in r if k <= kp]
    row = r[max(ks)][b]
    v = row[ncid]
    return float(v) if isnum(v) else float(TS.value_at(fts[v.upper()][0], t))


def conc_point(conc, kp, t, nodes):
    return conc(kp, t, t, nodes)


def conc_integral(conc, kp, t0, t1, nodes, kind, ref, stas, sts):
    """Integral over the step of each row's continuous concentration (exact for TS/TAS, else C*dt)."""
    # the step average of STEPWISE/LINEAR equals the exact integral / dt; LINEAREND does not: integrate the
    # series as LINEAR for the exact value
    saved = {}
    for d in (stas, sts):
        for k, (s, src) in d.items():
            if s.method == "LINEAREND":
                saved[k] = s
                s.method = "LINEAR"
    try:
        return conc(kp, t0, t1, nodes) * (t1 - t0)
    finally:
        for s in saved.values():
            s.method = "LINEAREND"


def check_ats(ws, mods, info, gwf, gwt, courant_max):
    rows = info["ats"]
    nper = len(info["perioddata"])
    lg = TS.ats_log(ws / "mfsim.lst")
    nst = lg["steps"]
    desc = ", ".join(f"P{k}: {nst.get(k, 0)} steps" + (f" dt {min(lg['dts'][k]):.3g}-{max(lg['dts'][k]):.3g}"
                                                       if lg["dts"].get(k) else "") for k in sorted(rows))
    out("PASS", "ATS active", f"rows for periods {sorted(rows)} of {nper}; {desc}")
    lack = [k for k in range(1, nper + 1) if k not in rows]
    if lack:
        out("WARN", "ATS row for every period", f"periods {lack} have no ATS row: they run their fixed TDIS nstp "
            "(flopy iperats is 0-based: iperats=1 is period 2) (P5)")
    for k, (dt0, dtmin, dtmax, dtadj, dtfail) in sorted(rows.items()):
        dts = lg["dts"].get(k, [])
        if dtadj == 0 and dts:
            out("WARN", f"ATS period {k} dtadj", f"dtadj = 0: dt stays {dt0:g} for the whole period "
                f"({len(dts)} steps) (P6)")
        if dts:
            at_min = sum(abs(d - dtmin) <= 1e-9 * max(dtmin, 1e-30) + 1e-15 for d in dts)
            if at_min > 0.1 * len(dts):
                out("WARN", f"ATS period {k} dt pinned at dtmin", f"{at_min} of {len(dts)} steps at dtmin {dtmin:g}: "
                    "the solver needs many outer iterations (ATS shrinks dt); raise IMS outer_maximum (P6)")
        if dtfail <= 1.0:
            out("WARN", f"ATS period {k} dtfailadj = {dtfail:g}", "<= 1: a failed step is not retried (P17)")
    if lg["retries"]:
        out("WARN", "ATS retries", f"{lg['retries']} failed steps retried with dt / dtfailadj: "
            + "; ".join(lg["retry_lines"][:2]))
    total = sum(nst.values())
    if total > 20000:
        out("WARN", "ATS step count", f"{total} steps: check dtmin and outer_maximum (P6)")
    if gwt is None:
        return
    _, gname, gpk = mods[gwf.upper()]
    _, tname, tpk = mods[gwt.upper()]
    ftype, shape, ncpl = grid_dims(gpk)
    hds, ucn = ws / f"{gname}.hds", ws / f"{tname}.ucn"
    if hds.exists() and ucn.exists():
        th, tc = TS.saved_times(hds), TS.saved_times(ucn)
        same = th.size == tc.size and np.allclose(th, tc)
        out("PASS" if same else "WARN", "GWF and GWT saved times identical (one TDIS, one ATS)",
            f"{th.size} / {tc.size} records")
    adv = next((f for ft, f, _ in tpk if ft == "ADV6"), None)
    percel = None
    if adv is not None:
        for bn, _, body in TS._blocks(adv):
            if bn == "OPTIONS":
                for r in body:
                    if r[0].upper() == "ATS_PERCEL":
                        percel = float(r[1])
    cmax = courant(ws, gname, tpk, ftype)
    if cmax is None:
        out("WARN" if percel is None else "PASS", "GWT ADV ats_percel with ATS",
            f"ats_percel = {percel}" + ("" if percel else " not set: ATS ignores the transport Courant number (P8)"))
        return
    limit = max(courant_max, percel or 0.0) * 1.001
    ok = cmax <= limit
    why = ""
    if not ok:
        why = ("  (set ats_percel, e.g. 1.0: P8)" if percel is None else
               "  (ats_percel is set: a period without an ATS row or dtmin above the Courant limit: P5, P8)")
    out("PASS" if ok else "FAIL", f"GWT max Courant number under ATS <= {limit / 1.001:g}",
        f"max Courant {cmax:.3g}; ADV ats_percel = {percel}{why}")


def courant(ws, gname, tpk, ftype):
    """max over steps and cells of dt * |q| / (porosity * dx) (DIS only)."""
    if ftype != "DIS6":
        return None
    import flopy
    grb = ws / f"{gname}.dis.grb"
    cbc = ws / f"{gname}.cbc"
    mst = next((f for ft, f, _ in tpk if ft == "MST6"), None)
    if not grb.exists() or not cbc.exists() or mst is None:
        return None
    g = flopy.mf6.utils.MfGrdFile(str(grb)).modelgrid
    nlay, nrow, ncol = g.nlay, g.nrow, g.ncol
    nn = nlay * nrow * ncol
    por = None
    for bn, _, body in TS._blocks(mst):
        if bn != "GRIDDATA":
            continue
        for j, r in enumerate(body):
            if r[0].upper() == "POROSITY" and j + 1 < len(body):
                if len(r) > 1 and r[1].upper() == "LAYERED":
                    return None
                try:
                    por, _ = TS._read_array(body, j + 1, nn, mst.parent)
                except Exception:      # noqa: BLE001
                    return None
    if por is None:
        return None
    por = np.broadcast_to(np.asarray(por, float), (nn,)) if np.size(por) in (1, nn) else None
    if por is None:
        return None
    dx = np.broadcast_to(g.delr[None, None, :], (nlay, nrow, ncol)).ravel()
    dy = np.broadcast_to(g.delc[None, :, None], (nlay, nrow, ncol)).ravel()
    thick = (np.vstack([g.top[None], g.botm])[:-1] - g.botm).ravel()
    c = cbc_open(cbc)
    cmax = 0.0
    for i, r in enumerate(c.recordarray):
        if r["text"].decode().strip().upper() != "DATA-SPDIS":
            continue
        d = c.get_record(i)
        n = np.asarray(d["node"], int) - 1
        dt = float(r["delt"])
        v = np.maximum.reduce([np.abs(d["qx"]) / dx[n], np.abs(d["qy"]) / dy[n], np.abs(d["qz"]) / thick[n]])
        cmax = max(cmax, float(np.max(v / por[n])) * dt)
    return cmax


def check_report_times(ws, mods, times):
    for key, (mtype, mname, pk) in mods.items():
        for ext in ("hds", "ucn"):
            f = ws / f"{mname}.{ext}"
            if not f.exists():
                continue
            st = TS.saved_times(f)
            for t in times:
                j = int(np.argmin(np.abs(st - t)))
                ok = abs(st[j] - t) <= 1e-6 * max(1.0, abs(t))
                out("PASS" if ok else "FAIL", f"{f.name}: t = {t:g} is a saved time",
                    "" if ok else f"nearest saved t = {st[j]:.6g}: value_at(time={t:g}) would silently return it; "
                    "end a stress period at t (ATS cuts the step to the period end) or interpolate (P7)")


def check_ref(ws, gwf, ref, tol, tmin):
    import flopy
    h = flopy.utils.HeadFile(str(ws / f"{gwf}.hds"))
    rf = flopy.utils.HeadFile(str(ref / f"{gwf}.hds"))
    ta, tr = np.asarray(h.get_times()), np.asarray(rf.get_times())
    A = h.get_alldata().reshape(ta.size, -1)
    B = rf.get_alldata().reshape(tr.size, -1)
    rng = float(B.max() - B.min()) or 1.0
    worst, wt = 0.0, None
    for i, t in enumerate(ta):
        if t < tmin or t > tr[-1] + 1e-9:
            continue
        j = int(np.searchsorted(tr, t))
        if j == 0:
            b = B[0]
        elif j >= tr.size:
            b = B[-1]
        else:
            w = (t - tr[j - 1]) / (tr[j] - tr[j - 1])
            b = B[j - 1] + w * (B[j] - B[j - 1])
        d = float(np.abs(A[i] - b).max())
        if d > worst:
            worst, wt = d, t
    out("PASS" if 100 * worst / rng <= tol else "FAIL", f"heads vs fixed-step reference {ref.name} (t >= {tmin:g})",
        f"max |dh| {worst:.4g} m at t = {wt} = {100 * worst / rng:.3f} % of the reference head range {rng:.4g} m; "
        f"steps {ta.size} vs {tr.size} (tol {tol:g} %)")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default=None)
    ap.add_argument("--gwt", default=None)
    ap.add_argument("--tol", type=float, default=0.01, help="percent, volume / mass integrals")
    ap.add_argument("--budget-tol", type=float, default=1.0, help="percent discrepancy")
    ap.add_argument("--report-times", type=float, nargs="+", default=None)
    ap.add_argument("--courant", type=float, default=1.0)
    ap.add_argument("--ref", type=Path, default=None)
    ap.add_argument("--ref-tol", type=float, default=0.5)
    ap.add_argument("--tmin", type=float, default=0.1)
    a = ap.parse_args()
    ws = a.ws
    if not check_termination(ws):
        try:
            info = TS.tdis_info(ws)
            check_coverage(ws, models(ws), info["tend"])
        except Exception:          # noqa: BLE001
            pass
        return 1
    mods = models(ws)
    gwf = a.gwf or next((v[1] for v in mods.values() if v[0] == "GWF6"), None)
    gwt = a.gwt or next((v[1] for v in mods.values() if v[0] == "GWT6"), None)
    if gwf is None or gwf.upper() not in mods:
        out("FAIL", "GWF model found", f"{gwf!r} not in mfsim.nam")
        return 1
    info = TS.tdis_info(ws)
    tend, nper = info["tend"], len(info["perioddata"])
    check_discrepancy(ws, mods, a.budget_tol)
    check_coverage(ws, mods, tend)
    _, gname, gpk = mods[gwf.upper()]
    ftype, shape, ncpl = grid_dims(gpk)
    cbcp = ws / f"{gname}.cbc"
    cbc = cbc_open(cbcp) if cbcp.exists() else None
    steps = TS.step_bounds(cbcp) if cbc is not None else []
    if cbc is None:
        out("SKIP", "GWF budget file", f"no {cbcp.name}: rate and integral checks not made (add OC budget_filerecord)")
    hds = None
    if (ws / f"{gname}.hds").exists():
        import flopy
        hds = flopy.utils.HeadFile(str(ws / f"{gname}.hds"))
    for ft, f, pn in gpk:
        if ft in MAIN_COLS and f.exists():
            o = TS.package_options(f)
            if o["READASARRAYS"]:
                if ft == "RCH6" and cbc is not None:
                    check_rcha_tas(ws, gname, f, pn, ncpl, steps, cbc, tend, a.tol, nper)
                continue
            check_list_package(ws, gname, ft, f, pn, shape, steps, cbc, hds, tend, a.tol, nper)
        elif f.exists() and TS.package_options(f)["TS6"] + TS.package_options(f)["TAS6"]:
            out("SKIP", f"{pn} ({ft}) time series", "not checked here (advanced packages: check their own budget)")
    if gwt is not None and gwt.upper() in mods and cbc is not None:
        check_ssm(ws, gwf, gwt, mods, steps, tend, a.tol, nper)
    if info["ats"]:
        check_ats(ws, mods, info, gwf, gwt if gwt and gwt.upper() in mods else None, a.courant)
        if a.report_times is None:
            print("  note: ATS saved times are irregular; read results by time with interpolation, or end a stress "
                  "period at each report time and pass --report-times (P7)")
    if a.report_times:
        check_report_times(ws, mods, a.report_times)
    if a.ref is not None:
        check_ref(ws, gname, a.ref, a.ref_tol, a.tmin)
    if not RES:
        out("INFO", "time-varying input", "no TS, TAS, ATS or SPC found: nothing to check")
    return 1 if "FAIL" in RES else 0


if __name__ == "__main__":
    sys.exit(main())

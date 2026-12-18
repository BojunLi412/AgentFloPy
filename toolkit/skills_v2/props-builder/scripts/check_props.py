"""Post-run checks for time-varying properties (TVK, TVS), array / grid stress packages (RCHA, EVTA, CHDG,
WELG, RIVG, GHBG, DRNG, and list RCH/EVT) and OBS output of a MODFLOW 6 GWF model on a DIS grid.
Exit code 1 if any check FAILs ([WARN] / [INFO] / [SKIP] lines do not).

Usage:
  python check_props.py WS [--gwf gwf] [--tol 1] [--rtol 1e-6] [--allow-dense] [--allow-integration]

Reads the MF6 input files (name file, OPTIONS ... FILEIN, PERIOD blocks with MF6's persistence rules), the
head file and the budget file; a copied template needs no arguments. Checks, each only when it applies:
  1. mfsim.lst Normal termination (prints the ERROR REPORT if not); worst PERCENT DISCREPANCY <= --tol
  2. TVK: the K, K22, K33 in effect (NPF + TVK, persisting through later and empty blocks, P1) reproduce
     FLOW-JA-FACE on every connection between confined / fully saturated cells, every saved step
     (harmonic conductance; SKIP with XT3D, ALTERNATIVE_CELL_AVERAGING, angles). K22 omitted in NPF follows the
     TVK k (MF6 uses K for the y direction then); WARN for cells where TVK sets k but not k33 (and not k22 when
     NPF gives k22): they keep their start values (P2).
  3. TVS: a TVS period without its own STO PERIOD block FAILs (MF6 6.8.1 ignores it, P3); STO-SS =
     ss*V*dh/dt (STO-SY = sy*A*dh/dt) with the INTENDED ss / sy on confined (water-table) cells, every
     step incl. the first after a change: catches P3 and the storage-change integration jump (P4, unless
     --allow-integration). WARN for a TVS block in a steady-state period (P5).
  4. RCH (READASARRAYS or list): recharge applied (budget) = specified minus what falls on CHD cells
     (P6 inactive top, P7 dry top + FIXED_CELL, P14); columns with no active cell (outside the model, e.g. an LGR
     parent's hole) and lake columns whose lake has LAK RAINFALL are not a loss (INFO); INFO line for recharge
     0.001 = flopy's default (P9). SKIP without an RCH budget record.
  5. EVT (READASARRAYS, or list with NSEG 1): every cell q = -rate*A*clip((h - (surface - depth))/depth, 0, 1)
     (P10); depth <= 0 FAILs; WARN for flopy's defaults (surface 0, rate 0.001, depth 1, P9) and for ET at
     its maximum rate in every cell (surface below the water table: a depth typed as surface? P10).
  6. CHDG / WELG / RIVG / GHBG / DRNG (READARRAYGRID): a cell with some arrays at 3.0e30 and others set
     FAILs (dropped when the first array is 3.0e30, else the 3.0e30 is used as cond / rbot, P12); a no-data stand-in (0, -1, -999, -9999, 1e30)
     filling >= 50 % of the active cells FAILs (P11; --allow-dense if meant); |value| >= 1e29 other than
     3.0e30 FAILs; boundary cells = budget entries.
  7. OBS: every continuous csv value = the binary output (head; drawdown = strt - h, P17; flow-ja-face,
     + = into the first cell, P18; chd/wel/riv/ghb/drn/rch/evt from the package budget) within --rtol of the
     largest value; 3.0e30 written (no boundary at that cell, P21) FAILs; DIGITS < 10 WARNs (P20).
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import Counter
from pathlib import Path

import flopy
import numpy as np

SKILL = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(SKILL))
import tools_props as tp  # noqa: E402

SENTINELS = (0.0, -1.0, -999.0, -9999.0, -99999.0, 9999.0, 99999.0, 1e30, -1e30)
NFAIL = 0


def say(tag: str, text: str) -> None:
    global NFAIL
    NFAIL += tag == "FAIL"
    print(f"[{tag}] {text}")


def lst_discrepancy(lst: Path) -> tuple[float, int]:
    """Worst |PERCENT DISCREPANCY| of the model budget tables (cumulative and rate columns), skipping a
    column whose TOTAL IN and OUT are both < 1e-6 of the largest total (e.g. 200 % at a steady end state
    with ~1e-14 m3/d flows). Returns (worst, number of skipped columns)."""
    text = lst.read_text(errors="replace")
    num = r"(\S+)"
    tin = [tuple(map(float, m.groups())) for m in re.finditer(rf"TOTAL IN =\s+{num}\s+TOTAL IN =\s+{num}", text)]
    tout = [tuple(map(float, m.groups())) for m in re.finditer(rf"TOTAL OUT =\s+{num}\s+TOTAL OUT =\s+{num}", text)]
    pd_ = [tuple(map(float, m.groups())) for m in
           re.finditer(rf"PERCENT DISCREPANCY =\s+{num}\s+PERCENT DISCREPANCY =\s+{num}", text)]
    if not pd_ or len(tin) != len(pd_) or len(tout) != len(pd_):
        return (max((abs(x) for p in pd_ for x in p), default=float("nan")), 0)
    big = max(max(max(i), max(o)) for i, o in zip(tin, tout)) or 1.0
    worst, skipped = 0.0, 0
    for i, o, p in zip(tin, tout, pd_):
        for k in (0, 1):
            if max(i[k], o[k]) < 1e-6 * big:
                skipped += 1
                continue
            worst = max(worst, abs(p[k]))
    return worst, skipped


def text_of(r):
    t = r["text"]
    return (t.decode() if isinstance(t, bytes) else str(t)).strip().upper()


def pak2(r):
    t = r["paknam2"]
    return (t.decode() if isinstance(t, bytes) else str(t)).strip().upper()


# ------------------------------------------------------------------------------------ output
class Out:
    def __init__(self, ws: Path, g: dict, pk: list):
        self.ws, self.g = ws, g
        hds, cbc = ws / f"{g['name']}.hds", ws / f"{g['name']}.cbc"
        oc = next((p for ft, p, _ in pk if ft == "OC6"), None)
        if oc is not None:
            for l in tp._lines(oc):
                t = l.split()
                if len(t) >= 3 and t[1].upper() == "FILEOUT":
                    if t[0].upper() == "HEAD":
                        hds = ws / t[2]
                    elif t[0].upper() == "BUDGET":
                        cbc = ws / t[2]
        self.hf = flopy.utils.HeadFile(str(hds), precision="double") if hds.exists() else None
        self.H = self.hf.get_alldata() if self.hf else None
        self.T = np.array(self.hf.get_times()) if self.hf else np.array([])
        self.KK = self.hf.get_kstpkper() if self.hf else []
        self.cb = None
        if cbc.exists():
            try:
                self.cb = flopy.utils.CellBudgetFile(str(cbc), precision="double")
            except Exception:                                     # noqa: BLE001
                self.cb = None

    def records(self, text=None, pname=None):
        """[(totim, kstp, kper, delt, data)]"""
        if self.cb is None:
            return []
        out = []
        for i, r in enumerate(self.cb.recordarray):
            if text is not None and text_of(r) not in ([text] if isinstance(text, str) else text):
                continue
            if pname is not None and pak2(r) != pname.upper():
                continue
            out.append((float(r["totim"]), int(r["kstp"]) - 1, int(r["kper"]) - 1, float(r["delt"]),
                        self.cb.get_record(i)))
        return out

    def head_at(self, totim):
        if self.hf is None:
            return None
        j = int(np.argmin(np.abs(self.T - totim)))
        return self.H[j] if abs(self.T[j] - totim) <= 1e-9 * max(1.0, totim) else None

    def chd_nodes(self, totim):
        s = set()
        for t, _, _, _, d in self.records("CHD"):
            if abs(t - totim) <= 1e-9 * max(1.0, totim):
                s |= set(int(x) for x in d["node"])
        return s


def node_q(d, nn):
    """q per 1-based node from an imeth-1 array or an imeth-6 list record (summed per node)."""
    if isinstance(d, np.ndarray) and d.dtype.names is None:
        return np.asarray(d, float).ravel()
    q = np.zeros(nn)
    np.add.at(q, np.asarray(d["node"], int) - 1, np.asarray(d["q"], float))
    return q


# ------------------------------------------------------------------------------------ 2. TVK
def check_tvk(d, out: Out, rtol: float, model_opts: dict) -> None:
    g = d["g"]
    nl, nr, nc = g["nlay"], g["nrow"], g["ncol"]
    shape = (nl, nr, nc)
    nn = nl * nr * nc
    o = d["npf_opt"]
    npfgrid = tp._griddata(d["npf"], g, ("angle1", "angle2", "angle3"))
    # MF6 uses K for the y direction when NPF gives no K22 (hy_eff), so a TVK change of k moves it too; an omitted
    # K33 is a copy of K made once at the start and keeps that value (P2). Bench HSP06 (k33 given, k22 omitted,
    # TVK k + k33): y-direction FLOW-JA-FACE = k22 following k on all 29 028 connections, 52 254 m3/d off with
    # k22 at its start value.
    k22_given = bool(tp._griddata(d["npf"], g, ("k22",)))
    need = {"k33"} | ({"k22"} if k22_given else set())
    bad = [x for x in ("XT3D", "ALTERNATIVE_CELL_AVERAGING") if x in o] + list(npfgrid)
    for p, rows in sorted(d["tvk_set"].items()):
        if p >= d["nper"]:
            say("FAIL", f"TVK has a PERIOD {p + 1} block but NPER = {d['nper']}")
        keys = {}
        for cell, key, v in rows:
            keys.setdefault(cell, set()).add(key)
        konly = [c for c, ks in keys.items() if "k" in ks and not need <= ks]
        if konly:
            say("WARN", f"TVK period {p + 1}: {len(konly)} cells change k without {' and '.join(sorted(need))} (e.g. "
                        f"{tuple(x + 1 for x in konly[0])}); {' / '.join(sorted(need))} keep their start values, also "
                        "when K33 is defaulted from k or given as a ratio (K33OVERK) (P2). List them too if the change is "
                        "isotropic." + ("" if k22_given else " (k22 is not in NPF: it follows k.)"))
        if any(v is None for _, _, v in rows):
            say("SKIP", f"TVK period {p + 1}: time-series values are not checked")
    if bad:
        say("SKIP", f"TVK flow check: NPF uses {', '.join(bad)} (only the harmonic DIS conductance is recomputed)")
        return
    recs = out.records("FLOW-JA-FACE")
    if not recs or out.H is None:
        say("SKIP", "TVK flow check: save HEAD and BUDGET (FLOW-JA-FACE) in OC")
        return
    ia, ja = g["ia"], g["ja"]
    n_idx = np.repeat(np.arange(nn), np.diff(ia))
    sel = ja > n_idx
    n_, m_, pos = n_idx[sel], ja[sel], np.nonzero(sel)[0]
    ln, rn, cn = np.unravel_index(n_, shape)
    lm, rm, cm = np.unravel_index(m_, shape)
    vert = ln != lm
    xdir = (~vert) & (rn == rm)
    ydir = (~vert) & (cn == cm)
    top3 = tp._cell_top(g).ravel()
    bot3 = g["botm"].ravel()
    thk = top3 - bot3
    delr, delc = g["delr"], g["delc"]
    area = (delc[:, None] * delr[None, :])
    area3 = np.broadcast_to(area, shape).ravel()
    tvk_cells = {int(np.ravel_multi_index(c, shape)) for rows in d["tvk_set"].values() for c, _, _ in rows}
    touch = np.array([a in tvk_cells or b in tvk_cells for a, b in zip(n_, m_)])
    cache = {}
    per_period = {}
    for totim, kstp, kper, _, data in recs:
        h = out.head_at(totim)
        if h is None:
            continue
        if kper not in cache:
            cache[kper] = tp.props_in_effect(out.ws, kper, _d=d)
        p = cache[kper]
        k11, k22, k33 = (p[x].ravel() for x in ("k", "k22", "k33"))
        if not k22_given:
            k22 = k11
        ict = p["icelltype"].ravel()
        hv = h.ravel()
        full = (ict == 0) | (hv >= top3)
        act = np.abs(hv) < 1e29
        ok = act[n_] & act[m_] & (vert | (full[n_] & full[m_]))
        qexp = np.full(n_.size, np.nan)
        # horizontal: C = w T_n T_m / (T_n cl_m + T_m cl_n), cl = half cell length
        for msk, kk, w, cl_n, cl_m in (
                (xdir, k11, delc[rn], delr[cn] / 2, delr[cm] / 2),
                (ydir, k22, delr[cn], delc[rn] / 2, delc[rm] / 2)):
            mm = msk & ok
            tn, tm = kk[n_][mm] * thk[n_][mm], kk[m_][mm] * thk[m_][mm]
            c = w[mm] * tn * tm / (tn * cl_m[mm] + tm * cl_n[mm])
            qexp[mm] = c * (hv[m_][mm] - hv[n_][mm])
        mm = vert & ok
        c = area3[n_][mm] / (0.5 * thk[n_][mm] / k33[n_][mm] + 0.5 * thk[m_][mm] / k33[m_][mm])
        qexp[mm] = c * (hv[m_][mm] - hv[n_][mm])
        q = np.asarray(data, float).ravel()[pos]
        use = ~np.isnan(qexp)
        scale = max(np.abs(q[use]).max() if use.any() else 0.0, 1e-12)
        err = np.abs(q[use] - qexp[use]).max() if use.any() else 0.0
        pp = per_period.setdefault(kper, [0.0, 0.0, 0, 0, 0])
        pp[0] = max(pp[0], err / scale)
        pp[1] = max(pp[1], scale)
        pp[2] = max(pp[2], int(use.sum()))
        pp[3] = max(pp[3], int((use & touch).sum()))
        pp[4] += 1
    for kper, (rel, scale, nconn, ntouch, nsteps) in sorted(per_period.items()):
        if d["tvk_set"].get(kper):
            src = "TVK block"
        elif any(x < kper for x in d["tvk_set"]):
            src = ("empty TVK block: " if kper in d["tvk_set"] else "") + "earlier TVK values persist (P1)"
        else:
            src = "NPF only"
        tag = "PASS" if rel <= rtol else "FAIL"
        say(tag, f"TVK period {kper + 1} ({src}): K/K22/K33 in effect reproduce FLOW-JA-FACE on {nconn} connections "
                 f"({ntouch} touch TVK cells), {nsteps} step(s): max err {rel:.1e} of the largest flow {scale:.4g}"
                 + ("" if tag == "PASS" else " -> the K MF6 used is not NPF + TVK (persisting)"))


# ------------------------------------------------------------------------------------ 3. TVS
def check_tvs(d, out: Out, rtol: float, allow_integration: bool) -> None:
    g = d["g"]
    nl, nr, nc = g["nlay"], g["nrow"], g["ncol"]
    shape = (nl, nr, nc)
    nn = nl * nr * nc
    integ = "DISABLE_STORAGE_CHANGE_INTEGRATION" not in d["tvs_opt"]
    for p in sorted(d["tvs_set"]):
        if p not in d["sto_period"]:
            say("FAIL", f"TVS PERIOD {p + 1} block has no STO PERIOD {p + 1} block: MF6 6.8.1 ignores it, ss/sy stay "
                        f"unchanged (P3). Write STO transient={{..., {p}: True}}")
        elif d["sto_period"][p] == "STEADY":
            say("WARN", f"TVS PERIOD {p + 1} is a steady-state period: no storage effect in it (P5)")
    if not any(v == "TRANSIENT" for v in d["sto_period"].values()):
        say("WARN", "STO has no transient period: TVS has no effect (P5)")
    if integ and d["tvs_set"]:
        say("WARN", "TVS without DISABLE_STORAGE_CHANGE_INTEGRATION: MF6 conserves ss*V*h (h from elevation 0) and "
                    "sy*A*(h - bot), so heads jump when ss/sy change (P4); checked below")
    if out.H is None or len(out.T) < 2:
        say("SKIP", "TVS storage check skipped: save HEAD ALL and BUDGET ALL")
        return
    stoss, stosy = out.records("STO-SS"), out.records("STO-SY")
    if not stoss:
        say("SKIP", "TVS storage check skipped: no STO-SS record (save_flows on STO and BUDGET ALL in OC)")
        return
    sc = "STORAGECOEFFICIENT" in d["sto_opt"]
    top3 = tp._cell_top(g)
    bot3 = g["botm"]
    area = np.broadcast_to(g["delc"][:, None] * g["delr"][None, :], shape)
    thk = top3 - bot3
    icp = next((p for ft, p, _ in tp.model_files(out.ws, g["name"])[1] if ft == "IC6"), None)
    ic = tp._griddata(icp, g, ("strt",)).get("strt") if icp else None
    strt = np.broadcast_to(ic, shape) if ic is not None else None
    times = list(out.T)
    sy_by_t = {round(t, 9): dd for t, _, _, _, dd in stosy}
    per = {}
    for totim, kstp, kper, delt, dss in stoss:
        j = int(np.argmin(np.abs(out.T - totim)))
        if abs(out.T[j] - totim) > 1e-9 * max(1.0, totim):
            continue
        if j == 0:
            hold = strt
            t0 = 0.0
        else:
            hold, t0 = out.H[j - 1], times[j - 1]
            if abs((totim - t0) - delt) > 1e-6 * delt:          # previous step not saved
                continue
        if hold is None:
            continue
        hnew = out.H[j]
        ss, sy = tp.tvs_intended(d, kper)
        iconv = tp.props_in_effect(out.ws, kper, _d=d)["iconvert"]
        dh = hold - hnew
        act = (np.abs(hnew) < 1e29) & (np.abs(hold) < 1e29) & (g["idomain"] > 0)
        conf = act & ((iconv == 0) | ((hold >= top3) & (hnew >= top3)))
        vol = area if sc else area * thk
        qexp = ss * vol * dh / delt
        q = node_q(dss, nn).reshape(shape)
        scale = max(np.abs(qexp[conf]).max() if conf.any() else 0.0, np.abs(q[conf]).max() if conf.any() else 0.0, 1e-12)
        err = np.abs(q - qexp)[conf].max() if conf.any() else 0.0
        rec = per.setdefault(kper, {"steps": 0, "worst": (0.0, 0, 0.0, 0.0), "first": None, "ncell": 0, "sy": (0.0, 0)})
        rec["steps"] += 1
        rec["ncell"] = max(rec["ncell"], int(conf.sum()))
        if kstp == 0 and kper in d["tvs_set"] and kper > 0:
            rec["first"] = (err / scale, kstp, err, scale)       # the step where integration acts (P4)
        elif err / scale > rec["worst"][0]:
            rec["worst"] = (err / scale, kstp, err, scale)
        dsy = sy_by_t.get(round(totim, 9))
        if dsy is not None:
            wt = act & (iconv > 0) & (hold > bot3) & (hold < top3) & (hnew > bot3) & (hnew < top3)
            if wt.any():
                qy = node_q(dsy, nn).reshape(shape)
                qye = sy * area * dh / delt
                s2 = max(np.abs(qye[wt]).max(), 1e-12)
                e2 = np.abs(qy - qye)[wt].max() / s2
                if e2 > rec["sy"][0]:
                    rec["sy"] = (e2, int(wt.sum()))
    for kper, r in sorted(per.items()):
        if r["first"] is not None:
            rel, kstp, err, scale = r["first"]
            if rel <= rtol:
                say("PASS", f"TVS period {kper + 1} step 1 (change): STO-SS = new ss*V*dh/dt (max err {rel:.1e}): no "
                            "integration jump")
            elif integ and allow_integration:
                say("WARN", f"TVS period {kper + 1} step 1: storage-change integration adds {err:.4g} m3/d (largest "
                            f"storage flow {scale:.4g}); allowed by --allow-integration (P4)")
            else:
                why = ("storage-change integration is ON (no DISABLE_STORAGE_CHANGE_INTEGRATION): heads jump (P4)"
                       if integ else "the ss MF6 used is not the TVS value: TVS block ignored (no STO PERIOD block, P3)?")
                say("FAIL", f"TVS period {kper + 1} step 1: STO-SS != ss*V*dh/dt with the intended ss "
                            f"(err {err:.4g} of {scale:.4g} m3/d, {rel:.1e}): {why}")
        rel, kstp, err, scale = r["worst"]
        nst = r["steps"] - (r["first"] is not None)
        if nst == 0:
            pass
        elif rel <= rtol:
            say("PASS", f"TVS period {kper + 1}: STO-SS = ss*V*dh/dt with the intended ss on {r['ncell']} confined cells, "
                        f"{nst} steps{' after the change' if r['first'] is not None else ''} (max err {rel:.1e})")
        else:
            say("FAIL", f"TVS period {kper + 1} step {kstp + 1}: STO-SS != ss*V*dh/dt with the intended ss "
                        f"(err {err:.4g} of {scale:.4g} m3/d, {rel:.1e}): the ss MF6 used is not the TVS value: TVS "
                        "block ignored (no STO PERIOD block, P3)?")
        if r["sy"][1]:
            say("PASS" if r["sy"][0] <= max(rtol, 1e-6) else "FAIL",
                f"TVS period {kper + 1}: STO-SY = sy*A*dh/dt with the intended sy on {r['sy'][1]} water-table cells "
                f"(max err {r['sy'][0]:.1e})")


# ------------------------------------------------------------------------------------ 4. RCH
def lake_columns(pk: list) -> tuple[dict, set]:
    """({(row, col): (LAK pname, lake no)} of every cell with a VERTICAL lake connection (DIS), {(pname, lake no)}
    of the lakes that get LAK RAINFALL (a nonzero value or a time-series name in a PERIOD block))."""
    cols, rain = {}, set()
    for ft, path, pname in pk:
        if ft != "LAK6":
            continue
        for name, hdr, lines in tp.blocks(path):
            for l in lines:
                t = l.split()
                if name == "CONNECTIONDATA" and len(t) >= 6 and t[5].upper() == "VERTICAL":
                    try:
                        cols[(int(t[3]) - 1, int(t[4]) - 1)] = (pname.upper(), int(t[0]))
                    except ValueError:
                        pass
                elif name == "PERIOD" and len(t) >= 3 and t[1].upper() == "RAINFALL" and t[0].isdigit():
                    try:
                        nz = float(t[2]) != 0.0
                    except ValueError:
                        nz = True
                    if nz:
                        rain.add((pname.upper(), int(t[0])))
    return cols, rain


def check_rch(ft, path, pname, g, out: Out, nper: int, pk: list | None = None) -> None:
    o = tp.options(path)
    shape = (g["nlay"], g["nrow"], g["ncol"])
    area = g["delc"][:, None] * g["delr"][None, :]
    if "AUXMULTNAME" in o or "TAS6" in o or "TS6" in o:
        say("SKIP", f"{pname}: AUXMULTNAME / time series: recharge balance not checked")
        return
    arrays = "READASARRAYS" in o
    if arrays:
        per = tp.array_period_data(path, "RCH6", g)
    else:
        per = {}
        for kper, rows in tp._period_lists(path).items():
            col = np.zeros((g["nrow"], g["ncol"]))
            for t in rows:
                try:
                    _, r, c = int(t[0]) - 1, int(t[1]) - 1, int(t[2]) - 1
                    col[r, c] += float(t[3])
                except (ValueError, IndexError):
                    say("SKIP", f"{pname}: non-numeric or boundname row {' '.join(t)}: balance not checked")
                    return
            per[kper] = {"recharge": col[None]}
    recs = out.records(("RCHA", "RCH"), pname)
    if not recs:
        say("SKIP", f"{pname}: recharge balance not checked: no RCH/RCHA budget record (save_flows=True on the "
                    "package and SAVE BUDGET in OC)")
        return
    done = set()
    for kper in range(nper):
        a = tp._persist(per, kper)
        if "recharge" not in a or isinstance(a["recharge"], str):
            continue
        rate = a["recharge"][0]
        if arrays and kper in per and "recharge" in per[kper] and np.all(rate == 1e-3):
            # INFO, not WARN: the file looks the same whether 0.001 was typed or left to flopy's default
            say("INFO", f"{pname} period {kper + 1}: recharge = 0.001 m/d in every cell = also flopy's default for "
                        "an omitted recharge array (P9): make sure it was set on purpose")
        for totim, kstp, kp, _, dd in recs:
            if kp != kper or kp in done:
                continue
            done.add(kp)
            spec = float(np.sum(rate * area))
            chd = out.chd_nodes(totim)
            nodes = np.asarray(dd["node"], int)
            on_chd = [n for n in nodes if n in chd]
            absorbed = 0.0
            for n in on_chd:
                _, r, c = np.unravel_index(n - 1, shape)
                absorbed += rate[r, c] * area[r, c]
            applied = float(np.sum(dd["q"]))
            exp = spec - absorbed
            lost = exp - applied
            ok = abs(lost) <= 1e-6 * max(abs(exp), 1e-9) + 1e-9
            note = f" ({absorbed:.6g} m3/d on {len(on_chd)} CHD cells is booked as 0, P14)" if on_chd else ""
            if ok:
                say("PASS", f"{pname} period {kper + 1}: recharge applied {applied:.6g} = specified {spec:.6g} m3/d{note}")
                continue
            # columns without a budget entry that are NOT a loss: no active cell in the whole column (outside the
            # model, e.g. the parent cells under an LGR child: bench HSP05, 80 columns), or under a lake that gets
            # LAK RAINFALL (MF6 drops RCH there, P3: bench MPK08, 48 lake columns, rain given to LAK)
            colq = {}
            for n, q in zip(nodes, np.asarray(dd["q"], float)):
                rc = tuple(int(v) for v in np.unravel_index(n - 1, shape)[1:])
                colq[rc] = colq.get(rc, 0.0) + q
            idom = np.asarray(g.get("idomain", np.ones(shape, int)))
            lcols, rain = lake_columns(pk or [])
            chd_cols = {tuple(int(v) for v in np.unravel_index(n - 1, shape)[1:]) for n in on_chd}
            q_out = q_lake = 0.0
            n_out = n_lake = n_lost = 0
            for r, c in zip(*np.nonzero(rate)):
                rc = (int(r), int(c))
                if rc in chd_cols:
                    continue
                short = float(rate[r, c] * area[r, c]) - colq.get(rc, 0.0)     # recharge of the column not booked
                if not np.any(idom[:, r, c] > 0):
                    q_out += short
                    n_out += 1
                elif rc in lcols and lcols[rc] in rain:
                    if short > 0:
                        q_lake += short
                        n_lake += 1
                elif rc not in colq:
                    n_lost += 1
            rest = lost - q_out - q_lake
            why = "; ".join(x for x in (
                f"{q_out:.6g} m3/d on {n_out} columns without an active cell (outside the model)" if n_out else "",
                f"{q_lake:.6g} m3/d on {n_lake} lake columns (dropped by MF6, the lake gets LAK RAINFALL, P3)"
                if n_lake else "") if x)
            if abs(rest) <= 1e-6 * max(abs(exp), 1e-9) + 1e-9:
                say("INFO", f"{pname} period {kper + 1}: recharge applied {applied:.6g} of {exp:.6g} m3/d specified{note}: "
                            f"the rest is not part of this model ({why})")
            else:
                say("FAIL", f"{pname} period {kper + 1}: recharge applied {applied:.6g} of {exp:.6g} m3/d specified{note}: "
                            f"{rest:.6g} m3/d lost (" + (f"{n_lost} columns without a budget entry" if n_lost else
                                                         "entries booked below their rate") +
                            (f"; not counted: {why}" if why else "") +
                            "): inactive top cells under READASARRAYS (P6), dry top cells with FIXED_CELL (P7), or cells "
                            "under a VERTICAL LAK connection without LAK RAINFALL (MF6 drops RCH there: rain on a lake is "
                            "LAK RAINFALL); set irch to the highest active layer")


# ------------------------------------------------------------------------------------ 5. EVT
def check_evt(ft, path, pname, g, out: Out, nper: int) -> None:
    o = tp.options(path)
    shape = (g["nlay"], g["nrow"], g["ncol"])
    area = g["delc"][:, None] * g["delr"][None, :]
    if any(x in o for x in ("SURF_RATE_SPECIFIED", "AUXMULTNAME", "TAS6", "TS6")):
        say("SKIP", f"{pname}: SURF_RATE_SPECIFIED / AUXMULTNAME / time series: ET not checked")
        return
    arrays = "READASARRAYS" in o
    if arrays:
        per = tp.array_period_data(path, "EVT6", g)
    else:
        nseg = 1
        for name, _, lines in tp.blocks(path):
            if name == "DIMENSIONS":
                for l in lines:
                    t = l.split()
                    if t and t[0].upper() == "NSEG":
                        nseg = int(t[1])
        if nseg > 1:
            say("SKIP", f"{pname}: NSEG {nseg} segments: ET curve not checked (only the linear EVT is)")
            return
        per = {}
        for kper, rows in tp._period_lists(path).items():
            s = np.full(g["nrow"] * g["ncol"], np.nan)
            ra, de = s.copy(), s.copy()
            for t in rows:
                try:
                    r, c = int(t[1]) - 1, int(t[2]) - 1
                    s[r * g["ncol"] + c], ra[r * g["ncol"] + c], de[r * g["ncol"] + c] = map(float, t[3:6])
                except (ValueError, IndexError):
                    say("SKIP", f"{pname}: non-numeric or boundname row: ET not checked")
                    return
            per[kper] = {k: v.reshape(1, g["nrow"], g["ncol"]) for k, v in (("surface", s), ("rate", ra), ("depth", de))}
    recs = out.records(("EVTA", "EVT"), pname)
    for kper in range(nper):
        a = tp._persist(per, kper)
        if not all(k in a and not isinstance(a[k], str) for k in ("surface", "rate", "depth")):
            continue
        s, ra, de = a["surface"][0], a["rate"][0], a["depth"][0]
        if kper in per:
            if arrays and np.all(s == 0.0) and np.all(ra == 1e-3) and np.all(de == 1.0):
                say("WARN", f"{pname} period {kper + 1}: surface 0, rate 0.001, depth 1 = flopy's defaults for omitted "
                            "EVTA arrays (P9)")
            used = ~np.isnan(de)
            if np.any(de[used] <= 0):
                say("FAIL", f"{pname} period {kper + 1}: extinction depth <= 0 in {int(np.sum(de[used] <= 0))} cells "
                            f"(min {np.nanmin(de):g}); MF6 accepts it silently (P10). depth is a positive length")
        for totim, kstp, kp, _, dd in recs:
            if kp != kper:
                continue
            h = out.head_at(totim)
            if h is None:
                continue
            chd = out.chd_nodes(totim)
            worst, nmax, ncell, scale = 0.0, 0, 0, 0.0
            for n, q in zip(np.asarray(dd["node"], int), np.asarray(dd["q"], float)):
                l, r, c = np.unravel_index(n - 1, shape)
                if np.isnan(de[r, c]) or abs(h[l, r, c]) >= 1e29:
                    continue
                if n in chd:
                    qe = 0.0
                else:
                    f = np.clip((h[l, r, c] - (s[r, c] - de[r, c])) / de[r, c], 0.0, 1.0) if de[r, c] > 0 else np.nan
                    if np.isnan(f):
                        continue
                    qe = -ra[r, c] * area[r, c] * f
                    nmax += f >= 1.0
                ncell += 1
                scale = max(scale, abs(qe), abs(q))
                worst = max(worst, abs(q - qe))
            if ncell == 0:
                continue
            rel = worst / max(scale, 1e-12)
            last = kstp == max(k for _, k, p, _, _ in recs if p == kper)
            if rel > 1e-6:
                say("FAIL", f"{pname} period {kper + 1} step {kstp + 1}: ET != rate*A*clip((h-(surface-depth))/depth) "
                            f"(err {worst:.4g} of {scale:.4g} m3/d)")
            elif last:
                say("PASS", f"{pname} period {kper + 1}: ET = rate*A*clip((h - (surface - depth))/depth, 0, 1) in "
                            f"{ncell} cells (max err {rel:.1e}); total {float(np.sum(dd['q'])):.6g} m3/d")
            if last and nmax == ncell and ncell > 1:
                say("WARN", f"{pname} period {kper + 1}: ET at its maximum rate in all {ncell} cells: the water table is "
                            "above the ET surface everywhere. surface is an ELEVATION (a depth typed as surface?) (P10)")


# ------------------------------------------------------------------------------------ 6. grid packages
def check_grid(ft, path, pname, g, out: Out, nper: int, allow_dense: bool) -> None:
    per = tp.array_period_data(path, ft, g)
    names = tp.GRID_ARRAYS[ft]
    act_cells = g["idomain"] > 0
    nact = int(act_cells.sum())
    for kper in sorted(per):
        if kper >= nper:
            continue
        a = tp._persist(per, kper)
        miss = [n for n in names if n not in a]
        if miss:
            say("WARN", f"{pname} period {kper + 1}: array(s) {', '.join(miss)} never given (MF6 default)")
            continue
        st = np.stack([a[n] for n in names])
        nod = st >= 0.99 * tp.DNODATA
        i = tp.grid_decider(st, act_cells)
        bnd = ~nod[i] & act_cells
        part = act_cells & (~nod).any(axis=0) & nod.any(axis=0)
        if part.any():
            c0 = tuple(int(x) + 1 for x in np.argwhere(part)[0])
            dropped = int((part & nod[i]).sum())
            say("FAIL", f"{pname} period {kper + 1}: {int(part.sum())} cells have some arrays at 3.0e30 and others set "
                        f"(e.g. cell {c0}): {dropped} dropped ({names[i]} = 3.0e30), {int(part.sum()) - dropped} kept "
                        f"with 3.0e30 used as a value (P12). Set every array or none")
        prim = a[names[0]][bnd]
        big = (np.abs(prim) >= 1e29) & (prim < 0.99 * tp.DNODATA)
        if big.any():
            say("FAIL", f"{pname} period {kper + 1}: {int(big.sum())} cells with {names[0]} = {prim[big][0]:.3g}: only "
                        "3.0e30 means no boundary (P11)")
        if i > 0:
            say("WARN", f"{pname} period {kper + 1}: {names[0]} is 3.0e30 everywhere: MF6 then takes the cells from "
                        f"{names[i]} and uses {names[0]} = 0 (P12)")
        nb = int(bnd.sum())
        if nb >= 0.5 * nact and nb:
            v, cnt = Counter(np.round(prim, 12).tolist()).most_common(1)[0]
            sentinel = v in SENTINELS or abs(v) >= 1e29
            if cnt >= 0.5 * nact and sentinel and not allow_dense:
                say("FAIL", f"{pname} period {kper + 1}: {names[0]} = {v:g} in {cnt} of {nact} active cells: a no-data "
                            "stand-in? only 3.0e30 means no boundary (P11). --allow-dense if every cell is meant")
            else:
                say("WARN", f"{pname} period {kper + 1}: boundary in {nb} of {nact} active cells (dense grid input)")
        recs = [r for r in out.records(None, pname) if r[2] == kper]
        if recs:
            n_b = len(recs[0][4]["node"])
            say("PASS" if n_b == nb else "FAIL",
                f"{pname} period {kper + 1}: {nb} boundary cells ({names[i]} not 3.0e30, idomain > 0) = "
                f"{n_b} budget entries")


# ------------------------------------------------------------------------------------ 7. OBS
def check_obs(ws, model, rtol: float) -> None:
    rows = tp.obs_vs_output(ws, model)
    if not rows:
        return
    by = {}
    for r in rows:
        by.setdefault(r["csv"], []).append(r)
    for csv, rs in by.items():
        name = Path(csv).name
        dig = rs[0]["digits"]
        if dig is not None and 0 < dig < 10:
            say("WARN", f"OBS {name}: DIGITS {dig} truncates the csv (default = full precision); differences of "
                        "obs values lose accuracy (P20)")
        all3 = [r["name"] for r in rs if r["n_rows"] and r["n_3e30"] == r["n_rows"]]
        some3 = [f"{r['name']} ({r['n_3e30']} of {r['n_rows']} rows)" for r in rs if 0 < r["n_3e30"] < r["n_rows"]]
        if all3:
            say("FAIL", f"OBS {name}: {', '.join(all3)} = 3.0e30 at every time: no such boundary at that cell (or the "
                        "cell is dry); MF6 does not stop (P21). Check the cellid (flopy 0-based, P15)")
        if some3:
            say("WARN", f"OBS {name}: 3.0e30 in some rows of {', '.join(some3)}: the boundary is absent in those "
                        "periods (P21); those rows are not compared")
        cmp = [r for r in rs if r["n"] > 0]
        for r in rs:
            if r["n"] == 0 and r["name"] not in all3:
                say("SKIP", f"OBS {name}: {r['name']} ({r['type']}) not compared: {r['note']}")
        if not cmp:
            continue
        bad = [r for r in cmp if r["max_err"] > rtol * max(r["scale"], 1e-3) + 1e-12]
        types = Counter(r["type"] for r in cmp)
        tdesc = ", ".join(f"{k} {v}" for k, v in types.items())
        if bad:
            w = max(bad, key=lambda r: r["max_err"] / max(r["scale"], 1e-3))
            say("FAIL", f"OBS {name}: {len(bad)} of {len(cmp)} obs differ from the binary output; worst {w['name']} "
                        f"({w['type']}) err {w['max_err']:.3g} (of {w['scale']:.4g})"
                        + (f": DIGITS {dig} truncation (P20)" if dig else ""))
        else:
            worst = max(r["max_err"] for r in cmp)
            say("PASS", f"OBS {name}: {len(cmp)} obs ({tdesc}) = binary output at {max(r['n'] for r in cmp)} times "
                        f"(max err {worst:.1e}; drawdown = strt - h, flow-ja-face + = into ID)")


# ------------------------------------------------------------------------------------ main
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default=None)
    ap.add_argument("--tol", type=float, default=1.0, help="max |PERCENT DISCREPANCY|")
    ap.add_argument("--rtol", type=float, default=1e-6, help="relative tolerance of the flow / obs comparisons")
    ap.add_argument("--allow-dense", action="store_true", help="grid packages meant to cover >= 50 %% of the cells")
    ap.add_argument("--allow-integration", action="store_true", help="TVS storage-change integration is intended")
    a = ap.parse_args()
    ws = a.ws
    lst = (ws / "mfsim.lst").read_text(errors="replace") if (ws / "mfsim.lst").exists() else ""
    if "Normal termination" not in lst:
        say("FAIL", "mfsim.lst: no Normal termination")
        m = re.search(r"ERROR REPORT:.*", lst, re.S)
        if m:
            print(m.group(0)[:1500])
        return 1
    say("PASS", "mfsim.lst Normal termination")
    mname, pk = tp.model_files(ws, a.gwf)
    try:
        g = tp.grid_info(ws, mname)
    except NotImplementedError as e:
        say("SKIP", f"{e}: nothing else checked")
        return 0
    disc, nskip = lst_discrepancy(ws / f"{mname}.lst") if (ws / f"{mname}.lst").exists() else (float("nan"), 0)
    if not np.isnan(disc):
        say("PASS" if disc <= a.tol else "FAIL", f"{mname}.lst worst PERCENT DISCREPANCY {disc:.4g} % <= {a.tol:g}"
            + (f" ({nskip} columns with ~zero flow skipped)" if nskip else ""))
    out = Out(ws, g, pk)
    d = tp.tvk_tvs_inputs(ws, mname)
    nper = d["nper"]
    nam_opts = tp.options(next(p for ft, p, _ in pk if ft == "NPF6")) if any(ft == "NPF6" for ft, _, _ in pk) else {}
    if d["tvk"] is not None:
        check_tvk(d, out, a.rtol, nam_opts)
    if d["tvs"] is not None:
        check_tvs(d, out, a.rtol, a.allow_integration)
    for ft, path, pname in pk:
        o = tp.options(path) if ft in ("RCH6", "EVT6") or ft in tp.GRID_ARRAYS else {}
        if ft == "RCH6":
            check_rch(ft, path, pname, g, out, nper, pk)
        elif ft == "EVT6":
            check_evt(ft, path, pname, g, out, nper)
        elif ft in tp.GRID_ARRAYS and "READARRAYGRID" in o:
            check_grid(ft, path, pname, g, out, nper, a.allow_dense)
    check_obs(ws, mname, a.rtol)
    print(f"SUMMARY: {NFAIL} FAIL")
    return 1 if NFAIL else 0


if __name__ == "__main__":
    sys.exit(main())

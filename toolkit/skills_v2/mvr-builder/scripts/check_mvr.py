"""Post-run checks for a MODFLOW 6 GWF model with a water mover (MVR), and its MVT (GWT) / MVE (GWE)
counterparts. Exit code 1 if any check FAILs. [SKIP] = not checked (an output file or .lst table is missing;
the line says what to add), [INFO] = a fact, [WARN] = worth a look; none of them makes the exit code 1.

Usage:
  python check_mvr.py WS [--gwf gwf] [--gwt NAME | --gwe NAME] [--tol 1] [--rtol 1e-6]

Reads the MVR input (PACKAGES, PERIOD blocks with MF6's persistence rule), the provider/receiver
package inputs and their budget files from the MF6 input files, so a copied template needs no
extra arguments.

Checks:
  1. mfsim.lst Normal termination (prints the ERROR REPORT block if not)
  2. every package in the MVR PACKAGES block, and every provider/receiver in a PERIOD block, is a
     package of the GWF model with MOVER in its OPTIONS (details.md P11, P12); ids within range
  3. worst PERCENT DISCREPANCY <= --tol in the GWF VOLUME tables and the WATER MOVER tables
     (needs OC printrecord BUDGET ALL; a missing table is a SKIP)
  4. mover balance, every saved step, from the MVR budget file (SKIP without it; MOVER-FLOW, q < 0 = leaves the
     provider): per provider feature, the moved water = the provider's TO-MVR term (WEL/DRN/RIV/GHB:
     GWF '<TYPE>-TO-MVR' by list row; MAW RATE/CONSTANT/FW-RATE-TO-MVR; SFR TO-MVR; LAK TO-MVR per
     lake, outlet -> lake; UZF REJ-INF-TO-MVR + GWF UZF-GWD-TO-MVR); per receiver feature, the received
     water = its FROM-MVR term; |diff| <= rtol * largest mover rate. Prints the moved volume per
     mover and stress period.
  5. mover rule, every step printed in the .lst ("WATER MOVER PACKAGE (MVR) FLOW RATES", needs MVR
     print_flows + OC printrecord BUDGET ALL): with Qa = AVAILABLE (what the provider still has)
     and Qp = the provider total (first mover of that provider in the step):
       FACTOR min(v*Qp, Qa) | EXCESS max(Qa - v, 0) | THRESHOLD v if Qa >= v else 0 | UPTO min(Qa, v)
     FACTOR v > 1 FAILs (a rate given as a fraction, P1); EXCESS/THRESHOLD/UPTO v < 1 WARNs.
     WARN (one line per mover, with the count of such periods) for a mover that moves 0 in every
     printed step of a period although its provider had water available, or whose WEL/MAW provider did
     not pump (P1, P2, P6); UZF/SFR/LAK/DRN/RIV/GHB movers whose provider had nothing available (e.g. no
     rejected infiltration) are listed in one INFO line.
  6. WEL/DRN/RIV/GHB provider ids are list ROWS: when MVR reuses movers in a period where the
     provider's list was redefined, the row must still be the same cell (P5, FAIL if not)
  7. --gwt / --gwe (MVT / MVE): the transport model has MVT/MVE; every advanced provider/receiver
     (SFR, LAK, MAW, UZF) has its SFT/LKT/MWT/UZT (SFE/LKE/MWE/UZE) with FLOW_PACKAGE_NAME = its pname
     (P9); transport budget discrepancy <= --tol; per mover and step, the MVT/MVE flow = Q_water x C
     of the provider (APT concentration file, or the transport cell for WEL/DRN; x rho_w c_w for
     energy) within rtol; per APT feature TO-MVR / FROM-MVR = the sum of the MVT/MVE flows.
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

import flopy
import numpy as np

STANDARD = ("WEL6", "DRN6", "RIV6", "GHB6")
APT = {"GWT6": {"SFR6": "SFT6", "LAK6": "LKT6", "MAW6": "MWT6", "UZF6": "UZT6"},
       "GWE6": {"SFR6": "SFE6", "LAK6": "LKE6", "MAW6": "MWE6", "UZF6": "UZE6"}}


# ------------------------------------------------------------------------------ input parsing
def strip(line):
    return re.split(r"[#!]", line, 1)[0].strip()


def lines_of(p: Path):
    try:
        return [strip(l) for l in p.read_text(errors="replace").splitlines()]
    except OSError:
        return []


def blocks(lines, name):
    """[(header tokens, [row tokens...])] of every BEGIN name ... END name block."""
    out, cur = [], None
    for l in lines:
        t = l.split()
        if not t:
            continue
        u = [x.upper() for x in t]
        if u[0] == "BEGIN" and len(u) > 1 and u[1] == name.upper():
            cur = (t[2:], [])
            continue
        if u[0] == "END" and len(u) > 1 and u[1] == name.upper():
            if cur is not None:
                out.append(cur)
            cur = None
            continue
        if cur is not None:
            cur[1].append([x.strip("'\"") for x in t])
    return out


def rows(lines, name):
    return [r for _, rr in blocks(lines, name) for r in rr]


def fileout(lines, key):
    for r in rows(lines, "options"):
        if len(r) >= 3 and r[0].upper() == key.upper() and r[1].upper() == "FILEOUT":
            return r[2]
    return None


def has_opt(lines, key):
    return any(r and r[0].upper() == key.upper() for r in rows(lines, "options"))


def models(ws: Path):
    """{NAME: (mtype, nam path, [(ftype, fname, pname)])}."""
    out = {}
    for r in rows(lines_of(ws / "mfsim.nam"), "models"):
        if len(r) < 2:
            continue
        mtype, nam = r[0].upper(), r[1]
        mname = r[2] if len(r) > 2 else Path(nam).stem
        pk, count = [], {}
        for p in rows(lines_of(ws / nam), "packages"):
            ft = p[0].upper()
            count[ft] = count.get(ft, 0) + 1
            pk.append((ft, p[1], (p[2] if len(p) > 2 else f"{ft[:-1]}-{count[ft]}").upper()))
        out[mname.upper()] = (mtype, ws / nam, pk)
    return out


def nper_of(ws: Path):
    for p in rows(lines_of(ws / "mfsim.nam"), "timing"):
        if p[0].upper() == "TDIS6":
            for r in rows(lines_of(ws / p[1]), "dimensions"):
                if r[0].upper() == "NPER":
                    return int(r[1])
    return 1


def period_blocks(lines, nper):
    """{kper (1-based): rows} as given; MF6 reuses the last block for periods without one."""
    given = {}
    for hdr, rr in blocks(lines, "period"):
        if hdr:
            given[int(hdr[0])] = rr
    return given


def active_by_period(given, nper):
    """[(kper, rows, source_kper)] with MF6's rule: a period without a block reuses the previous one."""
    out, cur, src = [], [], None
    for k in range(1, nper + 1):
        if k in given:
            cur, src = given[k], k
        out.append((k, cur, src))
    return out


# ------------------------------------------------------------------------------ budget helpers
def nonempty(path: Path) -> bool:
    """The output file exists and holds data (MF6 creates a named output file even when it saves nothing)."""
    return path.exists() and path.stat().st_size > 0


def cbc(path: Path):
    """CellBudgetFile, or None if the file is missing or empty (named in the input, nothing saved)."""
    if not nonempty(path):
        return None
    try:
        return flopy.utils.CellBudgetFile(str(path), precision="double")
    except Exception:
        return flopy.utils.CellBudgetFile(str(path))


def txt(b):
    return (b.decode() if isinstance(b, bytes) else str(b)).strip().upper()


def records(cb, text, pk=None, pk2=None):
    """{(kper, kstp): [data, ...]} for record `text` (paknam == pk / paknam2 == pk2 if given)."""
    out = defaultdict(list)
    for i, r in enumerate(cb.recordarray):
        if txt(r["text"]) != text.upper():
            continue
        if pk is not None and txt(r["paknam"]) != pk.upper():
            continue
        if pk2 is not None and txt(r["paknam2"]) != pk2.upper():
            continue
        out[(int(r["kper"]), int(r["kstp"]))].append(cb.get_record(i))
    return out


def totims(cb):
    return {(int(r["kper"]), int(r["kstp"])): (float(r["totim"]), float(r["delt"])) for r in cb.recordarray}


def budget_tables(lst: str, header: str):
    """worst |PERCENT DISCREPANCY| and count of tables whose title starts with header."""
    worst, n = 0.0, 0
    for blk in re.split(r"\n\s*(?=\S.* BUDGET FOR ENTIRE MODEL)", lst):
        if not blk.lstrip().startswith(header):
            continue
        tin = re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", blk)
        tout = re.findall(r"TOTAL OUT =\s*([-+0-9.Ee]+)", blk)
        pdc = re.findall(r"PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)", blk)
        if not (tin and tout and pdc):
            continue
        n += 1
        if abs(float(tin[-1])) + abs(float(tout[-1])) > 1e-10:
            worst = max(worst, abs(float(pdc[-1])))
    return worst, n


# ------------------------------------------------------------------------------ main
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf")
    ap.add_argument("--gwt")
    ap.add_argument("--gwe")
    ap.add_argument("--tol", type=float, default=1.0, help="percent discrepancy limit")
    ap.add_argument("--rtol", type=float, default=1e-6, help="mover balance, relative to the largest rate")
    a = ap.parse_args()
    ws = a.ws
    res: list[tuple[str, bool | None | str, str]] = []   # None = WARN; "SKIP" / "INFO" as given

    def add(name, ok, detail=""):
        res.append((name, ok, detail))

    sim_lst = (ws / "mfsim.lst").read_text(errors="replace") if (ws / "mfsim.lst").exists() else ""
    if "Normal termination" not in sim_lst:
        ls = sim_lst.splitlines()
        s = next((i for i, l in enumerate(ls) if "ERROR REPORT" in l.upper()), max(len(ls) - 15, 0))
        print("[FAIL] normal termination\n" + "\n".join(ls[s:s + 15]))
        return 1
    add("normal termination", True)

    mods = models(ws)
    gwfs = [n for n, m in mods.items() if m[0] == "GWF6" and (a.gwf is None or n == a.gwf.upper())]
    if not gwfs:
        print("[FAIL] no GWF model" + (f" named {a.gwf}" if a.gwf else ""))
        return 1
    gname = gwfs[0]
    _, gnam, gpk = mods[gname]
    mvrs = [p for p in gpk if p[0] == "MVR6"]
    if not mvrs:
        print(f"[FAIL] GWF model {gname} has no MVR package")
        return 1
    mvr_lines = lines_of(ws / mvrs[0][1])
    by_pname = {p[2]: p for p in gpk}
    nper = nper_of(ws)
    modelnames = has_opt(mvr_lines, "MODELNAMES")

    # ---------------------------------------------------------------- 2. packages + MOVER option
    listed = [r[-1].upper() for r in rows(mvr_lines, "packages")]
    given = period_blocks(mvr_lines, nper)
    active = active_by_period(given, nper)
    movers_all = []                        # (kper, i, prov, id1, recv, id2, type, value, src_kper)
    for k, rr, src in active:
        for i, r in enumerate(rr):
            if modelnames:
                r = [r[1], r[2], r[4], r[5], r[6], r[7]]
            movers_all.append((k, i, r[0].upper(), int(r[1]), r[2].upper(), int(r[3]), r[4].upper(),
                               float(r[5]), src))
    used = sorted({m[2] for m in movers_all} | {m[4] for m in movers_all})
    bad = []
    for pn in sorted(set(listed) | set(used)):
        if pn not in by_pname:
            bad.append(f"{pn} is not a package of {gname} (pnames: {', '.join(sorted(by_pname))}) (P12)")
        elif not has_opt(lines_of(ws / by_pname[pn][1]), "MOVER"):
            bad.append(f"{pn} has no MOVER option (P11)")
        elif pn not in listed:
            bad.append(f"{pn} is used in a PERIOD block but not in the PACKAGES block")
    add("every MVR provider/receiver package exists and has MOVER", not bad, "; ".join(bad))
    extra = [p[2] for p in gpk if p[0] != "MVR6" and p[2] not in listed and has_opt(lines_of(ws / p[1]), "MOVER")]
    if extra:
        add("MOVER packages not in MVR", "INFO", f"{', '.join(extra)} have MOVER but no mover (harmless)")
    if bad:
        return report(res)
    ftype = {pn: by_pname[pn][0] for pn in used}
    for k, rr, src in active:
        if src is not None and src != k:
            print(f"  period {k}: no MVR PERIOD block -> reuses the {len(rr)} mover(s) of period {src} (P3)")
        elif src == k and not rr:
            print(f"  period {k}: empty MVR PERIOD block -> no movers")

    # ---------------------------------------------------------------- 3. discrepancies
    glst = (gnam.parent / f"{gname.lower()}.lst")
    glst = glst if glst.exists() else next(iter(ws.glob(f"{gname.lower()}*.lst")), None) or \
        next((p for p in ws.glob("*.lst") if p.name != "mfsim.lst"), None)
    lst = glst.read_text(errors="replace") if glst else ""
    w, n = budget_tables(lst, "VOLUME BUDGET")
    add(f"GWF VOLUME budget discrepancy <= {a.tol}%", (w <= a.tol) if n else "SKIP",
        f"worst {w:.3g}% over {n} tables" if n else "no VOLUME table in the .lst (OC printrecord BUDGET)")
    w, n = budget_tables(lst, "WATER MOVER BUDGET")
    add(f"WATER MOVER budget discrepancy <= {a.tol}%", (w <= a.tol) if n else "SKIP",
        f"worst {w:.3g}% over {n} tables" if n else "no WATER MOVER table in the .lst (OC printrecord BUDGET ALL)")

    # ---------------------------------------------------------------- 4. mover balance
    bud = fileout(mvr_lines, "BUDGET")
    if bud is not None and not nonempty(ws / bud):
        bud = None                                    # named but missing/empty: SKIP below
    flows = defaultdict(dict)       # (kper,kstp) -> {(prov, id1, recv, id2): q >= 0}
    gcbc_name = next((fileout(lines_of(ws / p[1]), "BUDGET") for p in gpk if p[0] == "OC6"), None)
    gcb = cbc(ws / gcbc_name) if gcbc_name else None
    outlet_lake = {}
    for pn in used:
        if ftype[pn] == "LAK6":
            for r in rows(lines_of(ws / by_pname[pn][1]), "outlets"):
                outlet_lake[(pn, int(r[0]))] = int(r[1])

    def feature_of(pn, idn):
        return outlet_lake.get((pn, idn), idn) if ftype[pn] == "LAK6" else idn

    if bud is None:
        add("MVR budget file", "SKIP", "MVR has no BUDGET FILEOUT: the mover balance (moved = provider TO-MVR = "
            "receiver FROM-MVR) is not checked; add budget_filerecord='<model>.mvr.bud'")
    else:
        mb = cbc(ws / bud)
        tt = totims(mb)
        signs_ok = True
        for i, r in enumerate(mb.recordarray):
            if txt(r["text"]) != "MOVER-FLOW":
                continue
            d = mb.get_record(i)
            key = (int(r["kper"]), int(r["kstp"]))
            for n1, n2, q in d:
                signs_ok &= q <= 1e-12
                k = (txt(r["paknam"]), int(n1), txt(r["paknam2"]), int(n2))
                flows[key][k] = flows[key].get(k, 0.0) - float(q)
        add("MOVER-FLOW q <= 0 (leaves the provider)", signs_ok, "" if signs_ok else "positive MOVER-FLOW found")
        scale = max([abs(q) for f in flows.values() for q in f.values()] + [1e-30])
        tol = a.rtol * max(scale, 1.0)

        # package budget files and GWF cbc
        pbud = {}
        for pn in used:
            if ftype[pn] in ("SFR6", "LAK6", "MAW6", "UZF6"):
                f = fileout(lines_of(ws / by_pname[pn][1]), "BUDGET")
                pbud[pn] = cbc(ws / f) if f else None
        def provider_side(pn, key):
            """{feature id: TO-MVR magnitude} for provider package pn at (kper,kstp), or None if unreadable."""
            ft = ftype[pn]
            out = defaultdict(float)
            if ft in STANDARD or ft == "UZF6":
                if gcb is None:
                    return None
                term = "UZF-GWD-TO-MVR" if ft == "UZF6" else f"{ft[:-1]}-TO-MVR"
                for d in records(gcb, term, pk2=pn).get(key, []):
                    for row, q in enumerate(d["q"], 1):
                        out[row] += -float(q)
                if ft in STANDARD:
                    return out
            cb = pbud.get(pn)
            if cb is None:
                return None
            terms = {"SFR6": ["TO-MVR"], "LAK6": ["TO-MVR"], "UZF6": ["REJ-INF-TO-MVR"],
                     "MAW6": ["RATE-TO-MVR", "CONSTANT-TO-MVR", "FW-RATE-TO-MVR"]}[ft]
            for t in terms:
                for d in records(cb, t).get(key, []):
                    for n1, q in zip(d["node"], d["q"]):
                        out[int(n1)] += -float(q)
            return out

        def receiver_side(pn, key):
            cb = pbud.get(pn)
            if cb is None:
                return None
            out = defaultdict(float)
            for d in records(cb, "FROM-MVR").get(key, []):
                for n1, q in zip(d["node"], d["q"]):
                    out[int(n1)] += float(q)
            return out

        worst_p, worst_r, unread = (0.0, ""), (0.0, ""), set()
        for key in sorted(flows):
            prov, recv = defaultdict(float), defaultdict(float)
            for (p1, i1, p2, i2), q in flows[key].items():
                prov[(p1, feature_of(p1, i1))] += q
                recv[(p2, i2)] += q
            for pn in {p for p, _ in prov}:
                side = provider_side(pn, key)
                if side is None:
                    unread.add(f"{pn} (provider)")
                    continue
                for (p, fid), q in prov.items():
                    if p == pn and (abs(q - side.get(fid, 0.0)) > worst_p[0] or not worst_p[1]):
                        worst_p = (abs(q - side.get(fid, 0.0)), f"{pn} {fid} at kper,kstp {key}: moved {q:.6g} vs "
                                                                   f"TO-MVR {side.get(fid, 0.0):.6g}")
                for fid, v in side.items():                     # TO-MVR without a mover record
                    if (pn, fid) not in prov and abs(v) > worst_p[0]:
                        worst_p = (abs(v), f"{pn} {fid} at {key}: TO-MVR {v:.6g} but no MOVER-FLOW")
            for pn in {p for p, _ in recv}:
                side = receiver_side(pn, key)
                if side is None:
                    unread.add(f"{pn} (receiver)")
                    continue
                for (p, fid), q in recv.items():
                    if p == pn and (abs(q - side.get(fid, 0.0)) > worst_r[0] or not worst_r[1]):
                        worst_r = (abs(q - side.get(fid, 0.0)), f"{pn} {fid} at {key}: received {q:.6g} vs "
                                                                   f"FROM-MVR {side.get(fid, 0.0):.6g}")
        add("provided = provider TO-MVR, per feature and step", worst_p[0] <= tol,
            f"worst |diff| {worst_p[0]:.3g} (tol {tol:.3g}): {worst_p[1]}")
        add("received = receiver FROM-MVR, per feature and step", worst_r[0] <= tol,
            f"worst |diff| {worst_r[0]:.3g} (tol {tol:.3g}): {worst_r[1]}")
        if unread:
            add("package budget files for the mover balance", "SKIP", "not saved, so these sides are not checked: "
                + ", ".join(sorted(unread)) + " (add budget_filerecord to the package / BUDGET to OC)")
        # moved volume per mover and period
        vol = defaultdict(float)
        for key, f in flows.items():
            for k, q in f.items():
                vol[(key[0],) + k] += q * tt[key][1]
        print("  moved volume per stress period (m3; rates are exact per step in the MVR budget file):")
        for k in sorted(vol):
            per = [tt[x][1] for x in tt if x[0] == k[0]]
            print(f"    period {k[0]}: {k[1]} {k[2]} -> {k[3]} {k[4]}: {vol[k]:.6g}  (mean {vol[k] / sum(per):.6g}/d)")

    # ---------------------------------------------------------------- 5. mover rule from the .lst
    tabs = re.findall(r"WATER MOVER PACKAGE \(MVR\) FLOW RATES\s+PERIOD\s+(\d+)\s+STEP\s+(\d+)\s*\n(.*?)\n\s*\n",
                      lst, re.S)
    rule_bad, nrow, dead = [], 0, defaultdict(lambda: [0.0, 0.0])
    val_bad = sorted({f"{m[2]} {m[3]} -> {m[4]} {m[5]} FACTOR {m[7]:g}" for m in movers_all
                      if m[6] == "FACTOR" and (m[7] > 1.0 + 1e-12 or m[7] < 0)})
    add("FACTOR values are fractions 0..1 (P1)", not val_bad,
        "; ".join(val_bad) + " -> MF6 caps at the available rate: a RATE was given as FACTOR?" if val_bad else "")
    small = sorted({f"{m[2]} {m[3]} -> {m[4]} {m[5]} {m[6]} {m[7]:g}" for m in movers_all
                    if m[6] != "FACTOR" and 0 < m[7] < 1.0})
    if small:
        add("EXCESS/THRESHOLD/UPTO values are rates (P1)", None, "; ".join(small) + " looks like a fraction")
    if not tabs:
        add("mover rule (FACTOR/EXCESS/THRESHOLD/UPTO)", "SKIP",
            "no MVR FLOW RATES table in the .lst: set MVR print_flows and OC printrecord BUDGET ALL to check it")
    else:
        for kp, ks, body in tabs:
            kp = int(kp)
            act = [m for m in movers_all if m[0] == kp]
            lines = [l for l in body.splitlines() if re.match(r"^\s*\d+\s+\S+/\S+", l)]
            total = {}
            for l in lines:
                t = l.split()
                i, prov, pid, qa, qp, recv, rid = int(t[0]), t[1], int(t[2]), float(t[3]), float(t[4]), t[5], int(t[6])
                if i - 1 >= len(act):
                    rule_bad.append(f"period {kp}: table row {i} has no input mover")
                    continue
                m = act[i - 1]
                if prov.split("/")[-1].upper() != m[2] or pid != m[3] or recv.split("/")[-1].upper() != m[4] or rid != m[5]:
                    rule_bad.append(f"period {kp} step {ks} row {i}: table {prov} {pid} -> {recv} {rid} "
                                    f"differs from the input {m[2]} {m[3]} -> {m[4]} {m[5]}")
                    continue
                qtot = total.setdefault((m[2], m[3]), qa)
                typ, v = m[6], m[7]
                if typ == "FACTOR":
                    exp = min(v * qtot, qa)
                elif typ == "EXCESS":
                    exp = max(qa - v, 0.0)
                elif typ == "THRESHOLD":
                    if abs(qa - v) <= 2e-3 * max(abs(v), 1e-30):
                        continue                               # printed Qa too close to the threshold
                    exp = v if qa >= v else 0.0
                else:
                    exp = min(qa, v)
                nrow += 1
                if abs(qp - exp) > 2e-3 * max(abs(exp), abs(qp), 1e-3 * qtot) + 1e-6:
                    rule_bad.append(f"period {kp} step {ks}: {m[2]} {m[3]} -> {m[4]} {m[5]} {typ} {v:g}: "
                                    f"available {qa:g}, provided {qp:g}, rule gives {exp:.4g}")
                dk = (kp, m[2], m[3], m[4], m[5], typ, v)
                dead[dk][0] += abs(qp)
                dead[dk][1] = max(dead[dk][1], qa)
        add("mover rule (FACTOR/EXCESS/THRESHOLD/UPTO) per mover and printed step", not rule_bad,
            f"{nrow} rows checked" + ("; " + "; ".join(rule_bad[:3]) if rule_bad else ""))
        # one line per mover (not per mover and period): periods in which it moved 0 in every printed step
        idle: dict = {}
        for dk, (s, qa) in sorted(dead.items()):
            mk = dk[1:5]
            e = idle.setdefault(mk, {"periods": [], "nper": 0, "rules": set(), "qa": 0.0})
            e["nper"] += 1
            if s == 0.0:
                e["periods"].append(dk[0])
                e["rules"].add(f"{dk[5]} {dk[6]:g}")
                e["qa"] = max(e["qa"], qa)
        idle0 = []
        for mk, e in idle.items():
            if e["periods"]:
                ps = e["periods"]
                pl = ", ".join(str(k) for k in ps[:8]) + (", ..." if len(ps) > 8 else "")
                # water was there but the rule moved none (a wrong rule or value?), or a well provider that did
                # not pump (an injection well moves nothing, P6): WARN. A UZF/SFR/LAK/DRN/RIV/GHB provider with
                # nothing available (no rejected infiltration, no outflow) is a hydrologic state: INFO.
                if e["qa"] > 0.0 or ftype.get(mk[0]) in ("WEL6", "MAW6"):
                    add(f"{mk[0]} {mk[1]} -> {mk[2]} {mk[3]} moves water", None,
                        f"moved 0 in every printed step of {len(ps)} of {e['nper']} periods (period {pl}; "
                        f"{', '.join(sorted(e['rules']))}, largest available {e['qa']:g}): intended? (P1, P2, P6)")
                else:                      # the provider had nothing to give: idle, not broken
                    idle0.append(f"{mk[0]} {mk[1]} -> {mk[2]} {mk[3]}")
        if idle0:
            add("idle movers", "INFO", f"{len(idle0)} movers moved 0 in every printed step of some periods because "
                f"their provider had no water to move (largest available 0), e.g. {'; '.join(idle0[:3])}")

    # ---------------------------------------------------------------- 6. list-row ids of standard providers
    row_bad = []
    for pn in used:
        if ftype[pn] not in STANDARD:
            continue
        plist = period_blocks(lines_of(ws / by_pname[pn][1]), nper)
        pact = {k: rr for k, rr, _ in active_by_period(plist, nper)}
        for m in movers_all:
            if m[2] != pn or m[8] is None or m[8] == m[0]:
                continue
            src_rows, now_rows = pact.get(m[8], []), pact.get(m[0], [])
            if m[3] - 1 < len(src_rows) and (m[3] - 1 >= len(now_rows) or src_rows[m[3] - 1][:3] != now_rows[m[3] - 1][:3]):
                row_bad.append(f"period {m[0]} reuses the period-{m[8]} mover {pn} {m[3]}, but row {m[3]} of {pn} is "
                               f"{' '.join(src_rows[m[3] - 1][:3])} in period {m[8]} and "
                               f"{' '.join(now_rows[m[3] - 1][:3]) if m[3] - 1 < len(now_rows) else 'missing'} now")
    add("reused movers still point at the same WEL/DRN/RIV/GHB row (P5)", not row_bad, "; ".join(sorted(set(row_bad))[:3]))

    # ---------------------------------------------------------------- 7. MVT / MVE
    for flag, tname in (("gwt", a.gwt), ("gwe", a.gwe)):
        if tname:
            transport_checks(ws, mods, tname.upper(), flag, flows, used, ftype, feature_of, gcb, by_pname, a, add)
    return report(res)


def transport_checks(ws, mods, tname, flag, flows, used, ftype, feature_of, gcb, by_pname, a, add):
    if tname not in mods:
        add(f"{flag.upper()} model {tname}", False, "not in mfsim.nam")
        return
    mtype, tnam, tpk = mods[tname]
    heat = mtype == "GWE6"
    mv = [p for p in tpk if p[0] == ("MVE6" if heat else "MVT6")]
    if not mv:
        add(f"{tname} has {'MVE' if heat else 'MVT'}", False, "MF6 stops without it (P14)")
        return
    apt_of, missing = {}, []
    for pn in used:
        want = APT[mtype].get(ftype[pn])
        if want is None:
            continue
        hit = None
        for ft, fn, apn in tpk:
            if ft != want:
                continue
            fp = next((r[1] for r in rows(lines_of(ws / fn), "options") if r[0].upper() == "FLOW_PACKAGE_NAME"), apn)
            if fp.upper() == pn:
                hit = (fn, apn)
        if hit is None:
            missing.append(f"{pn} has no {want[:-1]} (FLOW_PACKAGE_NAME {pn})")
        else:
            apt_of[pn] = hit
    add(f"every advanced MVR package has its {'SFE/LKE/MWE/UZE' if heat else 'SFT/LKT/MWT/UZT'} (P9)", not missing,
        "; ".join(missing) + (": solute/heat sent to it vanishes, its outflow carries the cell value" if missing else ""))
    tl = next(iter(ws.glob(f"{tname.lower()}.lst")), None)
    if tl:
        w, n = budget_tables(tl.read_text(errors="replace"), "ENERGY BUDGET" if heat else "MASS BUDGET")
        add(f"{tname} budget discrepancy <= {a.tol}%", (w <= a.tol) if n else "SKIP",
            f"worst {w:.3g}% over {n} tables" if n else "no budget table in the .lst (OC printrecord BUDGET)")
    bname = fileout(lines_of(ws / mv[0][1]), "BUDGET")
    if not bname:
        add(f"{'MVE' if heat else 'MVT'} budget file", "SKIP", "no BUDGET FILEOUT: the moved mass/energy is not "
            "checked (add budget_filerecord)")
        return
    tb = cbc(ws / bname)
    if tb is None:
        add(f"{'MVE' if heat else 'MVT'} budget file", "SKIP", f"{bname} is empty or missing: the moved mass/energy "
            "is not checked")
        return
    rho_c = 1.0
    if heat:
        est = next((p for p in tpk if p[0] == "EST6"), None)
        opts = {r[0].upper(): r[1] for r in rows(lines_of(ws / est[1]), "options") if len(r) > 1} if est else {}
        rho_c = float(opts.get("DENSITY_WATER", 1000.0)) * float(opts.get("HEAT_CAPACITY_WATER", 4184.0))
    text = "MVE-FLOW" if heat else "MVT-FLOW"
    cvar = "TEMPERATURE" if heat else "CONCENTRATION"
    tflows = defaultdict(dict)
    times = {}
    for i, r in enumerate(tb.recordarray):
        if txt(r["text"]) != text:
            continue
        key = (int(r["kper"]), int(r["kstp"]))
        times[key] = float(r["totim"])
        for n1, n2, q in tb.get_record(i):
            k = (txt(r["paknam"]), int(n1), txt(r["paknam2"]), int(n2))
            tflows[key][k] = tflows[key].get(k, 0.0) + float(q)
    # provider concentration sources
    conc = {}
    for pn, (fn, apn) in apt_of.items():
        f = fileout(lines_of(ws / fn), cvar)
        conc[pn] = flopy.utils.HeadFile(str(ws / f), text=cvar) if f and nonempty(ws / f) else None
    ucn_name = next((fileout(lines_of(ws / p[1]), cvar) for p in tpk if p[0] == "OC6"), None)
    ucn = flopy.utils.HeadFile(str(ws / ucn_name), text=cvar) if ucn_name and nonempty(ws / ucn_name) else None

    def cval(hf, t, idx):
        tt = np.asarray(hf.get_times())
        j = int(np.argmin(np.abs(tt - t)))
        if abs(tt[j] - t) > 1e-6 * max(1.0, abs(t)):
            return None
        return float(np.asarray(hf.get_data(totim=tt[j])).ravel()[idx])

    worst, nchk, skipped = (0.0, ""), 0, set()
    for key, f in flows.items():
        if key not in tflows:
            continue
        t = times[key]
        for (p1, i1, p2, i2), q in f.items():
            m = tflows[key].get((p1, i1, p2, i2), 0.0)
            if ftype[p1] in STANDARD:
                cells = records(gcb, f"{ftype[p1][:-1]}-TO-MVR", pk2=p1).get(key, []) if gcb else []
                if not cells or ucn is None:
                    skipped.add(p1)
                    continue
                c = cval(ucn, t, int(cells[0]["node"][i1 - 1]) - 1)
            elif p1 in conc and conc[p1] is not None:
                c = cval(conc[p1], t, feature_of(p1, i1) - 1)
            else:
                c = None
            if c is None:
                skipped.add(p1)
                continue
            exp = q * c * rho_c
            nchk += 1
            if abs(m - exp) >= worst[0]:
                worst = (abs(m - exp), f"{p1} {i1} -> {p2} {i2} at t={t:g}: {text} {m:.6g} vs Q x "
                                       f"{'rho c T' if heat else 'C'} = {q:.6g} x {c * rho_c:.6g} = {exp:.6g}")
    tscale = max([abs(v) for f in tflows.values() for v in f.values()] + [1e-30])
    add(f"{text} = Q x provider {'rho_w c_w T' if heat else 'C'}, per mover and step", worst[0] <= a.rtol * max(tscale, 1.0) + 1e-9
        if nchk else "SKIP", f"{nchk} checked, worst |diff| {worst[0]:.3g}: {worst[1]}" if nchk else "nothing checkable" +
        (f" (no C for {', '.join(sorted(skipped))})" if skipped else "") + (" (no MVR budget file)" if not flows else ""))
    # APT TO-MVR / FROM-MVR vs the MVT flows
    worst, nchk = (0.0, ""), 0
    for pn, (fn, apn) in apt_of.items():
        f = fileout(lines_of(ws / fn), "BUDGET")
        if not f:
            continue
        cb = cbc(ws / f)
        if cb is None:
            continue
        for term, sign, side in (("TO-MVR", -1.0, 0), ("FROM-MVR", 1.0, 2)):
            for key, ds in records(cb, term).items():
                got = defaultdict(float)
                for d in ds:
                    for n1, q in zip(d["node"], d["q"]):
                        got[int(n1)] += sign * float(q)
                want = defaultdict(float)
                for (p1, i1, p2, i2), q in tflows.get(key, {}).items():
                    if side == 0 and p1 == pn:
                        want[feature_of(p1, i1)] += q
                    if side == 2 and p2 == pn:
                        want[i2] += q
                for fid in set(got) | set(want):
                    nchk += 1
                    dlt = abs(got.get(fid, 0.0) - want.get(fid, 0.0))
                    if dlt >= worst[0]:
                        worst = (dlt, f"{apn} {term} feature {fid} at {key}: {got.get(fid, 0.0):.6g} vs "
                                      f"{text} {want.get(fid, 0.0):.6g}")
    add(f"APT TO-MVR / FROM-MVR = sum of {text}", worst[0] <= a.rtol * max(tscale, 1.0) + 1e-9 if nchk else "SKIP",
        f"{nchk} checked, worst |diff| {worst[0]:.3g}: {worst[1]}" if nchk else "no APT budget file with TO-MVR / "
        "FROM-MVR records")


def report(res) -> int:
    """One line per check: ok True PASS, False FAIL, None WARN, or the tag itself ("SKIP", "INFO").
    Exit code 1 only if a check FAILed."""
    nfail = 0
    for name, ok, detail in res:
        tag = ok if isinstance(ok, str) else ("WARN" if ok is None else ("PASS" if ok else "FAIL"))
        nfail += ok is not None and not isinstance(ok, str) and not ok   # numpy bools too
        print(f"[{tag}] {name}" + (f"  ({detail})" if detail else ""))
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())

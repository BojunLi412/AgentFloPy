"""Post-run checks for a MODFLOW 6 model with SFR (and optionally GWT + SFT). Exit code 1 if any check FAILs.
[SKIP] = not checked (an output file or option is missing; the line says what to add), [INFO] = a fact or a
convention note, [WARN] = worth a look; none of them makes the exit code 1.

Usage:
  python check_sfr.py WS [--gwf gwf] [--sfr SFR-1] [--tol 1] [--allow-dry] [--manning]
                         [--gwt gwt [--sft SFT-1]] [--mixing]
                         [--depletion Q DIST T S [LAMBDA]] [--tmin T] [--dtol 0.03]

Checks:
  1. mfsim.lst reports Normal termination (prints the ERROR REPORT block if not); the
     WARNING REPORT is printed (e.g. the deprecated UNIT_CONVERSION)
  2. worst model-level budget PERCENT DISCREPANCY <= --tol for GWF (and GWT with --gwt);
     needs printrecord BUDGET in OC (SKIP without it)
  3. Manning units: the SFR time conversion (TIME_CONVERSION, or UNIT_CONVERSION/86400 when
     the old option is used) equals seconds per TDIS time unit (DAYS -> 86400).  (P1)
     TDIS UNDEFINED: INFO if the factor is the seconds of a known unit (e.g. 86400 = days), WARN
     if there is no conversion at all (Manning then runs in seconds).
  4. network: every connection is mirrored with the opposite sign, no reach is its own
     neighbour; INFLOW on a reach that has upstream neighbours is flagged (P11, P5)
  5. SFR mass balance, every reach and every saved step, from the SFR budget file (checks 5-7
     are SKIPPED without BUDGET FILEOUT; 6 and 7 also without STAGE FILEOUT):
     upstream inflow + ext-inflow + runoff + rainfall + gwf - evaporation - outflow
     - ext-outflow - storage (+ mover) = 0, relative to the reach throughput (<= 1e-4; v2.6.3: at least 1e-3
       of the run's peak reach throughput, so round-off on ~zero flow is not judged on its own), and the
     package total: ext-inflow + runoff + rainfall + gwf(net) - evap - ext-outflow - storage = 0
  6. leakage sign and size vs stage and head (last step): SFR 'GWF' q = -C*(stage - max(h, rbot)),
     C = rhk*rwid*rlen/rbth; q < 0 = stream loses to the aquifer. A reach that runs out of
     water may leak less (|q| <= C*(...)); a dry reach (stage -1e30 in the stage file) must
     have q >= 0 (it can only gain). Reaches in constant-head (CHD) cells are left out: MF6
     books no leakage there (q = 0, INFO). The GWF budget 'SFR' term must equal minus the SFR
     'GWF' term (aquifer vs stream sign convention).
  7. dry reaches (last step): FAIL unless --allow-dry  (P6)
  8. --manning: depth vs wide-rectangular Manning depth at the mean of reach inflow and
     outflow, <= 1 % for every wet reach (rectangular channels, no cross-section tables)
  9. --gwt: SFT reach mass balance (<= 1e-4 relative); if SFR loses water to the aquifer
     the GWT model must have an SFT whose FLOW_PACKAGE_NAME is this SFR package (one SFT per
     SFR package: a copied SFT naming another SFR does not count) or an SSM entry for SFR
     (else stream water enters at C = 0, P11); two SFTs naming the same SFR FAIL; SFT 'GWF'
     mass has the same sign as SFR 'GWF' water.
     --mixing: steady mixing C_n * (outflow_n) = sum of inflow masses (upstream reaches at
     their concentration, INFLOW at its SFT concentration, groundwater gain at the aquifer
     cell concentration), max relative error <= 1e-3 (last step)
 10. --depletion Q DIST T S [LAMBDA]: stream depletion (change of net stream->aquifer
     leakage since the last step before pumping, / |Q|) vs Hunt (1999)
       dQ/Q = erfc(u) - exp(-u^2) erfcx(sqrt(L^2 t/(4 S T)) + u),  u = sqrt(S d^2/(4 T t)),
     L = streambed conductance per stream length = rhk*rwid/rbth (m/d); omit LAMBDA for
     Glover-Balmer (erfc(u)). Pass: max |error| <= --dtol (fraction of Q) for t >= --tmin.
       (verified template: see details.md P9; T off by 20 % fails)
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import flopy
import numpy as np
from scipy.special import erfc, erfcx

ZERO_FLOW = 1e-3        # a residual is judged against at least this share of the run's peak throughput (v2.6.3)

SEC = {"SECONDS": 1.0, "MINUTES": 60.0, "HOURS": 3600.0, "DAYS": 86400.0, "YEARS": 31557600.0}
DRY = -1e29


def model_budgets(lst: str, kind: str = "VOLUME"):
    """(TOTAL IN, PERCENT DISCREPANCY) of every model-level table ('VOLUME' for GWF, 'MASS' for GWT)."""
    out = []
    for blk in re.split(r"\n\s*(?=\S+ BUDGET FOR ENTIRE MODEL)", lst):
        if not blk.lstrip().startswith(f"{kind} BUDGET FOR ENTIRE MODEL"):
            continue
        tin = re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", blk)
        pdc = re.findall(r"PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)", blk)
        if tin and pdc:
            out.append((abs(float(tin[-1])), float(pdc[-1])))
    return out


def budget_check(res, lst_path: Path, kind: str, tol: float, label: str):
    lst = lst_path.read_text(errors="replace")
    steps = model_budgets(lst, kind)
    if not steps:
        res.append((f"{label} budget |%diff| <= {tol}", "SKIP", "no model BUDGET table in .lst (add printrecord BUDGET "
                    "to OC to check it)"))
        return
    big = max(t for t, _ in steps)
    live = [(t, p) for t, p in steps if t > 1e-6 * max(big, 1e-30)]
    worst = max(abs(p) for _, p in live) if live else 0.0
    res.append((f"{label} budget |%diff| <= {tol}", worst <= tol, f"max={worst:.3g}% over {len(live)} steps"))


def pkg_file(ws: Path, model: str, ftype: str, pname: str) -> Path:
    """File of package `pname` (or the first of type ftype) from the model name file."""
    nam = (ws / f"{model}.nam").read_text()
    blk = nam[nam.upper().find("BEGIN PACKAGES"):]
    rows = [l.split() for l in blk.splitlines()[1:] if l.strip() and not l.strip().upper().startswith("END")]
    rows = [r for r in rows if r[0].upper().startswith(ftype)]
    for r in rows:
        if len(r) > 2 and r[2].upper() == pname.upper():
            return ws / r[1]
    if not rows:
        raise SystemExit(f"no {ftype} package in {model}.nam")
    return ws / rows[0][1]


def sft_packages(ws: Path, gwt: str) -> list[tuple[str, Path, str]]:
    """(pname, file, flow package name) of every SFT package of GWT model gwt. Without FLOW_PACKAGE_NAME MF6
    ties an SFT to the SFR package of the same name."""
    nam = (ws / f"{gwt}.nam").read_text(errors="replace")
    m = re.search(r"BEGIN\s+PACKAGES(.*?)END\s+PACKAGES", nam, re.S | re.I)
    out, n = [], 0
    for l in (m.group(1).splitlines() if m else []):
        r = l.split("#")[0].replace("'", "").replace('"', "").split()
        if not r or r[0].upper() != "SFT6":
            continue
        n += 1
        pname = (r[2] if len(r) > 2 else f"SFT-{n}").upper()
        f = re.search(r"^\s*FLOW_PACKAGE_NAME\s+(\S+)", (ws / r[1]).read_text(errors="replace"), re.I | re.M)
        out.append((pname, ws / r[1], f.group(1).strip("'\"").upper() if f else pname))
    return out


def option(text: str, key: str):
    m = re.search(rf"^\s*{key}\s+(?:FILEOUT\s+)?(\S+)", text, re.I | re.M)
    return m.group(1) if m else None


def read_sfr(path: Path, ncell: int):
    """packagedata, connections {reach(1-based): [ic...]}, options text, inflow reaches (1-based).
    ncell = number of cellid integers (DIS 3, DISV 2, DISU 1)."""
    txt = path.read_text()

    def block(name):
        m = re.search(rf"BEGIN\s+{name}\b(.*?)END\s+{name}", txt, re.S | re.I)
        return [l.split("#")[0].split() for l in (m.group(1).splitlines() if m else []) if l.split("#")[0].strip()]

    opts = re.search(r"BEGIN\s+options(.*?)END\s+options", txt, re.S | re.I).group(1)
    pk = {}
    for r in block("packagedata"):
        n = int(r[0])
        w = 1 if r[1].upper() == "NONE" else ncell
        c = r[1:1 + w]
        vals = r[1 + w:]
        pk[n] = dict(cellid=tuple(int(v) - 1 for v in c) if c[0].upper() != "NONE" else None,
                     rlen=float(vals[0]), rwid=float(vals[1]), rgrd=float(vals[2]), rtp=float(vals[3]),
                     rbth=float(vals[4]), rhk=float(vals[5]), man=float(vals[6]) if _isnum(vals[6]) else np.nan,
                     ncon=int(vals[7]), ustrf=float(vals[8]) if _isnum(vals[8]) else np.nan, ndv=int(vals[9]))
    conn = {int(r[0]): [int(float(v)) for v in r[1:]] for r in block("connectiondata")}
    inflow = sorted({int(r[0]) for r in re.findall(r"^\s*(\d+)\s+INFLOW\b", txt, re.I | re.M)})
    return pk, conn, opts, inflow


def chd_nodes(ws: Path, gwf: str) -> set:
    """0-based GWF node numbers of constant-head cells: from the 'CHD' records of the GWF budget file (save_flows),
    else from the CHD input (flopy). Empty set if neither can be read."""
    out = set()
    try:
        g = flopy.utils.CellBudgetFile(str(ws / f"{gwf}.cbc"))
        if any(r.decode().strip().upper() == "CHD" for r in g.get_unique_record_names()):
            for d in g.get_data(text="CHD"):
                out.update(int(n) - 1 for n in d["node"])
            return out
    except Exception:          # noqa: BLE001  no budget file: fall back to the input
        pass
    try:
        sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), load_only=["dis", "disv", "disu", "chd"], verbosity_level=0)
        m = sim.get_model(gwf)
        mg = m.modelgrid
        for p in m.packagelist:
            if p.package_type.lower() != "chd":
                continue
            for spd in (p.stress_period_data.get_data() or {}).values():
                if spd is None:
                    continue
                for cid in spd["cellid"]:
                    cid = tuple(int(v) for v in cid)
                    if len(cid) == 3:
                        out.add(int(mg.get_node([cid])[0]))
                    elif len(cid) == 2:
                        out.add(cid[0] * mg.ncpl + cid[1])
                    else:
                        out.add(cid[0])
    except Exception:          # noqa: BLE001
        pass
    return out


def rtp_check(res, pk: dict, grb) -> None:
    """rtp vs cell top (MF6 checks rtp - rbth >= cell bottom, but NOT rtp <= cell top) (P2); cellids from
    packagedata (0-based), unconnected reaches (NONE) skipped."""
    tb = np.asarray(grb.modelgrid.top_botm).reshape(len(grb.modelgrid.top_botm), -1)
    ncpl = tb.shape[1]
    above = []
    for n, p in pk.items():
        cid = p["cellid"]
        if cid is None:
            continue
        if len(cid) == 3:
            nrow_ncol = grb.modelgrid.ncol
            lay, icpl = cid[0], cid[1] * nrow_ncol + cid[2]
        elif len(cid) == 2:
            lay, icpl = cid
        else:
            lay, icpl = divmod(cid[0], ncpl)
        if lay < tb.shape[0] and icpl < ncpl and p["rtp"] > tb[lay, icpl] + 1e-6:
            above.append(f"reach {n}: rtp {p['rtp']:g} > cell top {tb[lay, icpl]:g}")
    res.append(("streambed top rtp <= cell top", not above,
                (f"{len(above)} reaches above the cell top: {above[:3]}. Fix: put each reach in the layer whose cell "
                 "holds the whole streambed (rtp .. rtp - rbth); with thin top layers make the layer under the "
                 "creek thick enough (e.g. one thicker top layer), or lower rtp only if the request allows it "
                 "(P2; step 2b HPK02: 74 reaches up to 1 m above their cells, depletion -5.6 %)") if above
                else "all reaches"))


def finish(res) -> int:
    """Print one line per check; exit code 1 only if a check FAILed (SKIP / INFO / WARN do not)."""
    for name, ok, info in res:
        tag = ok if isinstance(ok, str) else ("PASS" if ok else "FAIL")
        print(f"[{tag}] {name} {info}")
    return 1 if any(not isinstance(ok, str) and not ok for _, ok, _ in res) else 0   # numpy bools too


def _isnum(s):
    try:
        float(s)
        return True
    except ValueError:
        return False


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default="gwf")
    ap.add_argument("--sfr", default="SFR-1", help="SFR package name (pname)")
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--allow-dry", action="store_true")
    ap.add_argument("--manning", action="store_true")
    ap.add_argument("--gwt")
    ap.add_argument("--sft", default=None, help="SFT package name (default: the SFT whose FLOW_PACKAGE_NAME is --sfr)")
    ap.add_argument("--mixing", action="store_true")
    ap.add_argument("--depletion", nargs="+", type=float, metavar="Q DIST T S [LAMBDA]")
    ap.add_argument("--tmin", type=float, default=0.0)
    ap.add_argument("--dtol", type=float, default=0.03)
    a = ap.parse_args()
    ws = a.ws
    res: list[tuple[str, bool, str]] = []

    # 1. termination ---------------------------------------------------------------
    sim_lst = (ws / "mfsim.lst").read_text(errors="replace")
    if "Normal termination" not in sim_lst:
        lines = sim_lst.splitlines()
        s = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), max(len(lines) - 15, 0))
        print("[FAIL] normal termination\n" + "\n".join(lines[s:s + 15]))
        return 1
    res.append(("normal termination", True, ""))
    w = re.search(r"WARNING REPORT:(.*?)(?:Normal termination|\Z)", sim_lst, re.S)
    if w and w.group(1).strip():
        print("  mfsim.lst WARNING REPORT: " + " ".join(w.group(1).split())[:400])

    # 2. model budgets ---------------------------------------------------------------
    budget_check(res, ws / f"{a.gwf}.lst", "VOLUME", a.tol, "GWF")
    if a.gwt:
        budget_check(res, ws / f"{a.gwt}.lst", "MASS", a.tol, "GWT")

    # SFR input and output files -------------------------------------------------------
    grb = flopy.mf6.utils.MfGrdFile(str(ws / f"{a.gwf}.dis.grb"))
    ncell = {"DIS": 3, "DISV": 2, "DISU": 1}.get(str(grb.grid_type).upper(), 3)
    sfr_path = pkg_file(ws, a.gwf, "SFR", a.sfr)
    pk, conn, opts, inflow = read_sfr(sfr_path, ncell)
    nr = len(pk)
    bud_name, stg_name = option(opts, "BUDGET"), option(opts, "STAGE")
    # an output file can be named but empty (nothing saved): treat it as missing (SKIP), not as a crash
    full = lambda f: f is not None and (ws / f).exists() and (ws / f).stat().st_size > 0   # noqa: E731
    bud_name = bud_name if full(bud_name) else None
    stg_name = stg_name if full(stg_name) else None

    # 3. Manning units ---------------------------------------------------------------
    m = re.search(r"SIMULATION TIME UNIT IS (\w+)", sim_lst)
    tu = m.group(1).upper() if m else "UNDEFINED"
    tc = option(opts, "TIME_CONVERSION")
    uc = option(opts, "UNIT_CONVERSION")
    lcv = option(opts, "LENGTH_CONVERSION")
    # the time part of MF6's factor (gwf-sfr.f90 sfr_check_conversion): UNIT_CONVERSION alone without LENGTH_ /
    # TIME_CONVERSION; with them UNIT_CONVERSION (MF6 requires 1) x TIME_CONVERSION
    conv = (float(uc) if uc else 1.0) * (float(tc) if tc else 1.0) if (tc or lcv) else (float(uc) if uc else 1.0)
    want = SEC.get(tu)
    info = f"TDIS={tu}, TIME_CONVERSION={tc}, UNIT_CONVERSION={uc} -> factor {conv:g}"
    if uc and not tc:
        info += " (UNIT_CONVERSION is deprecated; 1.486 is for FEET)"
    sealed = bool(pk) and all(r["rhk"] == 0 for r in pk.values())
    if want is not None and sealed and abs(conv - want) > 1e-6 * want:
        # every streambed has rhk 0: no stream-aquifer exchange, so only the stage/depth is wrong, not the flows
        res.append(("Manning time conversion matches TDIS", "WARN", info + ": every reach has rhk 0 (sealed bed), so "
                    "the routed flows are right but the stage and depth are not; set TIME_CONVERSION (P1)"))
    elif want is not None:
        res.append(("Manning time conversion matches TDIS", abs(conv - want) <= 1e-6 * want, info))
    else:
        known = [u for u, v in SEC.items() if abs(conv - v) <= 1e-6 * v]
        if known and known[0] != "SECONDS":
            res.append(("Manning time conversion matches TDIS", "INFO",
                        info + f": TDIS has no time unit; the factor fits {known[0]} (state TIME_UNITS in TDIS)"))
        else:
            res.append(("Manning time conversion matches TDIS", "WARN",
                        info + ": TDIS has no time unit and Manning runs in SECONDS; if the model's times are days "
                        "set TIME_CONVERSION 86400 (P1)"))

    # 4. network ---------------------------------------------------------------------
    bad = []
    for n, cs in conn.items():
        for ic in cs:
            j = abs(ic)
            if j == n:
                bad.append(f"reach {n} lists itself")
            elif -np.sign(ic) * n not in [np.sign(x) * abs(x) for x in conn.get(j, [])]:
                bad.append(f"{n}->{ic} not mirrored by reach {j}")
    heads_ = [n for n in conn if not any(ic > 0 for ic in conn[n])]
    outlets = [n for n in conn if not any(ic < 0 for ic in conn[n])]
    res.append(("network connections mirrored (+ upstream, - downstream)", not bad,
                f"headwaters {heads_}, outlets {outlets}, INFLOW on {inflow}" + (f"; {bad[:4]}" if bad else "")))
    odd = [n for n in inflow if n not in heads_]
    if odd:
        print(f"  NOTE: INFLOW on reaches {odd} that have upstream reaches: INFLOW is ADDED to routed flow (P5)")

    if not bud_name:
        for name in ("SFR reach mass balance", "leakage = -C*(stage - max(h, rbot)) per reach",
                     "GWF 'SFR' term == -(SFR 'GWF' term)", "no dry reaches (last step)"):
            res.append((name, "SKIP", "no SFR budget file (BUDGET FILEOUT missing or empty): add budget_filerecord "
                        "(and stage_filerecord) to check it"))
        rtp_check(res, pk, grb)
        if a.gwt:
            res.append(("stream leakage carries solute (SFT, or SSM aux for SFR)", "SKIP",
                        "needs the SFR budget file (budget_filerecord)"))
        return finish(res)

    # 5. SFR mass balance --------------------------------------------------------------
    cb = flopy.utils.CellBudgetFile(str(ws / bud_name))
    names = [n.decode().strip() for n in cb.get_unique_record_names()]
    kk = cb.get_kstpkper()
    terms = [t for t in names if t != "FLOW-JA-FACE"]
    worst_r, worst_p, steps = 0.0, 0.0, []
    for k in kk:
        fj = cb.get_data(text="FLOW-JA-FACE", kstpkper=k)[0]
        bal = np.zeros(nr)
        thr = np.zeros(nr)
        np.add.at(bal, fj["node"] - 1, fj["q"])
        np.add.at(thr, fj["node"] - 1, np.abs(fj["q"]))
        tot = 0.0
        for t in terms:
            d = cb.get_data(text=t, kstpkper=k)[0]
            np.add.at(bal, d["node"] - 1, d["q"])
            np.add.at(thr, d["node"] - 1, np.abs(d["q"]))
            tot += float(d["q"].sum())
        steps.append((bal, thr, tot))
    # v2.6.3: residuals judged against max(own throughput, 1e-3 x the run's peak), not a fixed 1e-12 floor
    peak = max((float(np.max(t)) for _, t, _ in steps if t.size), default=0.0)
    pk_tot = max((float(t.sum()) / 2 for _, t, _ in steps), default=0.0)
    for bal, thr, tot in steps:
        worst_r = max(worst_r, float(np.max(np.abs(bal) / np.maximum(thr, max(ZERO_FLOW * peak, 1e-12)))))
        worst_p = max(worst_p, abs(tot) / max(float(thr.sum()) / 2, ZERO_FLOW * pk_tot, 1e-12))
    res.append(("SFR reach mass balance", worst_r <= 1e-4,
                f"max |sum of reach terms| / throughput = {worst_r:.2e} over {len(kk)} steps"))
    res.append(("SFR package balance (inflow+runoff+rain+gwf-evap-outflow-storage)", worst_p <= 1e-4,
                f"max relative residual {worst_p:.2e}; terms: {', '.join(terms)}"))

    # 6. leakage vs stage/head ------------------------------------------------------------
    last = kk[-1]
    gq = cb.get_data(text="GWF", kstpkper=last)[0]
    hpath = ws / f"{a.gwf}.hds"
    hds = flopy.utils.HeadFile(str(hpath)).get_data(kstpkper=last) if hpath.exists() else None
    stage = flopy.utils.HeadFile(str(ws / stg_name), text="STAGE").get_data(kstpkper=last).ravel() if stg_name else None
    fj = cb.get_data(text="FLOW-JA-FACE", kstpkper=last)[0]
    outflow = np.zeros(nr)
    np.add.at(outflow, fj["node"] - 1, np.minimum(fj["q"], 0.0))
    if "EXT-OUTFLOW" in names:
        e = cb.get_data(text="EXT-OUTFLOW", kstpkper=last)[0]
        np.add.at(outflow, e["node"] - 1, e["q"])
    hflat = hds.ravel() if hds is not None else None
    nodes = gq["node2"] - 1                                      # GWF node (0-based, reduced == user for DIS w/o idomain)
    chd = chd_nodes(ws, a.gwf)
    errs, sign_bad, limited, dry, on_chd = [], [], [], [], []
    for rec, nd in zip(gq, nodes):
        n = int(rec["node"])
        p = pk[n]
        c = p["rhk"] * p["rwid"] * p["rlen"] / p["rbth"]
        if stage is None or hflat is None:
            continue
        if int(nd) in chd and rec["q"] == 0.0:
            on_chd.append(n)                                       # MF6 books no leakage in a constant-head cell
            continue
        h = float(hflat[nd])
        rbot = p["rtp"] - p["rbth"]
        st = float(stage[n - 1]) if stage is not None else np.nan
        if st < DRY:
            dry.append(n)
            if rec["q"] < -1e-6 * max(c, 1.0):
                sign_bad.append(f"dry reach {n} loses {rec['q']:.4g}")
            continue
        exp_ = -c * (st - max(h, rbot))
        q = float(rec["q"])
        if abs(q - exp_) <= 1e-3 * max(abs(exp_), 1e-6) + 1e-6:
            errs.append(0.0)
        elif exp_ < 0 and exp_ <= q <= 0 and abs(outflow[n - 1]) <= 1e-6 * max(abs(exp_), 1.0):
            limited.append(n)                                      # losing reach ran out of water
        else:
            errs.append(abs(q - exp_) / max(abs(exp_), 1e-6))
        if np.sign(q) != 0 and np.sign(exp_) != 0 and np.sign(q) != np.sign(exp_):
            sign_bad.append(f"reach {n}: q={q:.4g} but stage={st:.4f}, h={h:.4f}, rbot={rbot:.4f}")
    worst = max(errs) if errs else 0.0
    lname = "leakage = -C*(stage - max(h, rbot)) per reach (q<0: stream loses)"
    if stage is None or hflat is None:
        res.append((lname, "SKIP", "no STAGE FILEOUT in SFR (add stage_filerecord)" if stage is None
                    else f"no {hpath.name} (OC head_filerecord)"))
    else:
        res.append((lname, worst <= 1e-3 and not sign_bad,
                    f"max rel err {worst:.2e}; {len(limited)} reaches limited by available flow {limited[:5]}"
                    + (f"; {len(on_chd)} reaches in CHD cells left out" if on_chd else "")
                    + (f"; SIGN: {sign_bad[:3]}" if sign_bad else "")))
    if on_chd:
        res.append(("reaches in constant-head cells", "INFO",
                    f"reaches {on_chd[:8]} lie in CHD cells: MF6 books no stream-aquifer leakage there (q = 0); the "
                    "CHD supplies or takes the water instead"))
    gpath = ws / f"{a.gwf}.cbc"
    g = flopy.utils.CellBudgetFile(str(gpath)) if gpath.exists() else None
    # the GWF budget file has one 'SFR' record per SFR package and step: match paknam2 = this package's name
    # (several SFR packages: the first 'SFR' record is not necessarily this one)
    ra = g.recordarray if g is not None else []
    gsfr = [i for i, r in enumerate(ra) if r["text"].decode().strip().upper() in ("SFR", a.sfr.upper())
            and (int(r["kstp"]) - 1, int(r["kper"]) - 1) == tuple(int(v) for v in last)
            and r["paknam2"].decode().strip().upper() in (a.sfr.upper(), "")]
    if gsfr:
        aq = g.get_record(gsfr[0])["q"].sum()
        st_ = gq["q"].sum()
        ok = abs(aq + st_) <= 1e-3 * max(abs(st_), 1e-6) + 1e-4
        res.append(("GWF 'SFR' term == -(SFR 'GWF' term)", ok,
                    f"aquifer side {aq:.4f} (+ = into aquifer), stream side {st_:.4f} (+ = into stream)"))
    else:
        res.append(("GWF 'SFR' term == -(SFR 'GWF' term)", "SKIP", f"no SFR record in {gpath.name} (set save_flows=True "
                    "on the model and save BUDGET in OC)"))
    nloss = float(-gq["q"][gq["q"] < 0].sum())
    ngain = float(gq["q"][gq["q"] > 0].sum())
    print(f"  SFR last step: stream loses {nloss:.4g} and gains {ngain:.4g} L3/T; "
          f"{int((gq['q'] < 0).sum())} losing / {int((gq['q'] > 0).sum())} gaining reaches")

    rtp_check(res, pk, grb)

    # 7. dry reaches --------------------------------------------------------------------
    if stage is None:
        res.append(("no dry reaches (last step)", "SKIP", "no STAGE FILEOUT in SFR (add stage_filerecord)"))
    else:
        res.append(("no dry reaches (last step)", not dry or a.allow_dry,
                    f"{len(dry)} dry: {dry[:10]}" + ("  (stage file = -1e30; obs 'stage' reports rtp)" if dry else "")))

    # 8. Manning depth ---------------------------------------------------------------------
    if a.manning and stage is None:
        res.append(("Manning depth (wide rectangular, mean reach flow) <= 1 %", "SKIP",
                    "no STAGE FILEOUT in SFR (add stage_filerecord)"))
    if a.manning and stage is not None:
        lc = float(option(opts, "LENGTH_CONVERSION") or 1.0)
        inflow_r = np.zeros(nr)
        np.add.at(inflow_r, fj["node"] - 1, np.maximum(fj["q"], 0.0))
        for t in ("EXT-INFLOW", "RUNOFF", "RAINFALL"):
            if t in names:
                d = cb.get_data(text=t, kstpkper=last)[0]
                np.add.at(inflow_r, d["node"] - 1, d["q"])
        worst, where = 0.0, None
        for n in range(1, nr + 1):
            if stage[n - 1] < DRY or n in limited:       # flow-limited: stage set by leakage = inflow
                continue
            p = pk[n]
            qm = 0.5 * (inflow_r[n - 1] + abs(outflow[n - 1]))
            d_ana = (qm * p["man"] / (conv * lc ** (1 / 3) * p["rwid"] * np.sqrt(p["rgrd"]))) ** 0.6
            d_sim = stage[n - 1] - p["rtp"]
            e = abs(d_sim - d_ana) / max(d_ana, 1e-9)
            if e > worst:
                worst, where = e, (n, d_sim, d_ana)
        res.append(("Manning depth (wide rectangular, mean reach flow) <= 1 %", worst <= 0.01,
                    f"max rel err {worst:.2%}" + (f" at reach {where[0]}: sim {where[1]:.5f} ana {where[2]:.5f} m" if where else "")))

    # 9. SFT -------------------------------------------------------------------------------
    if a.gwt:
        gtb = flopy.utils.CellBudgetFile(str(ws / f"{a.gwt}.cbc"))
        gnames = [r.decode().strip() for r in gtb.get_unique_record_names()]
        leaks = nloss > 1e-9
        # the SFT of THIS SFR package: FLOW_PACKAGE_NAME = a.sfr (without it MF6 matches the SFT package name)
        sfts = sft_packages(ws, a.gwt)                     # [(pname, path, flow package name)]
        names_of = ", ".join(f"{pn} -> {fpn}" for pn, _, fpn in sfts) or "none"
        mine = [x for x in sfts if x[2] == a.sfr.upper()]
        if a.sft and not any(x[0] == a.sft.upper() for x in mine):
            given = next((x for x in sfts if x[0] == a.sft.upper()), None)
            res.append((f"--sft {a.sft} belongs to SFR package {a.sfr}", False,
                        f"{a.sft} names FLOW_PACKAGE_NAME {given[2]}" if given else f"no SFT package {a.sft} in {a.gwt}"))
        if len(mine) > 1:
            res.append(("one SFT per SFR package", False, f"{len(mine)} SFT packages name FLOW_PACKAGE_NAME "
                        f"{a.sfr.upper()} ({names_of}): copied SFT block? (P10)"))
        sft_path = mine[0][1] if mine else None
        sft_name = mine[0][0] if mine else None
        ssm_sfr = False
        try:
            ssm_txt = pkg_file(ws, a.gwt, "SSM", "SSM").read_text().upper()
            ssm_sfr = a.sfr.upper() in ssm_txt
        except SystemExit:
            pass
        has_term = sft_path is not None and any(n in gnames for n in (sft_name, "SFT"))
        why = ""
        if leaks and not (has_term or ssm_sfr):
            why = "  -> leaked water enters the aquifer at C = 0 (P10)"
            if sfts:
                why += (f"; no SFT names FLOW_PACKAGE_NAME {a.sfr.upper()} (SFT -> SFR: {names_of}): each SFR package "
                        "needs its own SFT")
        res.append(("stream leakage carries solute (SFT, or SSM aux for SFR)",
                    (not leaks) or has_term or ssm_sfr,
                    f"SFR {a.sfr.upper()} loses {nloss:.4g} L3/T; GWT terms {gnames}; SFT for it: "
                    f"{sft_name or 'none'}" + why))
        if sft_path is not None:
            sopt = re.search(r"BEGIN\s+options(.*?)END\s+options", sft_path.read_text(), re.S | re.I).group(1)
            sb, sc = option(sopt, "BUDGET"), option(sopt, "CONCENTRATION")
            if not (sb and sc):
                res.append(("SFT reach mass balance and sign", "SKIP",
                            "SFT has no BUDGET / CONCENTRATION FILEOUT: add budget_filerecord and "
                            "concentration_filerecord to SFT to check it"))
            else:
                scb = flopy.utils.CellBudgetFile(str(ws / sb))
                snames = [r.decode().strip() for r in scb.get_unique_record_names()]
                cst = flopy.utils.HeadFile(str(ws / sc), text="CONCENTRATION").get_data().ravel()
                worst_r, sts = 0.0, []
                for k in scb.get_kstpkper():
                    bal = np.zeros(nr)
                    thr = np.zeros(nr)
                    for t in snames:
                        d = scb.get_data(text=t, kstpkper=k)[0]
                        np.add.at(bal, d["node"] - 1, d["q"])
                        np.add.at(thr, d["node"] - 1, np.abs(d["q"]))
                    sts.append((bal, thr))
                # v2.6.3: judged against max(own throughput, 1e-3 x the run's peak reach throughput): round-off
                # in the steps before the solute reaches the stream (fluxes ~1e-15 g/d) is no imbalance
                peak = max((float(np.max(t)) for _, t in sts if t.size), default=0.0)
                for bal, thr in sts:
                    worst_r = max(worst_r, float(np.max(np.abs(bal) / np.maximum(thr, max(ZERO_FLOW * peak, 1e-12)))))
                res.append(("SFT reach mass balance", worst_r <= 1e-4, f"max relative residual {worst_r:.2e} "
                            "(each reach against max(its throughput, 1e-3 x the run's peak reach throughput))"))
                sg = scb.get_data(text="GWF")[-1]
                mism = [int(n) for n, qm, qw in zip(sg["node"], sg["q"], gq["q"])
                        if abs(qm) > 1e-9 and abs(qw) > 1e-9 and np.sign(qm) != np.sign(qw)]
                res.append(("SFT 'GWF' mass sign == SFR 'GWF' water sign", not mism,
                            f"mismatch at reaches {mism[:10]}" if mism else "consistent"))
                print(f"  SFT last step reach C: {np.array2string(cst, precision=5, max_line_width=120)}")
                if a.mixing:
                    ca = flopy.utils.HeadFile(str(ws / f"{a.gwt}.ucn"), text="CONCENTRATION").get_data().ravel()
                    sinf = scb.get_data(text="EXT-INFLOW")[-1]
                    min_ = np.zeros(nr)
                    np.add.at(min_, sinf["node"] - 1, sinf["q"])          # INFLOW mass (Q * C_inflow)
                    for rec in fj:                                         # upstream reaches at their C
                        if rec["q"] > 0:
                            min_[rec["node"] - 1] += rec["q"] * cst[rec["node2"] - 1]
                    for rec, nd in zip(gq, nodes):                         # groundwater gain at cell C
                        if rec["q"] > 0:
                            min_[rec["node"] - 1] += rec["q"] * ca[nd]
                    wout = np.zeros(nr)                                    # water leaving at reach C
                    wout += np.abs(outflow)
                    for rec in gq:
                        if rec["q"] < 0:
                            wout[rec["node"] - 1] += -rec["q"]
                    ana = min_ / np.maximum(wout, 1e-12)
                    e = np.abs(cst - ana) / np.maximum(np.abs(ana), 1e-12)
                    res.append(("steady mixing C_n = sum(Q_i C_i) / Q_out <= 1e-3", e.max() <= 1e-3,
                                f"max rel err {e.max():.2e}; last reach sim {cst[-1]:.6f} mix {ana[-1]:.6f}"))

    # 10. depletion ---------------------------------------------------------------------------
    if a.depletion:
        q, dist, t_, s_ = a.depletion[:4]
        lam = a.depletion[4] if len(a.depletion) > 4 else None
        sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), load_only=["tdis", "wel", "maw"], verbosity_level=0)
        gm = sim.get_model(a.gwf)
        kper0 = None
        if gm.get_package("wel") is not None:
            wel = gm.get_package("wel").stress_period_data.get_data()
            kper0 = next((int(k) for k in sorted(wel) if wel[k] is not None and len(wel[k]) and np.any(wel[k]["q"] != 0)),
                         None)
            what = "WEL"
        elif gm.get_package("maw") is not None:
            # a MAW pumping well: the first period with a nonzero RATE setting
            mpd = gm.get_package("maw").perioddata.get_data()
            kper0 = next((int(k) for k in sorted(mpd) if mpd[k] is not None and any(
                str(r["mawsetting"]).lower() == "rate" and float(r["mawsetting_data"]) != 0 for r in mpd[k])), None)
            what = "MAW RATE"
        else:
            what = "no WEL or MAW package"
        per = sim.tdis.perioddata.get_data()
    if a.depletion and kper0 is None:
        res.append(("stream depletion", False, f"no pumping found ({what} with a nonzero rate): --depletion needs "
                    "the pumping well as a WEL or a MAW package with a RATE setting"))
    elif a.depletion:
        t0 = float(sum(p[0] for p in per[:kper0]))
        times = np.array(cb.get_times())
        net = np.array([cb.get_data(text="GWF", kstpkper=k)[0]["q"].sum() for k in kk])   # + = into stream
        i0 = int(np.searchsorted(times, t0 + 1e-9)) - 1
        if i0 < 0:
            res.append(("stream depletion", "SKIP", "no saved step before pumping: add a pre-pumping period (and save "
                        "the SFR budget every step) to check it"))
        else:
            tp = times - t0
            m_ = (tp > 0) & (tp >= a.tmin)
            dep = -(net[m_] - net[i0]) / abs(q)
            u = np.sqrt(s_ * dist**2 / (4 * t_ * tp[m_]))
            if lam:
                ana = erfc(u) - np.exp(-u**2) * erfcx(np.sqrt(lam**2 * tp[m_] / (4 * s_ * t_)) + u)
                name = f"stream depletion vs Hunt (1999), lambda={lam:g} m/d"
            else:
                ana = erfc(u)
                name = "stream depletion vs Glover-Balmer"
            err = np.abs(dep - ana)
            for j in np.unique(np.linspace(0, m_.sum() - 1, min(5, m_.sum())).astype(int)):
                print(f"  t={tp[m_][j]:8.3f} d: depletion sim={dep[j]:.4f} ana={ana[j]:.4f}")
            res.append((name + f" (t >= {a.tmin})", err.max() <= a.dtol,
                        f"max |err|={err.max():.4f} of Q at t={tp[m_][err.argmax()]:.3g} d"))

    return finish(res)


if __name__ == "__main__":
    sys.exit(main())

"""Post-run checks for a MODFLOW 6 GWF model with a UZF package. Exit code 1 if any check FAILs.
[SKIP] = not checked (an output file is missing; the line says what to add), [INFO] = a fact or a
convention note, [WARN] = worth a look; none of them makes the exit code 1.

Usage:
  python check_uzf.py WS [--gwf gwf] [--tol 1] [--sy-tol 0.005] [--allow-rch]
                         [--kw FINF VKS THTR THTS EPS DEPTH [--thti THTI] [--kw-tol 0.03]]
                         [--et PET] [--expect-seep]
                         [--gwt gwt --cinf C]

Assumes a structured grid (DIS) and a UZF file written by flopy (inline arrays).

Checks:
  1. mfsim.lst reports Normal termination. If not, prints the ERROR REPORT, or says that
     MF6 crashed without one (UZF can die with a Fortran "forrtl: error" in stdout only).
  2. model-level VOLUME BUDGET |%diff| <= --tol for every printed step (needs OC
     printrecord BUDGET ALL); steps whose total flow is ~0 are skipped.
  3. UZF package budget table(s) "<PNAME> BUDGET FOR ENTIRE MODEL" |%diff| <= --tol.
     MF6 keeps the GWF budget clean when the UZF input loses water (landflag = 1 on buried
     cells, ivertcon self-reference); only this table shows it (100 %, 200 %).
  4. UZF water balance from the UZF budget file (checks 4 and 5 are SKIPPED without it), cumulative volumes:
        applied infiltration = rejected + UZ storage gain + to water table (GWRCH) + UZET
     residual <= --tol % of the applied volume; and UZF "GWF" == GWF "UZF-GWRCH".
  5. applied infiltration reached the package: sum(finf * area * perlen) over landflag = 1
     cells vs cumulative INFILTRATION, within 1 %. (Dry top cells without Newton: 0.) Landflag
     cells in constant-head (CHD) or inactive cells are left out: MF6 applies no infiltration
     there (INFO line; e.g. 120 CHD columns = 1.6 % of the input in a bench run).
  6. input structure: at most one landflag = 1 per column; ivertcon of a stacked cell points
     to the UZF cell directly below (not itself, not 0 when a cell exists below);
     STO sy == thts - thtr (+-sy-tol) in every UZF cell (WARN in a transient model: the problem
     may state sy and the water contents separately; INFO when every period is steady state,
     where sy has no effect; details.md P4); ntrailwaves >= 7; no RCH package
     unless --allow-rch; head never above land surface in a UZF column unless a DRN
     package or SIMULATE_GWSEEP provides an outlet; with SIMULATE_ET, every stacked UZF cell
     within the land cell's extinction depth has EXTDP > 0 (WARN; v2.7, step 2b MPK09).
  7. --kw: time at which UZF-GWRCH reaches 50 % of the applied rate vs the kinematic-wave
     arrival t = DEPTH*(theta1 - thti)/(FINF - K(thti)), theta1 = thtr+(thts-thtr)(FINF/VKS)^(1/EPS);
     relative error <= --kw-tol (template: 0.3 %; checking with eps 4 instead of 3.5: 20 %).
  8. --et PET: cumulative UZET + GWET == PET * area * time within 2 % (square_gwet with the
     water table inside the extinction depth takes the full PET).
  9. --expect-seep: groundwater seepage (DRN + UZF-GWD) > 0 at the end.
 10. --gwt: a UZT for this UZF (FLOW_PACKAGE_NAME) or an SSM entry for it, if UZF recharge reaches
     the water table (without one the recharge enters the aquifer at C = 0: FAIL);
     GWT MASS BUDGET and UZT package tables |%diff| <= --tol; with --kw and --cinf,
     the recharge concentration (UZT mass to GWF / UZF-GWRCH) reaches 0.5*C within 5 % of
     the kinematic-wave arrival (UZT solute rides the wetting front).
Warnings ([WARN], do not fail): PET without SIMULATE_ET, SIMULATE_ET without a GWET
keyword, UNSAT_ETAE (crash risk, hroot > 0), finf or pet large after converting the model's
TDIS/DIS units to m/d (unit slip), steady-state first period followed by transient with thti at
thtr, rejected infiltration. [INFO]: finf > vks somewhere (the excess is rejected and reported).
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import flopy
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
import mf6_units  # noqa: E402


# ---------------------------------------------------------------------------- parsing
def blocks(text: str, name: str):
    """Yield (header_rest, lines) for every BEGIN name ... END name block."""
    pat = re.compile(rf"^\s*BEGIN\s+{name}\b(.*?)$(.*?)^\s*END\s+{name}\b", re.I | re.M | re.S)
    for m in pat.finditer(text):
        lines = [l.split("#")[0].strip() for l in m.group(2).splitlines()]
        yield m.group(1).strip(), [l for l in lines if l]


def flow_package_name(path: Path, pname: str) -> str:
    """FLOW_PACKAGE_NAME of an advanced transport package (UZT), else its own package name."""
    m = re.search(r"^\s*FLOW_PACKAGE_NAME\s+(\S+)", path.read_text(errors="replace"), re.I | re.M)
    return (m.group(1).strip("'\"") if m else pname).upper()


def nam_packages(ws: Path, model: str):
    txt = (ws / f"{model}.nam").read_text(errors="replace")
    opts = next(blocks(txt, "options"), ("", []))[1]
    pk = [l.split() for l in next(blocks(txt, "packages"), ("", []))[1]]
    return [o.upper() for o in opts], [(p[0].upper(), p[1], (p[2] if len(p) > 2 else p[0]).upper()) for p in pk]


def read_uzf(path: Path):
    txt = path.read_text(errors="replace")
    opts = [l.split()[0].upper() for l in next(blocks(txt, "options"), ("", []))[1]]
    dims = {l.split()[0].upper(): int(l.split()[1]) for l in next(blocks(txt, "dimensions"), ("", []))[1]}
    cells = {}
    for l in next(blocks(txt, "packagedata"), ("", []))[1]:
        t = l.split()
        ifno, k, i, j = (int(v) for v in t[:4])
        land, ivc = int(t[4]), int(t[5])
        surfdep, vks, thtr, thts, thti, eps = (float(v) for v in t[6:12])
        cells[ifno] = dict(cell=(k - 1, i - 1, j - 1), land=land, ivc=ivc, surfdep=surfdep, vks=vks,
                           thtr=thtr, thts=thts, thti=thti, eps=eps)
    periods = {}
    for hdr, lines in blocks(txt, "period"):
        kper = int(hdr.split()[0]) - 1
        rows = {}
        for l in lines:
            t = l.split()
            vals = []
            for v in t[1:8]:
                try:
                    vals.append(float(v))
                except ValueError:
                    vals.append(None)            # time-series name
            rows[int(t[0])] = vals
        periods[kper] = rows
    return opts, dims, cells, periods


def sto_steady_flags(ws: Path, pk, nper: int):
    sto = [p for p in pk if p[0] == "STO6"]
    if not sto:
        return [True] * nper
    txt = (ws / sto[0][1]).read_text(errors="replace")
    flags, cur = [], True
    pb = {int(h.split()[0]) - 1: " ".join(ls).upper() for h, ls in blocks(txt, "period")}
    for kper in range(nper):
        if kper in pb:
            cur = "TRANSIENT" not in pb[kper]
        flags.append(cur)
    return flags


def lst_tables(lst: str, name: str):
    """(rate TOTAL IN, rate PERCENT DISCREPANCY) per step for tables '<name> BUDGET FOR ENTIRE MODEL'."""
    out = []
    for blk in re.split(r"\n\s*(?=\S+ BUDGET FOR ENTIRE MODEL)", lst):
        if not blk.lstrip().upper().startswith(f"{name.upper()} BUDGET FOR ENTIRE MODEL"):
            continue
        tin = re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", blk)
        pdc = re.findall(r"PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)", blk)
        if tin and pdc:
            out.append((abs(float(tin[-1])), float(pdc[-1])))
    return out


def worst_pct(steps):
    if not steps:
        return None, 0
    big = max(t for t, _ in steps)
    live = [(t, p) for t, p in steps if t > 1e-6 * max(big, 1e-30) and abs(p) / 100.0 * t > 1e-6]
    return (max(abs(p) for _, p in live) if live else 0.0), len(steps) - len(live)


def cbc_series(path: Path):
    """{text: array of summed rates per saved step}, times."""
    cb = flopy.utils.CellBudgetFile(str(path))
    times = np.array(cb.get_times())
    out = {}
    for n in cb.get_unique_record_names():
        name = n.decode().strip()
        vals = []
        for r in cb.get_data(text=name):
            vals.append(float(np.sum(r["q"] if r.dtype.names else r)))
        out[name] = np.array(vals)
    return out, times


def no_inf_cells(ws: Path, gwf: str, mg) -> set:
    """(layer, row, col) of constant-head cells (GWF budget 'CHD' records, else the CHD input) and inactive
    cells (idomain < 1): MF6 applies no UZF infiltration there."""
    nrow, ncol = mg.nrow, mg.ncol
    out = set()
    idom = getattr(mg, "idomain", None)
    if idom is not None:
        for k, i, j in zip(*np.where(np.asarray(idom).reshape(mg.nlay, nrow, ncol) < 1)):
            out.add((int(k), int(i), int(j)))
    nodes = set()
    try:
        g = flopy.utils.CellBudgetFile(str(ws / f"{gwf}.cbc"))
        if any(r.decode().strip().upper() == "CHD" for r in g.get_unique_record_names()):
            for d in g.get_data(text="CHD"):
                nodes.update(int(n) - 1 for n in d["node"])
    except Exception:          # noqa: BLE001  no budget file: try the input
        try:
            sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), load_only=["dis", "chd"], verbosity_level=0)
            for p in sim.get_model(gwf).packagelist:
                if p.package_type.lower() == "chd":
                    for spd in (p.stress_period_data.get_data() or {}).values():
                        if spd is not None:
                            out.update(tuple(int(v) for v in c) for c in spd["cellid"])
        except Exception:      # noqa: BLE001
            pass
    for n in nodes:
        k, r = divmod(n, nrow * ncol)
        out.add((k, r // ncol, r % ncol))
    return out


def first_cross(t, y, target):
    idx = np.where(y >= target)[0]
    if not len(idx):
        return float("nan")
    k = idx[0]
    if k == 0:
        return float(t[0])
    return float(t[k - 1] + (target - y[k - 1]) * (t[k] - t[k - 1]) / (y[k] - y[k - 1]))


def kw_arrival(finf, vks, thtr, thts, eps, depth, thti):
    th1 = thtr + (thts - thtr) * (min(finf, vks) / vks) ** (1.0 / eps)
    ki = vks * ((thti - thtr) / (thts - thtr)) ** eps
    return depth * (th1 - thti) / (finf - ki), th1


# ---------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default="gwf")
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--sy-tol", type=float, default=0.005)
    ap.add_argument("--allow-rch", action="store_true")
    ap.add_argument("--kw", nargs=6, type=float, metavar=("FINF", "VKS", "THTR", "THTS", "EPS", "DEPTH"))
    ap.add_argument("--thti", type=float)
    ap.add_argument("--kw-tol", type=float, default=0.03)
    ap.add_argument("--et", type=float, metavar="PET")
    ap.add_argument("--expect-seep", action="store_true")
    ap.add_argument("--gwt")
    ap.add_argument("--cinf", type=float)
    a = ap.parse_args()
    res: list[tuple[str, bool | str, str]] = []      # ok: True PASS, False FAIL, or the tag ("SKIP", "INFO", "WARN")
    warns: list[str] = []
    infos: list[str] = []

    sim_lst = (a.ws / "mfsim.lst").read_text(errors="replace")
    if "Normal termination" not in sim_lst:
        lines = sim_lst.splitlines()
        s = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), None)
        if s is None:
            print("[FAIL] normal termination: no ERROR REPORT in mfsim.lst -> MF6 crashed (look for "
                  "'forrtl: error' in the run stdout; UZF: finf < 0, or UNSAT_ETAE with theta <= extwc)")
            print("\n".join(lines[-8:]))
        else:
            print("[FAIL] normal termination\n" + "\n".join(lines[s:s + 15]))
        return 1
    res.append(("normal termination", True, ""))

    gopts, pk = nam_packages(a.ws, a.gwf)
    uzfs = [p for p in pk if p[0] == "UZF6"]
    if not uzfs:
        print("[FAIL] no UZF6 package in the GWF name file")
        return 1
    if len(uzfs) > 1:
        warns.append(f"{len(uzfs)} UZF packages; only {uzfs[0][2]} is checked")
    uzf_file, uzf_name = uzfs[0][1], uzfs[0][2]
    uopts, dims, cells, periods = read_uzf(a.ws / uzf_file)
    newton = "NEWTON" in gopts

    grb = flopy.mf6.utils.MfGrdFile(str(a.ws / f"{a.gwf}.dis.grb"))
    mg = grb.modelgrid
    delr, delc = np.asarray(mg.delr), np.asarray(mg.delc)
    top = np.asarray(mg.top)
    tdis = flopy.mf6.MFSimulation.load(sim_ws=str(a.ws), load_only=["tdis"], verbosity_level=0).tdis
    perlen = [float(p[0]) for p in tdis.perioddata.get_data()]
    nper = len(perlen)
    land = {n: c for n, c in cells.items() if c["land"] == 1}
    area = {n: float(delr[c["cell"][2]] * delc[c["cell"][1]]) for n, c in cells.items()}
    land_area = sum(area[n] for n in land)

    # ------------------------------------------------------------ 2, 3 budgets
    lst = (a.ws / f"{a.gwf}.lst").read_text(errors="replace")
    w, nskip = worst_pct(lst_tables(lst, "VOLUME"))
    res.append((f"GWF budget |%diff| <= {a.tol}", "SKIP" if w is None else w <= a.tol,
                "no VOLUME BUDGET in .lst (add printrecord BUDGET ALL to OC to check it)" if w is None
                else f"max={w:.3g}% ({nskip} ~zero-flow steps skipped)"))
    w, nskip = worst_pct(lst_tables(lst, uzf_name))
    res.append((f"UZF package budget ({uzf_name}) |%diff| <= {a.tol}", "SKIP" if w is None else w <= a.tol,
                "no UZF budget table in .lst (add printrecord BUDGET ALL to OC and print_flows/BUDGET to check it)"
                if w is None
                else f"max={w:.3g}% ({nskip} ~zero-flow steps skipped)"
                + ("  <- water lost inside UZF: landflag on buried cells or bad ivertcon?" if w and w > a.tol else "")))

    # ------------------------------------------------------------ 4 UZF water balance
    ubud = next((p for p in re.findall(r"BUDGET\s+FILEOUT\s+(\S+)", (a.ws / uzf_file).read_text(), re.I)), None)
    if ubud is not None and not ((a.ws / ubud).exists() and (a.ws / ubud).stat().st_size > 0):
        ubud = None                                   # named but empty: nothing was saved
    gcbc = a.ws / f"{a.gwf}.cbc"
    if gcbc.exists() and gcbc.stat().st_size > 0:
        gser, gt = cbc_series(gcbc)
    else:
        gser, gt = {}, np.cumsum(perlen)
        warns_skip = f"no {gcbc.name} (OC budget_filerecord + save_flows): GWF-side UZF terms not compared"
        res.append(("UZF 'GWF' == GWF 'UZF-GWRCH'", "SKIP", warns_skip))
    dtg = np.diff(np.r_[0.0, gt])
    vol = {}
    if ubud is None:
        res.append(("UZF water balance", "SKIP", "no UZF budget file (BUDGET FILEOUT missing or empty): add "
                    "budget_filerecord to check the UZF water balance and the applied infiltration"))
    else:
        user, ut = cbc_series(a.ws / ubud)
        dt = np.diff(np.r_[0.0, ut])
        vol = {k: float(np.sum(v * dt)) for k, v in user.items() if k != "FLOW-JA-FACE"}
        applied = vol.get("INFILTRATION", 0.0)
        rej = -vol.get("REJ-INF", 0.0)
        dstor = -vol.get("STORAGE", 0.0)
        togw = -vol.get("GWF", 0.0)
        uzet = -vol.get("UZET", 0.0)
        mvr = sum(v for k, v in vol.items() if "MVR" in k)
        resid = applied - rej - dstor - togw - uzet + mvr
        rel = abs(resid) / max(abs(applied), 1e-30) * 100
        res.append((f"UZF water balance residual <= {a.tol}%", rel <= a.tol,
                    f"applied {applied + 0:.5g} = rejected {rej + 0:.5g} + UZ storage gain {dstor + 0:.5g} + to water table "
                    f"{togw + 0:.5g} + UZET {uzet + 0:.5g}" + (f" - MVR {mvr:.5g}" if mvr else "") +
                    f" (residual {resid:.3g} m3, {rel:.3g}%)"))
        if gser:
            gw = float(np.sum(gser.get("UZF-GWRCH", np.zeros(1)) * dtg))
            ok = abs(gw - togw) <= 1e-6 * max(abs(gw), abs(togw), 1e-12) + 1e-9
            res.append(("UZF 'GWF' == GWF 'UZF-GWRCH'", ok, f"{togw:.6g} vs {gw:.6g} m3"))
        if applied > 0 and rej / applied > 0.01:
            warns.append(f"{rej / applied:.1%} of the applied infiltration was rejected (water table within "
                         f"surfdep of land surface, or finf > vks); it leaves the model unless routed with MVR")

        # -------------------------------------------------------- 5 applied reached the package
        exp_vol, lost_vol, cur, has_ts = 0.0, 0.0, {}, False
        skip_cells = no_inf_cells(a.ws, a.gwf, mg)
        lost = sorted(n for n in land if land[n]["cell"] in skip_cells)
        for kper in range(nper):
            if kper in periods:
                cur.update(periods[kper])
            for n in land:
                if n in cur:
                    f = cur[n][0]
                    if f is None:
                        has_ts = True
                        continue
                    if land[n]["cell"] in skip_cells:
                        lost_vol += f * area[n] * perlen[kper]
                    else:
                        exp_vol += f * area[n] * perlen[kper]
        if has_ts:
            res.append(("applied infiltration reached UZF (finf*area*perlen)", "SKIP",
                        "finf given as a time series: not recomputed"))
        else:
            ok = abs(applied - exp_vol) <= 0.01 * max(abs(exp_vol), 1e-12)
            res.append(("applied infiltration reached UZF (finf*area*perlen)", ok,
                        f"INFILTRATION {applied:.5g} vs input {exp_vol:.5g} m3"
                        + (f" (+ {lost_vol:.5g} m3 on {len(lost)} CHD/inactive cells left out)" if lost else "")
                        + ("" if ok else "  <- dry top UZF cells without NEWTON receive nothing")))
            if lost:
                res.append(("UZF landflag cells in constant-head or inactive cells", "INFO",
                            f"{len(lost)} landflag cells (e.g. UZF {lost[:4]}) are CHD or inactive cells: MF6 applies "
                            f"no infiltration there ({lost_vol:.5g} m3 of input, "
                            f"{lost_vol / max(exp_vol + lost_vol, 1e-30):.1%})"))

    # ------------------------------------------------------------ 6 structure
    by_col: dict = {}
    by_cell = {c["cell"]: n for n, c in cells.items()}
    for n, c in cells.items():
        by_col.setdefault(c["cell"][1:], []).append(n)
    multi_land = [col for col, ns in by_col.items() if sum(cells[n]["land"] for n in ns) > 1]
    res.append(("one landflag=1 cell per column", not multi_land,
                f"{len(multi_land)} columns with several landflag=1 cells (finf applied in every layer)"))
    bad_ivc = []
    for n, c in cells.items():
        k, i, j = c["cell"]
        below = by_cell.get((k + 1, i, j))
        if c["ivc"] == 0 and below is not None:
            bad_ivc.append(f"{n}: ivertcon 0 but UZF cell {below} is below")
        elif c["ivc"] != 0 and c["ivc"] != below:
            bad_ivc.append(f"{n}: ivertcon {c['ivc']} but the cell below is {below}")
    res.append(("ivertcon chains to the UZF cell directly below", not bad_ivc,
                "; ".join(bad_ivc[:3]) + (" (flopy: pass 0-based ifno, -1 = none)" if bad_ivc else "")))
    stacked = any(c["cell"][0] > min(cells[m]["cell"][0] for m in by_col[c["cell"][1:]]) for c in cells.values())
    if stacked and not newton:
        res.append(("stacked UZF cells need NEWTON", False, "no NEWTON in the GWF options"))
    sto = [p for p in pk if p[0] == "STO6"]
    if sto:
        s = flopy.mf6.MFSimulation.load(sim_ws=str(a.ws), load_only=["dis", "sto"], verbosity_level=0)
        sy = np.asarray(s.get_model(a.gwf).sto.sy.array).reshape(mg.nlay, mg.nrow, mg.ncol)
        dif = [abs(sy[c["cell"]] - (c["thts"] - c["thtr"])) for c in cells.values()]
        if max(dif) <= a.sy_tol:
            res.append((f"STO sy == thts - thtr (+-{a.sy_tol})", True, f"max |diff| = {max(dif):.4g}"))
        elif all(sto_steady_flags(a.ws, pk, nper)):
            res.append((f"STO sy == thts - thtr (+-{a.sy_tol})", "INFO", f"max |diff| = {max(dif):.4g}; every period "
                        "is steady state, so sy has no effect"))
        else:
            res.append((f"STO sy == thts - thtr (+-{a.sy_tol})", "WARN",
                        f"max |diff| = {max(dif):.4g}: the water table moves with sy, the unsaturated zone drains "
                        "thts - thtr; inconsistent values shift the water table (sy 0.25 vs 0.30: +8.6 m, details.md "
                        "P4). Keep them if the problem states both, else set sy = thts - thtr"))
    if "SIMULATE_ET" in uopts and stacked and periods:
        # v2.7 (skill gap G8, step 2b MPK09): ET of a stacked column reaches below the land cell only through the
        # cells' own EXTDP; period data on the land cell alone leaves EXTDP = 0 below (ET from the top 0.5 m only)
        top = np.asarray(mg.top).reshape(mg.nrow, mg.ncol)
        botm = np.asarray(mg.botm).reshape(mg.nlay, mg.nrow, mg.ncol)

        def ztop(cell):
            k, i, j = cell
            return float(top[i, j]) if k == 0 else float(botm[k - 1, i, j])
        first = periods[min(periods)]
        short = []
        for col, ns in by_col.items():
            land = [n for n in ns if cells[n]["land"]]
            if len(ns) < 2 or not land:
                continue
            row = first.get(land[0]) or []
            ext = row[2] if len(row) > 2 and row[2] is not None else 0.0
            if ext <= 0:
                continue
            zl = ztop(cells[land[0]]["cell"])
            for n in ns:
                if n in land:
                    continue
                r = first.get(n) or []
                e = r[2] if len(r) > 2 and r[2] is not None else 0.0
                if ztop(cells[n]["cell"]) > zl - ext and e <= 0:
                    short.append(n)
        res.append(("EXTDP on the stacked UZF cells within the extinction depth", "WARN" if short else True,
                    (f"{len(short)} UZF cells below a land cell lie within its extinction depth but have EXTDP = 0 "
                     f"(e.g. UZF {short[:4]}): ET is drawn only from the land cell (step 2b MPK09: ET from the top "
                     "0.5 m instead of the 1.5 m root zone, +21 % load). Give EXTDP / EXTWC to every cell of the "
                     "column, FINF / PET to the land cell (uzf section 1)") if short else ""))
    ntw = dims.get("NTRAILWAVES", 7)
    res.append(("ntrailwaves >= 7", ntw >= 7, f"ntrailwaves = {ntw}"))
    rch = [p for p in pk if p[0] in ("RCH6", "RCHA6")]
    res.append(("no RCH package next to UZF", not rch or a.allow_rch,
                f"{[p[2] for p in rch]} adds recharge on top of UZF (use --allow-rch if on other cells)" if rch else ""))
    hds = a.ws / f"{a.gwf}.hds"
    hall = flopy.utils.HeadFile(str(hds)).get_alldata() if hds.exists() and hds.stat().st_size > 0 else None
    if hall is None:
        res.append(("head above land surface / landflag cells dry", "SKIP",
                    "no heads saved (OC head_filerecord + saverecord HEAD ALL)"))
    else:
        outlet = any(p[0] == "DRN6" for p in pk) or "SIMULATE_GWSEEP" in uopts
        above = 0
        for n, c in land.items():
            k, i, j = c["cell"]
            col = hall[:, :, i, j]
            wet = np.where(np.abs(col) < 1e29, col, -np.inf).max(axis=1)
            if np.any(wet > top[i, j] + 1e-3):
                above += 1
        res.append(("head above land surface only with an outlet", above == 0 or outlet,
                    f"{above} UZF columns with head > top" + ("" if outlet else " and no DRN / SIMULATE_GWSEEP")))
        if stacked or not newton:
            dry = sum(1 for c in land.values() if np.any(np.abs(hall[:, c["cell"][0], c["cell"][1], c["cell"][2]]) >= 1e29))
            if dry and not newton:
                res.append(("landflag cells not dry without NEWTON", False, f"{dry} landflag cells are dry at some time"))

    # warnings on options and values
    f_all = [r[0] for pr in periods.values() for r in pr.values() if r[0] is not None]
    p_all = [r[1] for pr in periods.values() for r in pr.values() if r[1] is not None]
    if p_all and max(p_all) > 0 and not {"SIMULATE_ET", "LINEAR_GWET", "SQUARE_GWET"} & set(uopts):
        warns.append("PET > 0 but no SIMULATE_ET/LINEAR_GWET/SQUARE_GWET: PET is ignored (ET = 0)")
    if "SIMULATE_ET" in uopts and not {"LINEAR_GWET", "SQUARE_GWET"} & set(uopts):
        warns.append("SIMULATE_ET without LINEAR_GWET/SQUARE_GWET: no groundwater ET, only UZ ET")
    if {"LINEAR_GWET", "SQUARE_GWET"} & set(uopts) and "SIMULATE_ET" not in uopts:
        warns.append("LINEAR/SQUARE_GWET without SIMULATE_ET: groundwater ET is still simulated, UZ ET is not")
    if "UNSAT_ETAE" in uopts:
        warns.append("UNSAT_ETAE: MF6 6.8.1 crashed (forrtl floating overflow) whenever theta fell to extwc; "
                     "UNSAT_ETWC is the robust choice")
        if any(r[5] is not None and r[5] > 0 for pr in periods.values() for r in pr.values()):
            warns.append("UNSAT_ETAE with hroot > 0: root potential should be negative (tested: UZET 5 % of PET)")
    if f_all and max(f_all) > 0:
        fmd, unote = mf6_units.to_m_per_d(max(f_all), a.ws, a.gwf)
        if fmd > 0.1:
            warns.append(f"finf up to {max(f_all):g} ({fmd:.4g} m/d; {unote}): mm/d or mm/yr not converted? "
                         "(1 m/d = 365 m/yr; fine for a storm, a recharge basin or irrigation)")
    if p_all and max(p_all) > 0:
        pmd, unote = mf6_units.to_m_per_d(max(p_all), a.ws, a.gwf)
        if pmd > 0.02:
            warns.append(f"pet up to {max(p_all):g} ({pmd:.4g} m/d; {unote}): mm not converted?")
    if f_all and cells and max(f_all) > min(c["vks"] for c in cells.values()):
        infos.append("finf > vks somewhere: the excess is rejected (REJ-INF; a WARN follows if > 1 % of the "
                     "applied water is rejected)")
    flags = sto_steady_flags(a.ws, pk, nper)
    if flags[0] and not all(flags) and all(c["thti"] <= c["thtr"] + 1e-6 for c in land.values()):
        warns.append("steady-state first period then transient with thti = thtr: the steady period does not "
                     "fill the UZ profile; the transient part restarts from a dry profile (set thti = theta_eq)")

    # ------------------------------------------------------------ 7 kinematic wave
    gwr = gser.get("UZF-GWRCH", np.zeros_like(gt))
    if a.kw and not gser:
        res.append(("wetting-front arrival vs kinematic wave", "SKIP", "needs the GWF budget file (UZF-GWRCH)"))
        a.kw = None
    if a.et is not None and not gser and not vol:
        res.append(("UZET + GWET == PET (2 %)", "SKIP", "needs the UZF and GWF budget files"))
        a.et = None
    if a.kw:
        finf, vks, thtr, thts, eps, depth = a.kw
        thti = thtr if a.thti is None else a.thti
        tk, th1 = kw_arrival(finf, vks, thtr, thts, eps, depth, thti)
        ts = first_cross(gt, gwr, 0.5 * finf * land_area)
        err = abs(ts - tk) / tk if np.isfinite(ts) else float("inf")
        res.append((f"wetting-front arrival vs kinematic wave (<= {a.kw_tol:.0%})", err <= a.kw_tol,
                    f"sim {ts:.1f} d vs KW {tk:.1f} d (theta1={th1:.4f}, v={finf / (th1 - thti):.4g} m/d), err {err:.2%}"
                    + ("" if err <= a.kw_tol else ": compare the --kw values with the model's UZF input (next line); "
                       "a match there points to the grid / ntrailwaves (P16) or a stacked column without NEWTON (P1)")))
        # the --kw values against the model's own UZF input: a difference names the cause (P3, P7)
        lc = list(land.values())
        model = {"VKS": [c["vks"] for c in lc], "THTR": [c["thtr"] for c in lc], "THTS": [c["thts"] for c in lc],
                 "EPS": [c["eps"] for c in lc], "THTI": [c["thti"] for c in lc]}
        pd0 = periods.get(0, {})
        fin = [pd0[n][0] for n in land if n in pd0 and pd0[n] and pd0[n][0] is not None]
        if fin:
            model["FINF"] = fin
        given = {"FINF": finf, "VKS": vks, "THTR": thtr, "THTS": thts, "EPS": eps}
        if a.thti is not None:
            given["THTI"] = a.thti
        hint = {"EPS": "Brooks-Corey/Burdine eps = (2 + 3 lambda) / lambda; Mualem 2.5 + 2/lambda (P3)",
                "VKS": "vks in m/d (cm/h x 0.24, m/s x 86400), not NPF k (P2)",
                "FINF": "finf in m/d (mm/d / 1000, in/h x 0.6096) (P7)",
                "THTI": "thti is the initial water content (P3)", "THTR": "residual water content",
                "THTS": "saturated water content"}
        diff = []
        for k, v in given.items():
            vals = model.get(k)
            if vals and not all(abs(m - v) <= 1e-6 * max(abs(v), 1e-12) + 1e-9 for m in vals):
                diff.append(f"{k} model {min(vals):.4g}{'..' + format(max(vals), '.4g') if max(vals) != min(vals) else ''}"
                            f" vs --kw {v:.4g} ({hint[k]})")
        res.append(("--kw parameters = the model's UZF input (land cells)", not diff,
                    "; ".join(diff) if diff else "FINF, VKS, THTR, THTS, EPS" + (", THTI" if a.thti is not None
                                                                                 else "") + " match"))

    # ------------------------------------------------------------ 8 ET
    uzet_v = -vol.get("UZET", 0.0)
    gwet_v = -float(np.sum(gser.get("UZF-GWET", np.zeros_like(gt)) * dtg))
    if a.et is not None:
        want = a.et * land_area * float(gt[-1])
        got = uzet_v + gwet_v
        res.append(("UZET + GWET == PET (2 %)", abs(got - want) <= 0.02 * want,
                    f"UZET {uzet_v:.5g} + GWET {gwet_v:.5g} = {got:.5g} vs PET*A*t {want:.5g} m3"))

    # ------------------------------------------------------------ 9 seepage
    seep = -(gser.get("DRN", np.zeros_like(gt))[-1] + gser.get("UZF-GWD", np.zeros_like(gt))[-1])
    if a.expect_seep:
        res.append(("groundwater seepage > 0 (DRN + UZF-GWD)", seep > 0, f"{seep:.5g} m3/d at the end"))

    # ------------------------------------------------------------ 10 GWT / UZT
    if a.gwt:
        glst = (a.ws / f"{a.gwt}.lst").read_text(errors="replace")
        w, nskip = worst_pct(lst_tables(glst, "MASS"))
        res.append((f"GWT mass budget |%diff| <= {a.tol}", "SKIP" if w is None else w <= a.tol,
                    "no MASS BUDGET table in the GWT .lst (OC printrecord BUDGET)" if w is None else f"max={w:.3g}%"))
        _, gpk = nam_packages(a.ws, a.gwt)
        uzt_all = [p for p in gpk if p[0] == "UZT6"]
        # the UZT of THIS UZF package: FLOW_PACKAGE_NAME = uzf_name (without it MF6 matches the package name)
        uzt = [p for p in uzt_all if flow_package_name(a.ws / p[1], p[2]) == uzf_name.upper()]
        ssm_uzf = any(re.search(rf"^\s*{re.escape(uzf_name)}\s", (a.ws / p[1]).read_text(errors="replace"), re.I | re.M)
                      for p in gpk if p[0] == "SSM6")
        gw_vol = float(np.sum(gwr * dtg))
        if not uzt:
            res.append((f"UZF recharge carries solute (a UZT for {uzf_name} in {a.gwt})", gw_vol <= 1e-9 or ssm_uzf,
                        f"{gw_vol:.5g} m3 of UZF recharge reach the water table; UZT packages in {a.gwt}: "
                        + (", ".join(f"{p[2]} -> {flow_package_name(a.ws / p[1], p[2])}" for p in uzt_all) or "none")
                        + ("" if gw_vol <= 1e-9 or ssm_uzf else
                           f" -> without a UZT for {uzf_name} that water enters the aquifer at C = 0: add UZT "
                           "(FLOW_PACKAGE_NAME " + uzf_name + ")")))
        if uzt:
            w, nskip = worst_pct(lst_tables(glst, uzt[0][2]))
            res.append((f"UZT package budget |%diff| <= {a.tol}", "SKIP" if w is None else w <= a.tol,
                        "no UZT table in the GWT .lst (UZT print_flows + OC printrecord BUDGET)" if w is None
                        else f"max={w:.3g}% ({nskip} ~zero steps skipped)"))
            tb = re.findall(r"BUDGET\s+FILEOUT\s+(\S+)", (a.ws / uzt[0][1]).read_text(), re.I)
            if a.kw and a.cinf and tb:
                tser, tt = cbc_series(a.ws / tb[0])
                mass = -tser.get("GWF", np.zeros_like(tt))
                gw_t = np.interp(tt, gt, gwr)
                crech = np.where(gw_t > 1e-12, mass / np.maximum(gw_t, 1e-30), 0.0)
                tsol = first_cross(tt, crech, 0.5 * a.cinf)
                err = abs(tsol - tk) / tk if np.isfinite(tsol) else float("inf")
                res.append(("solute arrival (C_recharge = 0.5 C) vs kinematic wave (5 %)", err <= 0.05,
                            f"sim {tsol:.1f} d vs KW {tk:.1f} d, err {err:.2%}; final C_recharge {crech[-1]:.4g}"))

    # ------------------------------------------------------------ summary
    gwd = -float(np.sum(gser.get("UZF-GWD", np.zeros_like(gt)) * dtg))
    togw = -vol.get("GWF", 0.0)
    z = lambda v: float(v) + 0.0                     # print 0 instead of -0
    print(f"  cumulative m3 over {gt[-1]:g} d: applied {z(vol.get('INFILTRATION', 0)):.5g}, "
          f"rejected {z(-vol.get('REJ-INF', 0)):.5g}, UZET {z(uzet_v):.5g}, "
          f"UZ storage gain {z(-vol.get('STORAGE', 0)):.5g}, to water table {z(togw):.5g}, "
          f"GWET {z(gwet_v):.5g}, GWD {z(gwd):.5g}")
    net = togw - gwet_v - gwd
    print(f"  net recharge to the water table (GWRCH - GWET - GWD) = {z(net):.5g} m3 "
          f"= {z(net / max(land_area * gt[-1], 1e-30)):.4g} m/d averaged over the landflag area; "
          f"final rates: GWRCH {z(gwr[-1]):.5g}, seepage {z(seep):.5g} m3/d")
    for m in warns:
        print(f"[WARN] {m}")
    for m in infos:
        print(f"[INFO] {m}")
    for name, ok, info in res:
        tag = ok if isinstance(ok, str) else ("PASS" if ok else "FAIL")
        print(f"[{tag}] {name} {info}")
    return 1 if any(not isinstance(ok, str) and not ok for _, ok, _ in res) else 0   # numpy bools too


if __name__ == "__main__":
    sys.exit(main())

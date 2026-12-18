"""Post-run checks for a MODFLOW 6 GWF model with a MAW package. Exit code 1 if any check FAILs.
[SKIP] = not checked (an output file is missing; the line says what to add), [INFO] = a fact; neither makes
the exit code 1.

Usage:
  python check_maw.py WS [--gwf gwf] [--maw PNAME] [--tol 1] [--allow-reduction]
                         [--thiem T R1 [--skin HK_SKIN R_SKIN K]]
                         [--theis T S H0 [--tmin T]]

Uses the MAW options head_filerecord and budget_filerecord (and save_flows), and OC
printrecord BUDGET (all as in reference/maw_template.py). Without the MAW budget file checks 3-5
are SKIPPED (check 9 then reads the MAW records of the GWF budget file); without the MAW head
file checks 6-8 are SKIPPED; without printrecord BUDGET check 2 is SKIPPED.

Checks:
  1. mfsim.lst reports Normal termination (prints the ERROR REPORT block if not)
  2. worst PERCENT DISCREPANCY <= --tol over the model-level VOLUME BUDGET tables only
     (the '<MAW> BUDGET FOR ENTIRE MODEL' package tables are skipped here: see check 3)
  3. MAW continuity, every well and saved step, from the MAW budget file:
     sum(GWF connections) + RATE + FW-RATE + STORAGE + CONSTANT (+ mover terms) ~ 0,
     |residual| <= tol % of the largest term (v2.6.3: at least 1e-3 of the well's peak term over the run, so an
     idle well's solver noise is not judged against its own ~0 flow)
  4. per-layer inflow sums to Q: sum of the per-connection aquifer->well flows equals
     -(RATE + FW-RATE + CONSTANT + STORAGE) within 1e-3 of the well's flow (the MAW head is solved
     iteratively: an idle well with cross-flow showed 1.1e-4 at the solver closure), and the GWF
     model budget (MAW entries in the
     GWF cbc) equals minus the MAW-package connection flows, connection by connection
  5. rate delivered vs requested (from the MAW PERIOD data, carried over between periods):
     any |RATE| below the requested |rate| (rate_scaling, head_limit, shut_off) is a FAIL
     unless --allow-reduction, which reports the shortfall instead
  6. well-bore head >= well bottom and not 1e30; connected cells not dry (reported)
  7. --thiem T R1: single-layer confined steady well. Analytical well-bore head
        h_w = h(r1) - |Q|/(2 pi T) ln(r1/r_w)  [- |Q|/(2 pi b)(1/HK_SKIN - 1/K) ln(R_SKIN/r_w) with --skin]
     with h(r1) the GWF head on the well row at distance ~R1 (use R1 >= 5 dx), r_w from
     PACKAGEDATA, Q the simulated aquifer->well flow. PASS if |error| <= 1 % of the drawdown
     h(r1) - h_w. Also prints the cell head and the equivalent radius r_eq it implies.
     (verified template: 0.01 %; CUMULATIVE + --skin: 0.00 %; T off by 10 %: 9.99 % -> FAIL)
  8. --theis T S H0: well-bore drawdown H0 - h_w(t) vs Theis at r = r_w for t >= --tmin,
     NRMSE (vs max s) <= 2 %. Well-bore storage delays the early drawdown (details.md P10):
     use --tmin >= ~0.02 d for r_w = 0.1 m, T = 100 m2/d. (verified template: 0.13 %; S x10: 13.5 %)
  WARN: condeqn SKIN where the cell's equivalent radius (0.14 sqrt(dx^2 + dy^2)) exceeds 1.5 x radius_skin:
     SKIN drops the formation loss, so the well-bore head depends on the cell size (P2).
  WARN (v2.7): a THIEM / SKIN / CUMULATIVE well cell with dx/dy outside 0.67-1.5, or a row / column neighbour more
     than 1.5 x larger or smaller: the Peaceman r_eq assumes a square cell among equal ones (step 2b EPK05).
  9. GWT coupling (only if the simulation has a GWT model), when water flows from the well into the
     aquifer (injection or cross-flow) at some connection and step: FAIL when this MAW has no MWT and
     no SSM source (that water enters at C = 0), or only SSM while a well has more than one
     connection (cross-flow carries the aux C instead of the mixed well water; details.md P11).
     A well that only extracts, without cross-flow, needs neither.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import flopy
import numpy as np
from scipy.special import exp1

NOVAL = 1e29


def model_budgets(lst: str):
    """(rate TOTAL IN, rate PERCENT DISCREPANCY) for every model-level VOLUME BUDGET table."""
    out = []
    for blk in re.split(r"\n\s*(?=\S+ BUDGET FOR ENTIRE MODEL)", lst):
        if not blk.lstrip().startswith("VOLUME BUDGET FOR ENTIRE MODEL"):
            continue
        tin = re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", blk)
        pdc = re.findall(r"PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)", blk)
        if tin and pdc:
            out.append((abs(float(tin[-1])), float(pdc[-1])))
    return out


def requested_rates(maw, nper: int, nwell: int):
    """Per period: (rate, status) per well, carrying settings over from earlier periods."""
    spd = maw.perioddata.get_data() or {}
    rate = np.zeros(nwell)
    status = ["ACTIVE"] * nwell
    out = []
    for kper in range(nper):
        rec = spd.get(kper)
        if rec is not None:
            for r in rec:
                key = str(r["mawsetting"]).lower()
                if key == "rate":
                    rate[int(r["ifno"])] = float(r["mawsetting_data"])
                elif key == "status":
                    status[int(r["ifno"])] = str(r["mawsetting_data"]).upper()
        out.append((rate.copy(), list(status)))
    return out


def gwt_checks(ws: Path, pname: str, multi: bool, to_aquifer: float = float("inf")) -> list[tuple[bool, str]]:
    """GWT coupling of MAW pname. to_aquifer = largest flow from the well bore into the aquifer (m3/d, any
    connection and saved step): water that ENTERS the aquifer from the well needs a concentration (MWT, or SSM
    for a single-connection well); a well that only extracts, without cross-flow, needs neither (the pumped
    water leaves at the cell concentration)."""
    enters = to_aquifer > 1e-6
    nam = (ws / "mfsim.nam").read_text(errors="replace")
    msgs = []
    for fname in re.findall(r"^\s*GWT6\s+(\S+)", nam, flags=re.M | re.I):
        gnam = (ws / fname).read_text(errors="replace")
        has_mwt = False
        for mf in re.findall(r"^\s*MWT6\s+(\S+)", gnam, flags=re.M | re.I):
            txt = (ws / mf).read_text(errors="replace").lower()
            has_mwt |= bool(re.search(r"flow_package_name\s+" + re.escape(pname.lower()) + r"\b", txt))
        in_ssm = False
        for sf in re.findall(r"^\s*SSM6\s+(\S+)", gnam, flags=re.M | re.I):
            in_ssm |= bool(re.search(r"^\s*" + re.escape(pname) + r"\s", (ws / sf).read_text(errors="replace"),
                                     flags=re.M | re.I))
        if has_mwt:
            msgs.append((True, f"GWT model {fname}: MWT found for {pname}"))
        elif not enters:
            msgs.append((True, f"GWT model {fname}: no MWT" + (", SSM source" if in_ssm else "") + f" for {pname}; "
                               "OK: no water flows from the well into the aquifer (extraction only, no cross-flow), "
                               "the pumped water leaves at the cell concentration"))
        elif in_ssm:
            msgs.append((not multi, f"GWT model {fname}: no MWT, SSM source for {pname}" +
                         (f" -> wrong for a multi-layer well (cross-flow, up to {to_aquifer:.4g} m3/d from the well "
                          "into the aquifer, carries the aux C, not the mixed well water): add MWT" if multi
                          else " (OK: single-connection well)")))
        else:
            msgs.append((False, f"GWT model {fname}: neither MWT nor an SSM source for {pname}, and up to "
                                f"{to_aquifer:.4g} m3/d flows from the well into the aquifer (injection or "
                                "cross-flow) -> that water enters at C = 0"))
    return msgs


def skin_check(res, gwf, pk, conns) -> None:
    """condeqn SKIN holds only the skin loss: the formation (Thiem) loss from r_skin to the cell's equivalent radius
    is dropped, so the well-bore head follows the cell head and changes with the cell size (P2). WARN when that
    radius (Peaceman, 0.14 sqrt(dx^2 + dy^2), DIS grids) exceeds 1.5 x radius_skin."""
    skin = {int(r["ifno"]) for r in pk if str(r["condeqn"]).upper() == "SKIN"}
    if not skin or gwf.modelgrid.grid_type != "structured" or conns is None:
        return
    delr, delc = np.asarray(gwf.modelgrid.delr, float), np.asarray(gwf.modelgrid.delc, float)
    worst = None
    for r in conns:
        if int(r["ifno"]) not in skin:
            continue
        _, i, j = (int(v) for v in r["cellid"])
        req, rs = 0.14 * float(np.hypot(delr[j], delc[i])), float(r["radius_skin"])
        if rs > 0 and (worst is None or req / rs > worst[0]):
            worst = (req / rs, req, rs, int(r["ifno"]) + 1)
    if worst and worst[0] > 1.5:
        res.append(("MAW condeqn SKIN keeps the formation loss", "WARN",
                    f"well {worst[3]}: SKIN drops the Thiem loss from r_skin {worst[2]:.4g} m to the cell's r_eq "
                    f"{worst[1]:.3g} m (ln {worst[0]:.3g} = {np.log(worst[0]):.2f} x Q/(2 pi T) per connection), so the "
                    "well-bore head follows the cell head and changes with the cell size (P2: h_w 9.30 vs 6.92 m "
                    "CUMULATIVE; bench3 HPK02: Qmax 73 -> 62 L/s for 5 -> 1.25 m cells). For a skin use CUMULATIVE"))


def aspect_check(res, gwf, pk, conns) -> None:
    """v2.7 (skill gap G9, step 2b EPK05): THIEM / SKIN / CUMULATIVE take the cell's equivalent radius from the
    Peaceman formula, valid for a square cell among equal neighbours. WARN when a connected cell has dx / dy outside
    0.67-1.5 or a row / column neighbour differs from it by more than 1.5 x (DIS grids)."""
    thiem = {int(r["ifno"]) for r in pk if str(r["condeqn"]).upper() in ("THIEM", "SKIN", "CUMULATIVE")}
    if not thiem or gwf.modelgrid.grid_type != "structured" or conns is None:
        return
    delr, delc = np.asarray(gwf.modelgrid.delr, float), np.asarray(gwf.modelgrid.delc, float)
    bad = []
    for r in conns:
        if int(r["ifno"]) not in thiem:
            continue
        _, i, j = (int(v) for v in r["cellid"])
        dx, dy = float(delr[j]), float(delc[i])
        why = []
        if not 0.67 <= dx / dy <= 1.5:
            why.append(f"dx/dy = {dx:.4g}/{dy:.4g}")
        for jj in (j - 1, j + 1):
            if 0 <= jj < delr.size and not 1 / 1.5 <= delr[jj] / dx <= 1.5:
                why.append(f"column neighbour dx {delr[jj]:.4g} vs {dx:.4g}")
        for ii in (i - 1, i + 1):
            if 0 <= ii < delc.size and not 1 / 1.5 <= delc[ii] / dy <= 1.5:
                why.append(f"row neighbour dy {delc[ii]:.4g} vs {dy:.4g}")
        if why:
            bad.append(f"well {int(r['ifno']) + 1} cell {(i + 1, j + 1)}: {', '.join(why)}")
    if bad:
        res.append(("MAW well cell square among equal neighbours (Peaceman r_eq valid)", "WARN",
                    "; ".join(bad[:3]) + ": the well-bore head uses r_eq = 0.14 sqrt(dx^2 + dy^2), derived for a "
                    "square cell between equal ones; refine uniformly around the well (step 2b EPK05: a 12 x 2 m well "
                    "cell gave +5.6 % discharge)"))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default="gwf")
    ap.add_argument("--maw", default=None, help="MAW package name (default: the first MAW package)")
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--allow-reduction", action="store_true")
    ap.add_argument("--thiem", nargs=2, type=float, metavar=("T", "R1"))
    ap.add_argument("--skin", nargs=3, type=float, metavar=("HK_SKIN", "R_SKIN", "K"))
    ap.add_argument("--theis", nargs=3, type=float, metavar=("T", "S", "H0"))
    ap.add_argument("--tmin", type=float, default=0.0)
    a = ap.parse_args()
    res: list[tuple[str, bool, str]] = []

    sim_lst = (a.ws / "mfsim.lst").read_text(errors="replace")
    if "Normal termination" not in sim_lst:
        lines = sim_lst.splitlines()
        s = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), max(len(lines) - 15, 0))
        print("[FAIL] normal termination\n" + "\n".join(lines[s:s + 15]))
        print("  (no ERROR REPORT? look for 'forrtl' on stdout, e.g. flowing_well fwrlen = 0)")
        return 1
    res.append(("normal termination", True, ""))

    lst = (a.ws / f"{a.gwf}.lst").read_text(errors="replace")
    steps = model_budgets(lst)
    if steps:
        big = max(t for t, _ in steps)
        live = [(t, p) for t, p in steps if t > 1e-6 * max(big, 1e-30)]
        wt, worst = max(live, key=lambda x: abs(x[1])) if live else (0.0, 0.0)
        res.append((f"model budget |%diff| <= {a.tol}", abs(worst) <= a.tol,
                    f"max={abs(worst):.3g}% over {len(live)} steps (VOLUME BUDGET tables only; "
                    f"TOTAL IN of that step {wt:.4g} m3/d" + (", ~no flow: is the well off?)" if wt < 1e-3 else ")")))
    else:
        res.append((f"model budget |%diff| <= {a.tol}", "SKIP", "no VOLUME BUDGET in .lst (add printrecord BUDGET to "
                    "OC to check it)"))

    sim = flopy.mf6.MFSimulation.load(sim_ws=str(a.ws), load_only=["dis", "maw", "tdis"], verbosity_level=0)
    gwf = sim.get_model(a.gwf)
    maws = [p for p in gwf.packagelist if p.package_type == "maw"]
    if not maws:
        print("[FAIL] no MAW package in the model")
        return 1
    maw = next((p for p in maws if p.package_name.lower() == (a.maw or "").lower()), maws[0])
    pname = maw.package_name.upper()
    shape = gwf.modelgrid.shape
    pk = maw.packagedata.get_data()
    nwell = len(pk)
    radius = {int(r["ifno"]): float(r["radius"]) for r in pk}
    bottom = {int(r["ifno"]): float(r["bottom"]) for r in pk}
    conns = maw.connectiondata.get_data()
    skin_check(res, gwf, pk, conns)
    aspect_check(res, gwf, pk, conns)
    def readable(p: Path) -> bool:             # an output file can exist but be empty (nothing was saved)
        return p.exists() and p.stat().st_size > 0

    cbcf = maw.budget_filerecord.get_data()
    hdf = maw.head_filerecord.get_data()
    cbcf = cbcf if cbcf is not None and readable(a.ws / cbcf[0][0]) else None
    hdf = hdf if hdf is not None and readable(a.ws / hdf[0][0]) else None
    gpath = a.ws / f"{a.gwf}.cbc"
    gcbc = flopy.utils.CellBudgetFile(str(gpath), precision="double") if readable(gpath) else None
    gnames = [n.decode().strip() for n in gcbc.get_unique_record_names()] if gcbc is not None else []
    per = sim.tdis.perioddata.get_data()
    req = requested_rates(maw, len(per), nwell)
    to_aquifer = None                    # largest flow from the well bore into the aquifer (any connection, step)
    g = None
    if cbcf is None:
        for name in ("MAW continuity (GWF+RATE+FW+STORAGE+CONSTANT = 0)", "per-connection inflows sum to the well "
                     "discharge"):
            res.append((name, "SKIP", "no MAW budget file (BUDGET FILEOUT missing or empty): add budget_filerecord "
                        "(and save_flows) to check it"))
        if "MAW" in gnames:
            # GWF budget, one record per MAW connection: node2 = well number, q > 0 = water from the well into the
            # aquifer. Without MAW well storage the sum over a well's connections is its delivered RATE.
            recs = gcbc.get_data(text="MAW", paknam2=pname) or gcbc.get_data(text="MAW")
            to_aquifer = max(float(np.max(d["q"], initial=0.0)) for d in recs)
            short = []
            # last saved step of each period only: there the well-bore storage term (not separated here) is ~0,
            # while a head_limit / rate_scaling reduction persists
            gks = [tuple(int(v) for v in k) for k in gcbc.get_kstpkper()]
            for ks in [max(k for k in gks if k[1] == p) for p in sorted({k[1] for k in gks})]:
                d = (gcbc.get_data(text="MAW", kstpkper=ks, paknam2=pname) or gcbc.get_data(text="MAW", kstpkper=ks))
                if not d:
                    continue
                deliv = np.zeros(nwell)
                np.add.at(deliv, np.asarray(d[0]["node2"], int) - 1, np.asarray(d[0]["q"], float))
                rq, st = req[int(ks[1])]
                for w in range(nwell):
                    if st[w] == "ACTIVE" and rq[w] != 0 and abs(deliv[w]) < abs(rq[w]) * (1 - 1e-2):
                        short.append((ks, w, rq[w], deliv[w]))
            if short:
                ks, w, rq, rt = min(short, key=lambda s: abs(s[3]) / abs(s[2]))
                info = (f"from the GWF budget at the end of each period (MAW has no BUDGET FILEOUT; 1 % tolerance): "
                        f"{len(short)} well-steps reduced; worst: well {w + 1} kstpkper {ks} delivered {rt:.3f} of "
                        f"{rq:.3f} ({abs(rt) / abs(rq):.1%})")
                res.append(("rate delivered = rate requested", a.allow_reduction,
                            info + ("  [allowed: report the shortfall]" if a.allow_reduction else
                                    "  (rate_scaling/head_limit/shut_off reduced it; pass --allow-reduction if "
                                    "intended)")))
            else:
                res.append(("rate delivered = rate requested", True,
                            "no reduction (MAW records of the GWF budget, end of each period, 1 % tolerance)"))
        else:
            res.append(("rate delivered = rate requested", "SKIP", "MAW has no BUDGET FILEOUT and the GWF budget file "
                        "has no MAW record: add budget_filerecord to MAW (or save_flows + BUDGET in OC)"))
    else:
        mcbc = flopy.utils.CellBudgetFile(str(a.ws / cbcf[0][0]), precision="double")
        kstpkper = [(int(k), int(p)) for k, p in mcbc.get_kstpkper()]
        names = [n.decode().strip() for n in mcbc.get_unique_record_names()]

        def term(name, ks):
            if name not in names:
                return np.zeros(nwell)
            out = np.zeros(nwell)
            for r in mcbc.get_data(text=name, kstpkper=ks)[0]:
                out[int(r["node"]) - 1] += float(r["q"])
            return out

        worst_res, worst_sum, worst_gwf, short, steps_w = 0.0, 0.0, 0.0, [], []
        to_aquifer = 0.0
        other = [n for n in names if n not in ("GWF", "RATE", "FW-RATE", "STORAGE", "CONSTANT")]
        for ks in kstpkper:
            g = mcbc.get_data(text="GWF", kstpkper=ks)[0]
            to_aquifer = max(to_aquifer, float(-np.min(g["q"], initial=0.0)))     # q < 0 = well -> aquifer
            gsum, gabs = np.zeros(nwell), np.zeros(nwell)
            for r in g:
                gsum[int(r["node"]) - 1] += float(r["q"])
                gabs[int(r["node"]) - 1] += abs(float(r["q"]))      # an idle well has flows that cancel
            rate, fw, sto, cst = (term(n, ks) for n in ("RATE", "FW-RATE", "STORAGE", "CONSTANT"))
            oth = sum((term(n, ks) for n in other), np.zeros(nwell))
            # water handed to (or received from) the water mover is booked separately: RATE is 0 when all of a
            # pumped well's water goes to MVR (RATE-TO-MVR carries it), so include the mover terms below
            mvr = sum((term(n, ks) for n in ("RATE-TO-MVR", "FW-RATE-TO-MVR", "CONSTANT-TO-MVR", "FROM-MVR")),
                      np.zeros(nwell))
            delivered = rate + term("RATE-TO-MVR", ks)
            resid = gsum + rate + fw + sto + cst + oth
            scale = np.maximum.reduce([gabs, np.abs(rate), np.abs(fw), np.abs(sto), np.abs(cst), np.full(nwell, 1e-12)])
            exp_sum = -(rate + fw + cst + sto + mvr)
            dif = np.abs(gsum - exp_sum)
            steps_w.append((resid, scale, dif, np.maximum(np.abs(exp_sum), gabs)))
            if "MAW" in gnames:                             # GWF side: one entry per connection, sign flipped
                gg = gcbc.get_data(text="MAW", kstpkper=ks)
                gg = [x for x in gg if len(x) == len(g)]
                if gg:
                    d = np.abs(np.asarray(gg[0]["q"]) + np.asarray(g["q"]))
                    worst_gwf = max(worst_gwf, float(d.max()) / max(float(np.abs(g["q"]).max()), 1e-9))
            rq, st = req[ks[1]]
            for w in range(nwell):
                if st[w] == "ACTIVE" and rq[w] != 0 and abs(delivered[w]) < abs(rq[w]) * (1 - 1e-6):
                    short.append((ks, w, rq[w], delivered[w]))
        # v2.6.3: each well's residual judged against max(its largest term of the step, 1e-3 x its peak term over
        # the run): an idle well (q = 0, e.g. a steady pre-pumping period) carries only solver noise (5e-6 m3/d was
        # judged 100 %); residuals < 1e-6 m3/d are ignored as before
        peak = np.max([sc for _, sc, _, _ in steps_w], axis=0) if steps_w else np.zeros(nwell)
        peak_d = np.max([dn for _, _, _, dn in steps_w], axis=0) if steps_w else np.zeros(nwell)
        for resid, scale, dif, den in steps_w:
            rel = np.where(np.abs(resid) < 1e-6, 0.0, np.abs(resid) / np.maximum(scale, 1e-3 * peak))
            worst_res = max(worst_res, float(np.max(rel)) * 100)
            d2 = np.where(dif < 1e-6, 0.0, dif / np.maximum(np.maximum(den, 1e-3 * peak_d), 1e-9))
            worst_sum = max(worst_sum, float(np.max(d2)))
        res.append(("MAW continuity (GWF+RATE+FW+STORAGE+CONSTANT = 0)", worst_res <= a.tol,
                    f"max residual {worst_res:.2g}% of the largest term over {len(kstpkper)} steps"))
        res.append(("per-connection inflows sum to the well discharge", worst_sum <= 1e-3,
                    f"max rel. diff {worst_sum:.2g} (tolerance 1e-3: solver closure)"))
        if "MAW" in gnames:
            res.append(("GWF-budget MAW flows = -(MAW-package connection flows)", worst_gwf <= 1e-6,
                        f"max rel. diff {worst_gwf:.2g}"))
        if short:
            ks, w, rq, rt = min(short, key=lambda s: abs(s[3]) / abs(s[2]))
            info = (f"{len(short)} well-steps reduced; worst: well {w + 1} kstpkper {ks} "
                    f"(0-based kstp, kper) delivered {rt:.3f} of {rq:.3f} m3/d ({abs(rt) / abs(rq):.1%})")
            res.append(("rate delivered = rate requested", a.allow_reduction,
                        info + ("  [allowed: report the shortfall]" if a.allow_reduction else
                                "  (rate_scaling/head_limit/shut_off reduced it; pass --allow-reduction if intended)")))
        else:
            res.append(("rate delivered = rate requested", True, "no reduction"))

    hw_all = None
    if hdf is None:
        res.append(("well-bore head valid (>= bottom, not 1e30)", "SKIP",
                    "no MAW head file (HEAD FILEOUT missing or empty): add head_filerecord to check it"))
    else:
        mhds = flopy.utils.HeadFile(str(a.ws / hdf[0][0]), text="HEAD")
        hw_all = mhds.get_alldata().reshape(len(mhds.get_times()), -1)
        bad = [(w, float(hw_all[-1, w])) for w in range(nwell)
               if abs(hw_all[-1, w]) >= NOVAL or hw_all[-1, w] < bottom[w] - 1e-6]
        res.append(("well-bore head valid (>= bottom, not 1e30)", not bad,
                    f"last step: {', '.join(f'{h:.4f}' for h in hw_all[-1])}" + (f"  bad: {bad}" if bad else "")))
    cells = [tuple(int(v) for v in r["cellid"]) for r in conns]
    hpath = a.ws / f"{a.gwf}.hds"
    h = flopy.utils.HeadFile(str(hpath)).get_data() if readable(hpath) else None
    if h is not None:
        hc = [float(h[c]) for c in cells]
        botm = np.asarray(gwf.modelgrid.botm)
        dry = [c for c, v in zip(cells, hc) if abs(v) >= NOVAL or v < botm[c] - 1e-9]
        res.append(("connected cells wet (last step)", True,
                    f"{len(dry)} dry: {[tuple(x + 1 for x in c) for c in dry]} (their connections carry 0; report it)"
                    if dry else "all wet"))

    # per-connection table at the last step
    if cbcf is not None:
        last_of_period = [max(k for k in kstpkper if k[1] == p) for p in sorted({k[1] for k in kstpkper})]
        for ks in last_of_period:
            g = mcbc.get_data(text="GWF", kstpkper=ks)[0]
            print(f"  per-connection aquifer->well flow, end of period {ks[1] + 1} (m3/d, + = aquifer to well):")
            for r in g:
                L, i, j = np.unravel_index(int(r["node2"]) - 1, shape)
                print(f"    well {int(r['node'])} cell (L{L + 1}, r{i + 1}, c{j + 1})  q={float(r['q']):10.3f}")

    if (a.thiem or a.theis) and (hw_all is None or g is None or h is None):
        res.append(("well-bore head vs Thiem / Theis", "SKIP", "needs the MAW head and budget files "
                    "(head_filerecord, budget_filerecord) and the GWF head file"))
        a.thiem = a.theis = None

    if a.thiem:
        t, r1 = a.thiem
        w, cell = 0, cells[0]
        _, i, j = cell
        xc = np.asarray(gwf.modelgrid.xcellcenters)[i]
        dist = xc - xc[j]
        jj = int(np.argmin(np.abs(dist - r1)))
        rr = float(dist[jj])
        q = float(g["q"].sum())
        rw = radius[w]
        hw = float(hw_all[-1, w])
        ana = float(h[0, i, jj]) - abs(q) / (2 * np.pi * t) * np.log(rr / rw)
        tag = "Thiem"
        if a.skin:
            ks, rs, k = a.skin
            ana -= abs(q) / (2 * np.pi * (t / k)) * (1 / ks - 1 / k) * np.log(rs / rw)
            tag = "Thiem + skin"
        sd = float(h[0, i, jj]) - ana
        err = abs(hw - ana) / max(abs(sd), 1e-12)
        hcell = float(h[cell])
        req_ = rr * np.exp(-2 * np.pi * t * (float(h[0, i, jj]) - hcell) / abs(q))
        print(f"  {tag}: h(r1={rr:.1f})={float(h[0, i, jj]):.4f}  h_w sim={hw:.4f} ana={ana:.4f}  "
              f"cell head={hcell:.4f} (= Thiem head at r_eq={req_:.3f} m; NOT the bore head)")
        res.append((f"well-bore head vs {tag} (r_w={rw:g} m)", err <= 0.01, f"error {err:.2%} of the drawdown"))

    if a.theis:
        t, s, h0 = a.theis
        rw = radius[0]
        th = np.array(mhds.get_times())
        m = th >= max(a.tmin, 1e-30)
        q = abs(float(req[0][0][0])) if req[0][0][0] != 0 else abs(float(g["q"].sum()))
        sim_s = h0 - hw_all[m, 0]
        ana_s = q / (4 * np.pi * t) * exp1(rw * rw * s / (4 * t * th[m]))
        nrmse = float(np.sqrt(np.mean((sim_s - ana_s) ** 2)) / max(float(ana_s.max()), 1e-12))
        print(f"  Theis at r_w: t={th[m][0]:.3g}: s sim={sim_s[0]:.4f} ana={ana_s[0]:.4f};  "
              f"t={th[-1]:.3g}: s sim={sim_s[-1]:.4f} ana={ana_s[-1]:.4f}")
        res.append((f"well-bore drawdown vs Theis(r_w) t>={a.tmin}", nrmse <= 0.02, f"NRMSE={nrmse:.2%}"))

    multi = any(int(n) > 1 for n in pk["ngwfnodes"])
    for ok, msg in gwt_checks(a.ws, pname, multi, float("inf") if to_aquifer is None else to_aquifer):
        if to_aquifer is None and not ok:      # no MAW or GWF budget record: injection / cross-flow unknown
            ok, msg = "SKIP", (msg.split(" and up to")[0].split(" -> ")[0] + ": cannot tell whether water flows from "
                               "the well into the aquifer (add budget_filerecord to MAW, or save_flows + BUDGET in OC)")
        res.append(("GWT coupling of MAW", ok, msg))

    for name, ok, info in res:
        tag = ok if isinstance(ok, str) else ("PASS" if ok else "FAIL")
        print(f"[{tag}] {name} {info}")
    return 1 if any(not isinstance(ok, str) and not ok for _, ok, _ in res) else 0   # numpy bools too


if __name__ == "__main__":
    sys.exit(main())

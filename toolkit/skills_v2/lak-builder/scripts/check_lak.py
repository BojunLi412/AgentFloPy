"""Post-run checks for a MODFLOW 6 GWF model with a LAK package (and optional GWT LKT). Exit code 1 if any check FAILs.
[SKIP] = not checked (an output file is missing; the line says what to add), [INFO] = a fact or a convention
note, [WARN] = worth a look; none of them makes the exit code 1.

Usage:
  python check_lak.py WS [--gwf gwf] [--tol 1] [--expect steady|transient] [--time-units UNIT]
                         [--smin S --smax S] [--max-depth 50] [--allow-dry-lake]
                         [--gwt trans [--cmin C --cmax C]]

Reads the LAK / LKT file names and the connection table from the MF6 input files
(flopy load), so a copied template needs no extra arguments.

Checks:
  1. mfsim.lst Normal termination (prints the ERROR REPORT block if not);
     outlets (WEIR / MANNING) use seconds: LAK TIME_CONVERSION must be the seconds per TDIS time
     unit (DAYS -> 86400, P11); TDIS UNDEFINED: INFO if the factor fits a known unit, WARN if there
     is no conversion. Without outlets the unit is an INFO (a label only: MF6 converts nothing).
     --time-units UNIT: FAIL if TDIS is not UNIT (only when you state it).
     Checks 3-5 need the LAK budget_filerecord and stage_filerecord (SKIP without them).
  2. worst PERCENT DISCREPANCY <= --tol in the model-level VOLUME BUDGET tables AND in the
     LAK package tables ("LAK-1 BUDGET FOR ENTIRE MODEL"; needs OC printrecord BUDGET ALL).
     Steps whose total flow is ~0 (an empty lake) are skipped.
     The LAK table catches an unbalanced lake the model table can miss (details.md P9).
  3. lake water balance, per lake and saved step, from the lake budget file (lake view, + = into lake):
        dV/dt = P - E + runoff + inflow - withdrawal + ext-outflow + GWF (+ MVR, CONSTANT)
     (a) sum of all terms incl. STORAGE ~ 0 (<= 1e-3 * largest term)
     (b) independent: (V_n - V_{n-1})/dt_n from the VOLUME column vs the net of the other terms
         (steps >= 2; step 1 has no saved V_0) within 1 % of the largest term
     (c) the GWF model's LAK term (aquifer view) = - the lake file's GWF term, every step
     Prints a cumulative table (P, E, runoff, inflow, withdrawal, aquifer, dV) over the run.
  4. stage (stage file, every saved time): >= lake bottom (lowest connection bottom; VERTICAL:
     top of the connected cell, HORIZONTAL: belev or cell bottom), depth <= --max-depth
     (default 50 m: catches rainfall entered as a volume), within [--smin, --smax] if given,
     LAK packagedata strt >= lake bottom, and the lake is not dry (stage at its bottom, or -1e30
     in the stage file) at any saved time; the last two unless --allow-dry-lake
  5. leakage sign vs heads, every connection and step: with zb = connection bottom,
        dh = max(h, zb) - max(stage, zb)   (a perched connection uses zb for h)
     the lake-file GWF flow must have the sign of dh (+ = aquifer -> lake) where |dh| > 1e-4 m,
     and q/dh (the effective conductance) must be > 0. A connected cell that is dry is reported.
  6. --expect steady|transient: lake STORAGE term zero / nonzero
  7. --gwt NAME (LKT): GWT model MASS BUDGET and LKT table discrepancies <= --tol; lake mass
     balance d(M)/dt = sum of LKT mass terms with M = C (LKT .ucn) x V (LAK VOLUME), steps >= 2,
     within 1 % of the largest term; the LKT STORAGE MASS column equals C x V; the solute moves
     with the water on every connection (q_mass * q_water >= 0); C within [--cmin, --cmax] if given
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import flopy
import numpy as np

WATER_TERMS = ("RAINFALL", "EVAPORATION", "RUNOFF", "EXT-INFLOW", "WITHDRAWAL", "EXT-OUTFLOW",
               "GWF", "FROM-MVR", "TO-MVR", "CONSTANT")


def budget_tables(lst: str, header: str):
    """(|TOTAL IN| + |TOTAL OUT|, percent) of every table whose title starts with `header`."""
    out = []
    for blk in re.split(r"\n\s*(?=\S+ BUDGET FOR ENTIRE MODEL)", lst):
        if not blk.lstrip().startswith(header):
            continue
        tin = re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", blk)
        tout = re.findall(r"TOTAL OUT =\s*([-+0-9.Ee]+)", blk)
        pdc = re.findall(r"PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)", blk)
        if tin and tout and pdc:          # last number on each line = rates for the step
            out.append((abs(float(tin[-1])) + abs(float(tout[-1])), float(pdc[-1])))
    return out


def worst_pd(tabs):
    if not tabs:
        return None, 0, 0
    big = max(t for t, _ in tabs)
    live = [(t, p) for t, p in tabs if t > 1e-6 * max(big, 1e-30)]
    return (max(abs(p) for _, p in live) if live else 0.0), len(live), len(tabs) - len(live)


def rec(cbf, name, idx):
    names = [n.decode().strip() for n in cbf.get_unique_record_names()]
    if name not in names:
        return None
    return cbf.get_data(text=name)[idx]


def pkg_of(model, ptype):
    return [p for p in model.packagelist if p.package_type == ptype]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default="gwf")
    ap.add_argument("--gwt")
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--expect", choices=["steady", "transient"])
    ap.add_argument("--time-units", default=None, help="the unit you converted the inputs to (FAIL if TDIS differs)")
    ap.add_argument("--smin", type=float)
    ap.add_argument("--smax", type=float)
    ap.add_argument("--max-depth", type=float, default=50.0)
    ap.add_argument("--allow-dry-lake", action="store_true")
    ap.add_argument("--cmin", type=float)
    ap.add_argument("--cmax", type=float)
    a = ap.parse_args()
    res: list[tuple[str, bool, str]] = []

    # ---------------------------------------------------------------- 1. termination
    sim_lst = (a.ws / "mfsim.lst").read_text(errors="replace")
    if "Normal termination" not in sim_lst:
        lines = sim_lst.splitlines()
        s = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), max(len(lines) - 15, 0))
        print("[FAIL] normal termination\n" + "\n".join(lines[s:s + 15]))
        return 1
    res.append(("normal termination", True, ""))
    m = re.search(r"SIMULATION TIME UNIT IS (\w+)", sim_lst)
    tu = m.group(1).upper() if m else "UNDEFINED"
    if a.time_units:
        res.append((f"TDIS time_units == {a.time_units.upper()}", tu == a.time_units.upper(), f"TDIS says {tu}"))
    if "WARNING REPORT" in sim_lst:
        w = sim_lst[sim_lst.index("WARNING REPORT"):].splitlines()[1:6]
        print("  mfsim.lst WARNING REPORT: " + " ".join(l.strip() for l in w if l.strip())[:300])

    # ---------------------------------------------------------------- inputs
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(a.ws), load_only=["dis", "disv", "lak"], verbosity_level=0)
    gwf = sim.get_model(a.gwf)
    laks = pkg_of(gwf, "lak")
    if not laks:
        print("[FAIL] no LAK package in model", a.gwf)
        return 1
    lak = laks[0]
    lname = lak.package_name.upper()
    bud_name = lak.budget_filerecord.get_data()
    stg_name = lak.stage_filerecord.get_data()
    outlet_check(res, lak, tu)
    cd = lak.connectiondata.get_data()
    grid = gwf.modelgrid
    top = np.asarray(grid.top)
    botm = np.asarray(grid.botm)
    nlay = botm.shape[0]
    shape3 = botm.shape

    def cell_top(cid):
        k = cid[0]
        return float(top[cid[1:]]) if k == 0 else float(botm[(k - 1, *cid[1:])])

    conn = {}     # ifno 1-based -> [(zb, cellid, ctype, user node 1-based)] in iconn order
    lake_bot: dict[int, float] = {}
    for r in sorted(cd, key=lambda r: (int(r["ifno"]), int(r["iconn"]))):
        cid = tuple(int(v) for v in r["cellid"])
        ct = str(r["claktype"]).upper()
        if ct.startswith("VERTICAL") or ct.startswith("EMBEDDEDV"):
            zb = cell_top(cid)
        else:
            cb = float(botm[cid])
            zb = cb if abs(float(r["belev"]) - float(r["telev"])) < 1e-12 else float(r["belev"])
        node = int(np.ravel_multi_index(cid, shape3)) + 1 if len(cid) == 3 else int(grid.get_node([cid])[0]) + 1
        conn.setdefault(int(r["ifno"]) + 1, []).append((zb, cid, ct, node))
        lake_bot[int(r["ifno"]) + 1] = min(lake_bot.get(int(r["ifno"]) + 1, 1e30), zb)
    nlakes = len(lake_bot)

    # ---------------------------------------------------------------- 2. budgets
    lst = (a.ws / f"{a.gwf}.lst").read_text(errors="replace")
    w, n, skip = worst_pd(budget_tables(lst, "VOLUME BUDGET FOR ENTIRE MODEL"))
    res.append((f"GWF model budget |%diff| <= {a.tol}", "SKIP" if w is None else w <= a.tol,
                "no VOLUME BUDGET in .lst (add OC printrecord BUDGET ALL to check it)" if w is None else
                f"max={w:.3g}% over {n} steps ({skip} ~zero-flow steps skipped)"))
    w, n, skip = worst_pd(budget_tables(lst, f"{lname} BUDGET FOR ENTIRE MODEL"))
    res.append((f"{lname} package budget |%diff| <= {a.tol}", "SKIP" if w is None else w <= a.tol,
                f"no {lname} budget table in .lst (LAK print_flows/BUDGET and OC printrecord BUDGET ALL to check it)"
                if w is None else f"max={w:.3g}% over {n} steps ({skip} ~zero-flow steps skipped)"))
    strt = {int(r["ifno"]) + 1: float(r["strt"]) for r in lak.packagedata.get_data()}
    low = [f"lake {i}: strt {strt[i]:g} < bottom {lake_bot[i]:g}" for i in sorted(strt) if strt[i] < lake_bot[i] - 1e-9]
    if bud_name is None or stg_name is None or not all(readable(a.ws / f[0][0]) for f in (bud_name, stg_name)):
        res.append(("lake strt (an ELEVATION) >= lake bottom", not low or a.allow_dry_lake,
                    "; ".join(low) + "  (lake starts EMPTY: a depth entered as strt?)" if low else
                    ", ".join(f"lake {i}: strt {strt[i]:g}, bottom {lake_bot[i]:g}" for i in sorted(strt))))
        miss = " and ".join(x for x, v in (("budget_filerecord", bud_name), ("stage_filerecord", stg_name))
                            if v is None or not readable(a.ws / v[0][0]))
        res.append(("lake water balance, stage and leakage checks", "SKIP", f"LAK has no {miss}: add it to check "
                    "the lake balance, stage bounds, dry lake and leakage sign"))
        return finish(res)
    lbud = flopy.utils.CellBudgetFile(str(a.ws / bud_name[0][0]), precision="double")
    stg = flopy.utils.HeadFile(str(a.ws / stg_name[0][0]), text="STAGE")

    # ---------------------------------------------------------------- 3. lake water balance
    times = np.array(lbud.get_times())
    kk = lbud.get_kstpkper()
    ntim = len(times)
    names = [x.decode().strip() for x in lbud.get_unique_record_names()]
    terms = {t: np.zeros((ntim, nlakes)) for t in WATER_TERMS + ("STORAGE",)}
    vol = np.zeros((ntim, nlakes))
    for t in terms:
        if t not in names:
            continue
        for it, d in enumerate(lbud.get_data(text=t)):
            np.add.at(terms[t][it], np.asarray(d["node"]) - 1, d["q"])
            if t == "STORAGE" and "VOLUME" in d.dtype.names:
                vol[it, np.asarray(d["node"]) - 1] = d["VOLUME"]
    net = sum(terms[t] for t in WATER_TERMS)
    scale = np.maximum(np.max(np.abs(np.stack([terms[t] for t in terms])), axis=0), 1e-12)   # (ntim, nlakes)
    resid = np.abs(net + terms["STORAGE"]) / scale
    res.append(("lake budget file: sum of terms incl. STORAGE ~ 0", resid.max() <= 1e-3,
                f"max |sum|/max|term| = {resid.max():.2e}"))
    if ntim > 1:
        dt = np.diff(times)
        dvdt = np.diff(vol, axis=0) / dt[:, None]
        err = np.abs(dvdt - net[1:]) / scale[1:]
        j = np.unravel_index(np.argmax(err), err.shape)
        res.append(("lake water balance dV/dt (VOLUME column) = net inflow, steps >= 2", err.max() <= 0.01,
                    f"max err {err.max():.2%} of largest term (step {j[0] + 2}, lake {j[1] + 1}: "
                    f"dV/dt={dvdt[j]:.4g}, net={net[1:][j]:.4g} m3/d)"))
        # cumulative table over steps >= 2 (V_0 is not saved)
        for il in range(nlakes):
            cum = {t: float(np.sum(terms[t][1:, il] * dt)) for t in WATER_TERMS}
            dv = float(vol[-1, il] - vol[0, il])
            parts = "  ".join(f"{t.lower()}={v:.4g}" for t, v in cum.items() if abs(v) > 0)
            print(f"  lake {il + 1} cumulative t={times[0]:g}..{times[-1]:g} (m3): {parts}  "
                  f"sum={sum(cum.values()):.6g}  dV={dv:.6g}")
    else:
        print("  single saved step: dV/dt check skipped (steady state or save BUDGET ALL)")
    gpath = a.ws / f"{a.gwf}.cbc"
    gcbc = flopy.utils.CellBudgetFile(str(gpath)) if gpath.exists() and gpath.stat().st_size > 0 else None
    gnames = [x.decode().strip() for x in gcbc.get_unique_record_names()] if gcbc is not None else []
    if "LAK" in gnames:
        gl = np.array([float(np.sum(d["q"])) for d in gcbc.get_data(text="LAK")])
        lg = terms["GWF"].sum(axis=1)
        m_ = min(len(gl), len(lg))
        d_ = np.abs(gl[:m_] + lg[:m_]) / np.maximum(np.abs(lg[:m_]), 1e-9)
        res.append(("GWF cbc LAK term = - lake-file GWF term", bool(np.all((d_ < 1e-6) | (np.abs(lg[:m_]) < 1e-9))),
                    f"last step: aquifer view {gl[m_ - 1]:+.4g}, lake view {lg[m_ - 1]:+.4g} m3/d "
                    f"(+ in the lake view = aquifer -> lake)"))
    else:
        res.append(("GWF cbc LAK term = - lake-file GWF term", "SKIP", f"no LAK record in {gpath.name} (save_flows "
                    "on the model + OC BUDGET)"))

    # ---------------------------------------------------------------- 4. stage bounds
    st_all = stg.get_alldata().reshape(len(stg.get_times()), -1)[:, :nlakes]
    bot = np.array([lake_bot[i + 1] for i in range(nlakes)])
    # A DRY lake is written to the stage file as -1e30 (lak.obs "stage" gives the bottom instead).
    dry_mark = st_all <= -1e29
    st_eff = np.where(dry_mark, bot[None, :], st_all)
    below = float(np.max(bot - st_eff))
    wet = st_all[~dry_mark]
    res.append(("stage >= lake bottom (all times)", below <= 1e-6,
                (f"wet stage [{wet.min():.4f}, {wet.max():.4f}] m" if wet.size else "no wet stage")
                + f", bottom(s) {np.round(bot, 4).tolist()}, {int(dry_mark.sum())} dry (-1e30) stage records"))
    depth = float(np.max(st_eff - bot))
    res.append((f"lake depth <= {a.max_depth} m", depth <= a.max_depth,
                f"max depth {depth:.4g} m" + ("  (rainfall/evaporation are m/d RATES, not m3/d?)" if depth > a.max_depth else "")))
    if a.smin is not None or a.smax is not None:
        lo = -1e30 if a.smin is None else a.smin
        hi = 1e30 if a.smax is None else a.smax
        res.append((f"stage within [{a.smin}, {a.smax}]", st_eff.min() >= lo - 1e-6 and st_eff.max() <= hi + 1e-6,
                    f"[{st_eff.min():.4f}, {st_eff.max():.4f}] (dry lake counted at its bottom)"))
    ndry = int(np.sum(np.any(dry_mark | (st_eff <= bot[None, :] + 1e-9), axis=0)))
    res.append(("lake strt (an ELEVATION) >= lake bottom", not low or a.allow_dry_lake,
                "; ".join(low) + "  (lake starts EMPTY: a depth entered as strt?)" if low else
                ", ".join(f"lake {i}: strt {strt[i]:g}, bottom {lake_bot[i]:g}" for i in sorted(strt))))
    res.append(("lake never dry", ndry == 0 or a.allow_dry_lake,
                f"{ndry} of {nlakes} lakes at their bottom with zero volume at some time"
                + ("  (strt a depth instead of an elevation? evaporation too large?)" if ndry else "")))

    # ---------------------------------------------------------------- 5. leakage sign vs heads
    hpath = a.ws / f"{a.gwf}.hds"
    hobj = flopy.utils.HeadFile(str(hpath)) if hpath.exists() and hpath.stat().st_size > 0 else None
    htimes = np.array(hobj.get_times()) if hobj is not None else np.array([])
    nbad, nchk, ndry_c, moved, ceff = 0, 0, 0, 0, []
    worst = ""
    gwf_recs = lbud.get_data(text="GWF")
    for it, d in enumerate(gwf_recs):
        ih = int(np.argmin(np.abs(htimes - times[it])))
        if abs(htimes[ih] - times[it]) > 1e-6 * max(1.0, times[it]):
            continue
        h = hobj.get_data(totim=htimes[ih]).ravel()
        seen: dict[int, int] = {}
        for lk, node, q in zip(d["node"], d["node2"], d["q"]):
            lk = int(lk)
            ic = seen.get(lk, 0)
            seen[lk] = ic + 1
            zb, cid, ct, node0 = conn[lk][ic]           # records follow the iconn order of each lake
            if int(node) != node0:
                moved += 1                               # MF6 moved a VERTICAL connection below a dry cell
            hh = float(h[int(node) - 1])
            if abs(hh) >= 1e29:
                ndry_c += 1
                continue
            s_ = float(st_eff[min(it, len(st_eff) - 1), lk - 1])
            dh = max(hh, zb) - max(s_, zb)
            if abs(dh) <= 1e-4:
                continue
            nchk += 1
            if q * dh < 0 or (abs(q) > 0 and q / dh <= 0):
                nbad += 1
                if not worst:
                    worst = f" first: t={times[it]:g} lake {lk} cell {cid} {ct} h={hh:.4f} stage={s_:.4f} q={q:.4g}"
            elif abs(q) > 0:
                ceff.append(q / dh)
    info = f"{nchk} connection-steps checked, {nbad} wrong sign" + worst
    if ceff:
        info += f"; effective C=q/dh in [{min(ceff):.4g}, {max(ceff):.4g}] m2/d"
    q_last = gwf_recs[-1]["q"]
    info += f"; last step: {int(np.sum(q_last > 0))} gaining, {int(np.sum(q_last < 0))} losing connections"
    if hobj is None:
        res.append(("leakage sign follows heads (+ = aquifer -> lake)", "SKIP", f"no {hpath.name} (OC head_filerecord)"))
    else:
        res.append(("leakage sign follows heads (+ = aquifer -> lake)", nbad == 0, info))
    if ndry_c:
        print(f"  {ndry_c} connection-steps to a dry/inactive cell (HDRY/HNOFLO) were skipped")
    if moved:
        print(f"  {moved} connection-steps were reported on a cell BELOW the input cell (connected cell went dry)")

    # ---------------------------------------------------------------- 6. regime
    if a.expect:
        smax_ = float(np.max(np.abs(terms["STORAGE"])))
        ok = smax_ > 0 if a.expect == "transient" else smax_ == 0
        res.append((f"lake regime {a.expect}", ok, f"max |lake STORAGE| = {smax_:.4g} m3/d"))

    # ---------------------------------------------------------------- 7. LKT
    if a.gwt:
        tsim = flopy.mf6.MFSimulation.load(sim_ws=str(a.ws), load_only=["dis", "disv", "lkt"], verbosity_level=0)
        gwt = tsim.get_model(a.gwt)
        lkts = pkg_of(gwt, "lkt")
        if not lkts:
            res.append(("LKT present", False, f"no LKT package in {a.gwt}"))
        else:
            lkt = lkts[0]
            tname = lkt.package_name.upper()
            fpn = lkt.flow_package_name.get_data()
            res.append(("LKT flow_package_name = LAK pname", fpn is not None and fpn.upper() == lname,
                        f"flow_package_name={fpn}, LAK pname={lname}"))
            tl = (a.ws / f"{a.gwt}.lst").read_text(errors="replace")
            w, n, skip = worst_pd(budget_tables(tl, "MASS BUDGET FOR ENTIRE MODEL"))
            res.append((f"GWT model budget |%diff| <= {a.tol}", "SKIP" if w is None else w <= a.tol,
                        "no MASS BUDGET in .lst (OC printrecord BUDGET)" if w is None else f"max={w:.3g}% over {n} steps"))
            w, n, skip = worst_pd(budget_tables(tl, f"{tname} BUDGET FOR ENTIRE MODEL"))
            res.append((f"{tname} package budget |%diff| <= {a.tol}", "SKIP" if w is None else w <= a.tol,
                        f"no {tname} table in .lst (LKT print_flows + OC printrecord BUDGET)" if w is None else
                        f"max={w:.3g}% over {n} steps ({skip} ~zero-flow steps skipped)"))
            cfile = lkt.concentration_filerecord.get_data()
            bfile = lkt.budget_filerecord.get_data()
            empty = [f[0][0] for f in (cfile, bfile) if f is not None and not readable(a.ws / f[0][0])]
            if empty:
                res.append(("LKT concentration + budget files", "SKIP", f"{', '.join(empty)} empty or missing (nothing "
                            "saved: OC SAVE BUDGET / the LKT records): lake mass balance not checked"))
            elif cfile is None or bfile is None:
                res.append(("LKT concentration + budget files", "WARN",
                            "no concentration_filerecord / budget_filerecord on LKT: the lake C is NOT in the GWT .ucn "
                            "(the cell under the lake read 0.40 vs lake 84.9, P12) and the lake mass balance is not "
                            "checked; read lake C from these files or an LKT OBS"))
            else:
                cobj = flopy.utils.HeadFile(str(a.ws / cfile[0][0]), text="CONCENTRATION")
                call = cobj.get_alldata().reshape(len(cobj.get_times()), -1)[:, :nlakes]
                tb = flopy.utils.CellBudgetFile(str(a.ws / bfile[0][0]), precision="double")
                tn = [x.decode().strip() for x in tb.get_unique_record_names()]
                ttimes = np.array(tb.get_times())
                mt = {t: np.zeros((len(ttimes), nlakes)) for t in tn}
                mass = np.zeros((len(ttimes), nlakes))
                for t in tn:
                    for it, d in enumerate(tb.get_data(text=t)):
                        np.add.at(mt[t][it], np.asarray(d["node"]) - 1, d["q"])
                        if t == "STORAGE" and "MASS" in d.dtype.names:
                            mass[it, np.asarray(d["node"]) - 1] = d["MASS"]
                mnet = sum(v for t, v in mt.items() if t != "STORAGE")
                msc = np.maximum(np.max(np.abs(np.stack(list(mt.values()))), axis=0), 1e-12)
                nn = min(len(call), len(vol), len(mass))
                cv = call[:nn] * vol[:nn]
                d_m = float(np.max(np.abs(cv - mass[:nn]) / np.maximum(np.abs(mass[:nn]), 1e-9)))
                res.append(("LKT STORAGE MASS = C x V", d_m <= 1e-4, f"max rel diff {d_m:.2e}"))
                if nn > 1:
                    dmdt = np.diff(cv, axis=0) / np.diff(ttimes[:nn])[:, None]
                    e = np.abs(dmdt - mnet[1:nn]) / msc[1:nn]
                    res.append(("lake mass balance d(CV)/dt = net mass inflow, steps >= 2", e.max() <= 0.01,
                                f"max err {e.max():.2%} of largest mass term"))
                # solute moves with water on each connection. A flux against the water implies a negative
                # concentration of the water carried (mass flux / water flux): with XT3D on (the MF6 default; v2.7
                # templates) the aquifer C undershoots 0 slightly next to a lake (128 connection-steps in the lkt
                # template); only an implied C below -1 % of the largest lake C counts
                bad = 0
                cref = max(float(np.max(np.abs(call))) if np.size(call) else 0.0, 1e-30)
                for it, d in enumerate(tb.get_data(text="GWF")):
                    if it >= len(gwf_recs):
                        break
                    wq = {(int(l), int(n_)): q for l, n_, q in zip(gwf_recs[it]["node"], gwf_recs[it]["node2"], gwf_recs[it]["q"])}
                    for l, n_, q in zip(d["node"], d["node2"], d["q"]):
                        w = wq.get((int(l), int(n_)), 0.0)
                        if q * w < -1e-12 and abs(q / w) > 0.01 * cref:
                            bad += 1
                res.append(("LKT mass flux has the sign of the LAK water flux", bad == 0, f"{bad} connection-steps against the water"))
                ok = bool(np.all(call >= -1e-9))
                txt = f"lake C [{call.min():.4g}, {call.max():.4g}]"
                if a.cmin is not None:
                    ok = ok and call.min() >= a.cmin - 1e-6
                if a.cmax is not None:
                    ok = ok and call.max() <= a.cmax + 1e-6
                res.append((f"lake concentration within [{a.cmin}, {a.cmax}] and >= 0", ok, txt))

    return finish(res)


def readable(p: Path) -> bool:
    return p.exists() and p.stat().st_size > 0


def finish(res) -> int:
    """One line per check (ok: True PASS, False FAIL, or the tag "SKIP" / "INFO" / "WARN"); exit 1 only on FAIL."""
    for name, ok, info in res:
        tag = ok if isinstance(ok, str) else ("PASS" if ok else "FAIL")
        print(f"[{tag}] {name} {info}")
    return 1 if any(not isinstance(ok, str) and not ok for _, ok, _ in res) else 0   # numpy bools too


SEC = {"SECONDS": 1.0, "MINUTES": 60.0, "HOURS": 3600.0, "DAYS": 86400.0, "YEARS": 31557600.0}


def outlet_check(res, lak, tu: str) -> None:
    """WEIR / MANNING outlets are evaluated in seconds: TIME_CONVERSION = seconds per TDIS unit (P11). SPECIFIED
    outlets and lakes without outlets do not use it (the TDIS unit is then an INFO)."""
    try:
        outs = lak.outlets.get_data()
    except Exception:          # noqa: BLE001
        outs = None
    types = sorted({str(r["couttype"]).upper() for r in outs}) if outs is not None and len(outs) else []
    uses = [t for t in types if t in ("WEIR", "MANNING")]
    tc = lak.time_conversion.get_data()
    conv = float(tc) if tc is not None else 1.0
    info = f"TDIS={tu}, TIME_CONVERSION={tc}"
    if not uses:
        res.append(("LAK outlet time conversion", "INFO", info + (f"; outlets {types} use no conversion" if types else
                    "; no outlets: the time unit is a label only (MF6 converts nothing)")))
        return
    want = SEC.get(tu)
    if want is not None:
        res.append(("LAK outlet time conversion matches TDIS (WEIR/MANNING in seconds, P11)",
                    abs(conv - want) <= 1e-6 * want, info + f" -> factor {conv:g}, needs {want:g}"))
        return
    known = [u for u, v in SEC.items() if abs(conv - v) <= 1e-6 * v]
    if known and known[0] != "SECONDS":
        res.append(("LAK outlet time conversion matches TDIS (WEIR/MANNING in seconds, P11)", "INFO",
                    info + f": TDIS has no time unit; the factor fits {known[0]} (state TIME_UNITS in TDIS)"))
    else:
        res.append(("LAK outlet time conversion matches TDIS (WEIR/MANNING in seconds, P11)", "WARN",
                    info + f": TDIS has no time unit and the {'/'.join(uses)} outlets run in SECONDS; if the model's "
                    "times are days set TIME_CONVERSION 86400 (P11)"))


if __name__ == "__main__":
    sys.exit(main())

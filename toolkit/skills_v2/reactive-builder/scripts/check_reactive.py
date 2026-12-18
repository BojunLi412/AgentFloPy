"""Post-run checks for GWT reactive transport: MST sorption (linear, Freundlich, Langmuir), zero- and
first-order decay in both phases, decay chains of several GWT models coupled through SRC.
Exit code 1 if any check fails.

Usage:
  python check_reactive.py WS [--gwt NAME] [--gwf NAME] [--tol 1] [--mass-tol 1]
         [--sorption TYPE] [--rhob RHOB] [--kd KD] [--sp2 SP2] [--porosity N]
         [--lam LAM [LAMS]] [--halflife T [TS]] [--zero G [GS]]
         [--column X C0] [--steady C0] [--front C0] [--batch] [--chain PARENT [--yield Y]] [--nrmse 0.02]

Default checks (each GWT model, or only --gwt). Tags: [PASS] [FAIL] [WARN] [INFO] [SKIP]; exit code 1 only on FAIL.
  1. mfsim.lst Normal termination
  2. GWT budget |percent discrepancy| <= --tol: printed steps (steps with ~0 flow skipped, also against the run's
     mean rate when only the last step is printed) and the cumulative column; SKIP without a budget table
  3. total mass balance: (aqueous + sorbed) at the end - at t = 0 = cumulative net external inflow + decay (.lst),
     CNC cells left out; when every CNC list is switched off before the end (empty PERIOD block), over the window
     after the last CNC period with every cell counted. SKIP when the outputs are missing
  4. decayed mass <= mass available (initial aqueous + sorbed + external inflow); MF6 does not decay cells with
     C < 0, so undershoots let the decay remove more than exists (details.md P10)
  5. C >= -0.001 x max|C|: FAIL with ADV CENTRAL (grid-Pe oscillation, P10); with TVD / UPSTREAM an undershoot
     up to 1 % is INFO (MF6 TVD is not strictly positive), above 1 % WARN
  6. MST options: FIRST_ORDER_DECAY and ZERO_ORDER_DECAY together (MF6 applies zero-order only, P7);
     a DECAY array without either keyword (ignored, P8); INFO: sorbed phase inert (decay_sorbed 0 with
     decay > 0, P5, a modelling choice); WARN: Freundlich exponent sp2 outside (0, 1)
  7. nonlinear isotherm: Courant v dt / dx <= 1 (a larger step smears the self-sharpening front, P15): WARN
     from 1 to 4, FAIL above 4
  8. SRC: mass applied (.lst) = input rate x time (rates set through the API are not in the input, P13); an empty
     PERIOD block switches the source off (flopy drops it on load; read from the file)
  9. decay chain (this model has SRC and another GWT model decays; every decaying model is a candidate parent and
     the one that matches is reported): SRC rate of every step proportional to the parent's DECAY-AQUEOUS +
     DECAY-SORBED of the SAME step; FAIL if it follows the previous step (lag, P11). A parent that decays
     exponentially (batch) cannot tell a lag from a yield (1 + k dt): WARN; with --yield Y the ratio must equal Y,
     and a lag (P11) or the aqueous decay only (P12) FAIL. SKIP with fewer than 3 printed steps; INFO when SRC is
     constant over periods of several steps (a period-averaged / steady source: nothing to compare)
Options (only when they describe what you meant):
  --sorption/--rhob/--kd/--sp2/--porosity  intended MST input (FAIL if > 1 % off; Kd in m3/kg with rho_b kg/m3, P1-P4)
  --lam LAM [LAMS]   intended first-order rates (1/d); --halflife T [TS] the same from half-lives (ln 2 / T, P6)
  --zero G [GS]      intended zero-order rates: G in M/L3/T of water, GS in M/M/T of solid (P9)
  --column X C0      1D column (flow along row 0, WEL/CHD + SSM flux inlet at x = 0, step C0 from t = 0):
                     breakthrough at x = X vs the Laplace solution with R and k = lam theta + lams rho_b Kd
                     (linear sorption, first-order decay): NRMSE / C0 <= --nrmse
  --steady C0        the same column: last saved profile (x <= 0.8 L) vs the steady flux-inlet profile
  --front C0         Freundlich column: last profile vs the traveling wave (NRMSE <= 3 %), front width
                     x(0.1 C0) - x(0.9 C0) within 15 % and front speed within 2 % of u = q C0 / (theta C0 + rho_b S(C0))
  --batch            closed cells (no flow): C(t) of every cell vs the batch ODE (isotherm, zero/first-order decay
                     in both phases, SRC per period): NRMSE / max C <= --nrmse
  --yield Y          mass of daughter formed per mass of parent decayed (check 9 and --chain; default 1 for --chain)
  --chain PARENT     this model is the daughter of PARENT (batch, linear sorption, first-order decay): C(t) vs the
                     Bateman solution with --yield Y (default 1), NRMSE / max <= --nrmse
"""

from __future__ import annotations

import argparse
import math
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent))
import tools_reactive as T  # noqa: E402

R = T.R


def percent_discrepancies(lst: Path, t_total: float | None = None) -> list[float]:
    """|% discrepancy| of the model mass budget per printed step (rate column) and of the cumulative column of the
    last printed table, skipping steps with ~0 rates (round-off): rates < 1e-6 of the largest printed rate, or
    < 1e-6 of the run's mean rate (cumulative TOTAL IN / t_total; with PRINT BUDGET LAST only one step is printed,
    so the largest printed rate is no reference: bench MTR03 printed -130.94 % on 8.9e-9 g/d after 40 yr with
    82 462 g in, cumulative -0.00 %)."""
    txt = lst.read_text(errors="replace")
    out = []
    for m in re.finditer(r"MASS BUDGET FOR ENTIRE MODEL AT END OF TIME STEP.*?TOTAL IN =\s*([-+0-9.Ee]+)\s+TOTAL IN =\s*"
                         r"([-+0-9.Ee]+).*?PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)\s+PERCENT DISCREPANCY =\s*"
                         r"([-+0-9.Ee]+)", txt, re.S):
        out.append((abs(float(m.group(1))), abs(float(m.group(2))), abs(float(m.group(3))), abs(float(m.group(4)))))
    if not out:
        return []
    big = max(t for _, t, _, _ in out)
    mean = out[-1][0] / t_total if t_total else 0.0
    # a decayed-out batch has rates ~1e-17 whose % discrepancy is round-off (-200 % at 3.5e-17 g/d). v2.6.3: every
    # step judged against max(its rate, 1e-3 x the run's peak or mean rate) (mf6_read.judged_pct): a tail at 1e-5 of
    # the peak printed 67-71 % with a closed cumulative budget
    ref = max(big, mean)
    live = [p * t / max(t, 1e-3 * ref) for _, t, _, p in out if t > 0 and p / 100.0 * t > 1e-9]
    return live + [out[-1][2]]


def uniform(a, what, notes):
    a = np.asarray(a, float)
    v = float(a.ravel()[0])
    if not np.allclose(a, v, rtol=1e-6, atol=1e-15):
        notes.append(f"{what} is not uniform: using the first cell value {v:g}")
    return v


def last_net(lst: Path) -> dict:
    """{(term, pkg): net cumulative IN - OUT} of the last model budget table."""
    tabs = R._lst_mass_tables(lst)
    t = tabs.get("ENTIRE MODEL")
    if not t:
        raise KeyError(f"no MASS BUDGET FOR ENTIRE MODEL in {lst}: set OC printrecord BUDGET")
    net = {}
    for term, pkg, part, cum, _ in t[-1][2]:
        net[(term, pkg)] = net.get((term, pkg), 0.0) + (cum if part == "IN" else -cum)
    return net


def net_of(rows) -> dict:
    """{(term, pkg): net cumulative IN - OUT} of one budget table's rows."""
    net = {}
    for term, pkg, part, cum, _ in rows:
        net[(term, pkg)] = net.get((term, pkg), 0.0) + (cum if part == "IN" else -cum)
    return net


def adv_scheme(ws: Path, model: str) -> str:
    """ADV SCHEME of a GWT model (UPSTREAM when not given), read from its name file."""
    nam = (ws / "mfsim.nam").read_text(errors="replace")
    for line in nam.splitlines():
        t = line.split()
        if len(t) >= 3 and t[0].upper() == "GWT6" and t[2].strip("'\"").upper() == model.upper():
            mn = (ws / t[1].strip("'\"")).read_text(errors="replace")
            for l2 in mn.splitlines():
                u = l2.split()
                if len(u) >= 2 and u[0].upper() == "ADV6":
                    m = re.search(r"^\s*SCHEME\s+(\w+)", (ws / u[1].strip("'\"")).read_text(errors="replace"),
                                  re.I | re.M)
                    return m.group(1).upper() if m else "UPSTREAM"
            return "NONE"
    return "UPSTREAM"


def step_lengths(sim):
    """Every time-step length of the TDIS."""
    out = []
    for perlen, nstp, mult in sim.tdis.perioddata.get_data():
        nstp, mult = int(nstp), float(mult)
        d1 = perlen / nstp if mult == 1 else perlen * (mult - 1) / (mult ** nstp - 1)
        out += [d1 * mult ** k for k in range(nstp)]
    return np.array(out)


def src_rates(gm, nper, shape, ws):
    """Per period, per cell SRC rate (x auxmult) of every SRC package (list input persists; an empty PERIOD block
    switches the source off: bench HTR02 wrote {0: leak, 1: []} and MF6 applied 12 000 g, not 90 000)."""
    out = np.zeros((nper, int(np.prod(shape))))
    for pk in gm.packagelist:
        if pk.package_type.lower() != "src":
            continue
        mult = R._ist_opt(pk, "auxmultname")
        for k, cur in enumerate(T.period_lists(ws, pk, nper)):
            if cur is None:
                continue
            for row in cur:
                cid = tuple(int(c) for c in row["cellid"])
                r = float(row["smassrate"]) * (float(row[mult]) if mult and mult in row.dtype.names else 1.0)
                out[k, np.ravel_multi_index(cid, shape)] += r
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwt", default=None)
    ap.add_argument("--gwf", default=None)
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--mass-tol", type=float, default=1.0)
    ap.add_argument("--sorption")
    ap.add_argument("--rhob", type=float)
    ap.add_argument("--kd", type=float)
    ap.add_argument("--sp2", type=float)
    ap.add_argument("--porosity", type=float)
    ap.add_argument("--lam", nargs="+", type=float, metavar="LAM [LAMS]")
    ap.add_argument("--halflife", nargs="+", type=float, metavar="T [TS]")
    ap.add_argument("--zero", nargs="+", type=float, metavar="G [GS]")
    ap.add_argument("--column", nargs=2, type=float, metavar=("X", "C0"))
    ap.add_argument("--steady", type=float, metavar="C0")
    ap.add_argument("--front", type=float, metavar="C0")
    ap.add_argument("--batch", action="store_true")
    ap.add_argument("--chain", metavar="PARENT")
    ap.add_argument("--yield", dest="yld", type=float, default=None)
    ap.add_argument("--nrmse", type=float, default=0.02)
    a = ap.parse_args()
    a.yld_given = a.yld is not None
    a.yld = 1.0 if a.yld is None else a.yld
    ws = a.ws
    res: list[tuple[str, str, str]] = []
    notes: list[str] = []

    def add(ok, name, info=""):
        res.append(("PASS" if ok else "FAIL", name, info))

    def warn(name, info=""):
        res.append(("WARN", name, info))

    def info(name, text=""):
        res.append(("INFO", name, text))

    def skip(name, text=""):
        res.append(("SKIP", name, text))

    sim_lst = (ws / "mfsim.lst").read_text(errors="replace") if (ws / "mfsim.lst").exists() else ""
    if "Normal termination" not in sim_lst:
        lines = sim_lst.splitlines()
        start = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), max(len(lines) - 12, 0))
        print("[FAIL] normal termination\n" + "\n".join(lines[start:start + 12]))
        return 1
    add(True, "normal termination")

    import flopy
    sim = R._ist_load_sim(ws)
    gwts = [m for m in sim.model_names if sim.get_model(m).model_type.lower().startswith("gwt")]
    models = [a.gwt] if a.gwt else gwts
    dts = step_lengths(sim)
    for name in models:
        tag = f"[{name}] " if len(models) > 1 or len(gwts) > 1 else ""
        p = T.mst_props(ws, name)
        gm = sim.get_model(name)
        gwf = a.gwf or p["gwf"]
        lst = ws / f"{p['gwt']}.lst"
        shp = p["shape"]
        sorp = (p["sorption"] or "").lower() or None

        # ------------------------------------------------------------ 2. budget
        perlens = [float(r[0]) for r in sim.tdis.perioddata.get_data()]
        nper = len(perlens)
        pdl = percent_discrepancies(lst, sum(perlens))
        if pdl:
            add(max(pdl) <= a.tol, f"{tag}GWT budget |%diff| <= {a.tol}",
                f"max={max(pdl):.3g}% (printed steps with ~0 flow skipped; cumulative {pdl[-1]:.3g}%)")
        else:
            skip(f"{tag}GWT budget |%diff| <= {a.tol}", f"no MASS BUDGET table in {lst.name}: set OC printrecord BUDGET")

        # ------------------------------------------------------------ 3-5. mass balance, decay, C >= 0
        ucn = R._oc_file(ws, p["gwt"], "CONCENTRATION") or ws / f"{p['gwt']}.ucn"
        hf = flopy.utils.HeadFile(str(ucn), text="CONCENTRATION")
        times = np.array(hf.get_times())
        call = hf.get_alldata()
        act = call[np.abs(call) < T.DRY]
        try:
            tables = R._lst_mass_tables(lst).get("ENTIRE MODEL")
            if not tables:
                raise KeyError(f"no MASS BUDGET FOR ENTIRE MODEL in {lst.name}: set OC printrecord BUDGET")
            # CNC cells: their content is set outside the budget. If every CNC list is off before the end (an empty
            # PERIOD block, e.g. a source removed after 20 years: bench MTR07 +1.17 % with the CNC cells left out of
            # the whole run), balance the window after the last CNC period with every cell counted.
            cncs = [pk for pk in gm.packagelist if pk.package_type.lower() == "cnc"]
            on = [any(x is not None and len(x) for x in col)
                  for col in zip(*[T.period_lists(ws, pk, nper) for pk in cncs])] if cncs else [False] * nper
            last_cnc = max((k for k, v in enumerate(on) if v), default=None)
            window = last_cnc is not None and last_cnc < nper - 1
            rows1 = tables[-1][2]
            if window:
                nstp_a = int(sim.tdis.perioddata.get_data()[last_cnc][1])
                ta = float(sum(perlens[:last_cnc + 1]))
                rows0 = next((r for k, kp, r in tables if kp == last_cnc + 1 and k == nstp_a), None)
                if rows0 is None:
                    raise KeyError(f"CNC ends with period {last_cnc + 1} but its last step has no printed budget "
                                   "(OC printrecord BUDGET ALL or LAST)")
                if not np.any(np.isclose(times, ta, rtol=1e-9, atol=1e-9)):
                    raise KeyError(f"CNC ends at t = {ta:g} but no concentration is saved then (OC saverecord ALL)")
                m0 = T.species_mass(ws, model=name, time=ta)
                m1 = T.species_mass(ws, model=name)
                what = f" over t = {ta:g}..{times[-1]:g} (after the last CNC period {last_cnc + 1}, every cell)"
            else:
                rows0 = []
                m1 = T.species_mass(ws, model=name, exclude_cnc=True)
                m0 = T.species_mass(ws, model=name, initial=True, exclude_cnc=True)
                what = ""
            n1, n0 = net_of(rows1), net_of(rows0)
            net = {k: n1.get(k, 0.0) - n0.get(k, 0.0) for k in set(n1) | set(n0)}
            ext = sum(v for (term, pkg), v in net.items() if not term.startswith(("STORAGE", "DECAY")))
            cin = lambda rows: sum(cum for term, pkg, part, cum, _ in rows               # noqa: E731
                                   if part == "IN" and not term.startswith(("STORAGE", "DECAY")))
            ext_in = cin(rows1) - cin(rows0)
            dec = sum(v for (term, pkg), v in net.items() if term.startswith("DECAY"))
            dm = m1["total"] - m0["total"]
            scale = max(abs(ext_in), m0["total"], m1["total"], abs(dec), 1e-30)
            err = 100.0 * (dm - (ext + dec)) / scale
            add(abs(err) <= a.mass_tol, f"{tag}total mass balance (aqueous + sorbed) within {a.mass_tol}%",
                f"dM={dm:.5g} vs net in {ext:.5g} + decay {dec:.5g} ({err:+.3f}%){what}; sorbed share at the end "
                f"{m1['mobile_sorbed'] / m1['total'] if m1['total'] > 0 else float('nan'):.3f}")
            if dec < 0:
                avail = m0["total"] + ext_in
                add(-dec <= avail * (1 + 1e-4) + 1e-12, f"{tag}decayed mass <= mass available (initial + inflow)",
                    f"decayed {-dec:.5g} vs available {avail:.5g}{what}" +
                    ("" if -dec <= avail * (1 + 1e-4) + 1e-12 else " (undershoots C < 0 are not decayed, P10)"))
        except (KeyError, FileNotFoundError, ValueError, OSError) as e:
            skip(f"{tag}total mass balance", f"not checked: {e}")
        # undershoot: CENTRAL at a high grid Peclet number oscillates (P10: -142 vs max 114 in the selftest control).
        # MF6's TVD is not strictly positive, and XT3D dispersion makes small negatives too: bench HTR05 / MTR05
        # (TVD, correct answers) reached -0.13 % / -0.19 % of max|C|. Only CENTRAL fails; TVD / UPSTREAM above 1 %
        # is a WARN, below it an INFO. The real damage of P10 (decay of mass that never existed) FAILs above.
        cmax = float(np.max(np.abs(act))) if act.size else 0.0
        und = -float(act.min()) / max(cmax, 1e-30) if act.size else 0.0
        scheme = adv_scheme(ws, p["gwt"])
        cname = f"{tag}C >= -0.001 x max|C|"
        cinfo = f"min {act.min():.4g}, max {act.max():.4g} ({und:.2%} undershoot), ADV {scheme}"
        if und <= 1e-3:
            add(True, cname, cinfo)
        elif scheme == "CENTRAL":
            add(False, cname, cinfo + " (CENTRAL / high grid Pe oscillation; negative C is not decayed, P10)")
        elif und > 1e-2:
            warn(cname, cinfo + f": {scheme} undershoot above 1 % (XT3D dispersion with strong anisotropy, or a sharp "
                 "front on a coarse grid?); negative C is not decayed (P10)")
        else:
            info(cname, cinfo + f": small {scheme} undershoot (MF6 TVD is not strictly positive), harmless")

        # ------------------------------------------------------------ 6. options
        lam_any = bool(np.any(p["lam"] != 0) or np.any(p["lams"] != 0))
        if p["decay1"] and p["decay0"]:
            add(False, f"{tag}one decay order only", "FIRST_ORDER_DECAY and ZERO_ORDER_DECAY both set: MF6 applies "
                "ZERO-order (rates read as M/L3/T), P7")
        elif lam_any and not (p["decay1"] or p["decay0"]):
            add(False, f"{tag}decay rates are used", "DECAY/DECAY_SORBED given but no FIRST_ORDER_DECAY or "
                "ZERO_ORDER_DECAY keyword: MF6 ignores them (P8)")
        if sorp and (p["decay1"] or p["decay0"]) and np.any(p["lam"] != 0) and np.all(p["lams"] == 0) and np.any(p["kd"] > 0):
            # a modelling choice (biodegradation of the dissolved phase only is common): INFO, not WARN
            info(f"{tag}sorbed phase does not decay", "decay_sorbed = 0: only dissolved mass decays (aqueous-only); "
                 "for radioactive decay, or decay 'in solution and on the sediment', set decay_sorbed = decay (P5)")
        if sorp == "freundlich" and (np.any(p["sp2"] <= 0) or np.any(p["sp2"] >= 1)):
            warn(f"{tag}Freundlich exponent sp2 in (0, 1)", f"sp2 = {p['sp2'].min():g}..{p['sp2'].max():g} "
                 "(1 = linear; > 1 unfavourable isotherm, spreading front; sp2 is the EXPONENT, P4)")

        # ------------------------------------------------------------ 7. Courant for nonlinear isotherms
        if sorp in ("freundlich", "langmuir") and gwf:
            try:
                rec = R._cbc_records(R._cbc(ws / f"{gwf}.cbc"), "DATA-SPDIS")
                d = rec[-1][2]
                mg = gm.modelgrid
                node = np.asarray(d["node"]) - 1
                th = p["theta_m"].ravel()[node]
                dx = np.broadcast_to(np.asarray(mg.delr)[None, None, :], shp).ravel()[node]
                dy = np.broadcast_to(np.asarray(mg.delc)[None, :, None], shp).ravel()[node]
                cou = float(np.max((np.abs(d["qx"]) / dx + np.abs(d["qy"]) / dy) / th) * dts.max())
                # P15: Courant 2 / 4 / 8 widen the front 1.4 / 1.8 / 2.6 x but move t50 only +0.8 / +1.4 / +2.6 %;
                # a step the problem prescribes (bench MTR01: 10 d, Courant 1.81) is not a setup error: WARN up to 4
                if cou > 4.0:
                    add(False, f"{tag}nonlinear isotherm: Courant v dt / dx <= 1",
                        f"Courant {cou:.3g} (dt max {dts.max():g}) > 4: the self-sharpening front is smeared (P15)")
                elif cou > 1.0:
                    warn(f"{tag}nonlinear isotherm: Courant v dt / dx <= 1",
                         f"Courant {cou:.3g} (dt max {dts.max():g}): the front is smeared (P15: Courant 2 widens it 1.4 x, "
                         "t50 +0.8 %); smaller steps if the front shape matters")
                elif cou > 0:
                    add(True, f"{tag}nonlinear isotherm: Courant v dt / dx <= 1", f"Courant {cou:.3g} (dt max {dts.max():g})")
            except (KeyError, FileNotFoundError, IndexError, AttributeError, ValueError) as e:
                notes.append(f"Courant check skipped: {e}")

        # ------------------------------------------------------------ 8. SRC applied = input
        has_src = any(pk.package_type.lower() == "src" for pk in gm.packagelist)
        if has_src:
            rates = src_rates(gm, nper, shp, ws)
            perlen = np.array(perlens)
            want = float(np.sum(rates.sum(axis=1) * perlen))
            try:
                got = sum(v for (term, pkg), v in last_net(lst).items() if term == "SRC")
                ok = abs(got - want) <= 0.01 * max(abs(want), abs(got), 1e-30) + 1e-12
                add(ok, f"{tag}SRC mass applied = input rate x time", f"{got:.6g} vs {want:.6g}" +
                    ("" if ok else " (rates changed through the API but not written back to the input? P13; dry cell? "
                     "ist-builder P14)"))
            except KeyError as e:
                skip(f"{tag}SRC mass applied = input rate x time", f"not checked: {e}")

        # ------------------------------------------------------------ 9. decay chain coupling
        parents = [m for m in gwts if m != name and (T.mst_props(ws, m)["decay1"] or T.mst_props(ws, m)["decay0"])]
        chain = a.chain if a.chain and a.chain.lower() != name.lower() else None   # --pass to every model: skip the parent
        if chain:
            parents = [chain]
        if has_src and parents:
            # every other decaying GWT model is a candidate parent (a chain A -> B -> C also offers C to B):
            # the check passes on the candidate that matches and says nothing about the others
            try:
                ts, dts_s, srate = R._lst_series(str(lst), "SRC", table="MASS")
                tol = 2e-3                           # .lst rates have 5 significant digits
                okc = lambda r: r is not None and r[1] <= tol                           # noqa: E731
                near = lambda r: okc(r) and abs(r[0] - a.yld) <= 0.01 * a.yld         # noqa: E731

                def const(num, den):
                    m = np.abs(den) > 1e-6 * np.max(np.abs(den)) if np.any(den) else np.zeros_like(den, bool)
                    if m.sum() < 3:
                        return None
                    r = num[m] / den[m]
                    return float(np.mean(r)), float(np.std(r) / max(abs(np.mean(r)), 1e-30))
                cand = []
                for par in parents:
                    _, _, dboth = T.decay_series(ws, par, "both")
                    _, _, daq = T.decay_series(ws, par, "aqueous")
                    n = min(len(srate), len(dboth))
                    s, db, da = srate[:n], dboth[:n], daq[:n]
                    cand.append(dict(par=par, same=const(s, db), lag=const(s[1:], db[:-1]), aq=const(s, da),
                                     sd=bool(n and np.any(db - da > 1e-6 * np.max(db)))))
                what = lambda c: f"{tag}chain: SRC = yield x {c['par']} DECAY-AQUEOUS + DECAY-SORBED of the SAME step"  # noqa: E731
                data = [c for c in cand if c["same"] is not None]
                spreads = ", ".join(f"{c['par']} {c['same'][1]:.2g}" for c in data)
                multi = any(int(r[1]) > 1 for r in sim.tdis.perioddata.get_data())
                if not data:
                    skip(f"{tag}chain coupling", f"fewer than 3 printed steps with {'/'.join(parents)} decay in the .lst "
                         "budgets (OC printrecord BUDGET ALL): SRC vs the parent's decay not checked")
                elif a.yld_given:
                    hit = next((c for c in data if near(c["same"])), None)
                    lagc = next((c for c in data if near(c["lag"])), None)
                    aqc = next((c for c in data if near(c["aq"]) and c["sd"]), None)
                    if hit:
                        add(True, what(hit), f"yield {hit['same'][0]:.5g} = --yield {a.yld:g}")
                    elif lagc:
                        add(False, what(lagc), f"SRC follows the PREVIOUS step (ratio {lagc['lag'][0]:.5g}; same-step "
                            f"ratio {lagc['same'][0]:.5g}): the daughter lags one step (P11)")
                    elif aqc:
                        add(False, what(aqc), f"SRC follows DECAY-AQUEOUS only (ratio {aqc['aq'][0]:.5g}): the "
                            "sorbed-phase decay is lost (P12)")
                    else:
                        c = data[0]
                        add(False, what(c), f"same-step ratio {c['same'][0]:.5g} (spread {c['same'][1]:.1e}) vs --yield "
                            f"{a.yld:g}" + (f"; other candidates: {spreads}" if len(data) > 1 else ""))
                else:
                    hit = next((c for c in data if okc(c["same"]) and not okc(c["lag"])), None)
                    amb = next((c for c in data if okc(c["same"]) and okc(c["lag"])), None)
                    lagc = next((c for c in data if okc(c["lag"]) and not okc(c["same"])), None)
                    if hit:
                        add(True, what(hit), f"yield {hit['same'][0]:.5g} (spread {hit['same'][1]:.1e}; pass --yield "
                            "to check it)")
                    elif amb:
                        # a parent that decays exponentially (batch) cannot tell a lag from a yield x (1 + k dt)
                        warn(what(amb), f"ratio {amb['same'][0]:.5g} same-step, {amb['lag'][0]:.5g} vs the previous "
                             "step: pass --yield to tell a one-step lag (P11) or a lost sorbed decay (P12) from the yield")
                    elif lagc:
                        add(False, what(lagc), f"SRC follows the PREVIOUS step (ratio {lagc['lag'][0]:.5g}): the "
                            "daughter lags one step (P11)")
                    elif multi:
                        # bench MTR05: SRC set once from a steady parent decay, 80 steps in the period (spread 3)
                        info(f"{tag}chain coupling", f"SRC is not proportional to the decay of {'/'.join(parents)} step "
                             f"by step (spread {spreads}): SRC is constant over periods of several steps (a "
                             "period-averaged or steady-state source), not a step-coupled chain (P11); not compared")
                    else:
                        warn(f"{tag}chain coupling", f"SRC is not proportional to the same-step decay of any decaying "
                             f"model (spread {spreads}): not a decay-chain source?")
            except KeyError as e:
                skip(f"{tag}chain coupling", f"not checked: {e}")

        # ------------------------------------------------------------ intended parameters
        def intended(arr, want, what, unit=""):
            if want is None:
                return
            v = uniform(arr, what, notes)
            add(abs(v - want) <= 0.01 * abs(want) + 1e-15, f"{tag}MST {what} = intended", f"{v:.6g} vs {want:g} {unit}")
        if a.sorption:
            add((sorp or "none") == a.sorption.lower(), f"{tag}MST sorption = intended", f"{sorp} vs {a.sorption}")
        if sorp:
            intended(p["rho"], a.rhob, "bulk_density", "(dry bulk density (1 - n) rho_s, P2)")
            intended(p["kd"], a.kd, "distcoef", "(rho_b Kd dimensionless: kg/m3 x m3/kg, P1, P3)")
            intended(p["sp2"], a.sp2, "sp2", "(Freundlich exponent / Langmuir capacity, P4)")
        intended(p["mst_por"], a.porosity, "porosity")
        lam = a.lam
        if a.halflife:
            lam = [math.log(2.0) / x for x in a.halflife]
        if lam:
            if not p["decay1"]:
                add(False, f"{tag}first-order decay active", "FIRST_ORDER_DECAY not set (P7, P8)")
            else:
                intended(p["lam"], lam[0], "decay", "1/T (ln 2 / half-life, P6)")
                if len(lam) > 1:
                    intended(p["lams"], lam[1], "decay_sorbed", "1/T (P5)")
        if a.zero:
            if not p["decay0"] or p["decay1"]:
                add(False, f"{tag}zero-order decay active (only)", "ZERO_ORDER_DECAY not set, or both orders set (P7)")
            else:
                intended(p["lam"], a.zero[0], "decay (zero-order)", "M/L3/T of water")
                if len(a.zero) > 1:
                    intended(p["lams"], a.zero[1], "decay_sorbed (zero-order)", "M/M/T of solid (P9)")

        # ------------------------------------------------------------ analytical options
        if a.column or a.steady is not None or a.front is not None or chain:   # uniform properties needed
            rho = uniform(p["rho"], "bulk_density", notes) if sorp else 0.0
            kd = uniform(p["kd"], "distcoef", notes) if sorp else 0.0
            sp2 = uniform(p["sp2"], "sp2", notes) if sorp else 0.0
            theta = uniform(p["theta_m"], "porosity", notes)
            lam1 = uniform(p["lam"], "decay", notes) if (p["decay1"] or p["decay0"]) else 0.0
            lams1 = uniform(p["lams"], "decay_sorbed", notes) if (p["decay1"] or p["decay0"]) and sorp else 0.0
        if a.column or a.steady is not None or a.front is not None:
            grb = R._grb_of(ws, gwf)
            mg = flopy.mf6.utils.MfGrdFile(str(grb)).modelgrid
            xc = np.asarray(mg.xcellcenters)[0] - float(np.asarray(mg.xcellcenters)[0][0] - np.asarray(mg.delr)[0] / 2)
            rec = R._cbc_records(R._cbc(ws / f"{gwf}.cbc"), "DATA-SPDIS")[-1][2]
            qx_all = np.zeros(int(np.prod(shp)))
            qx_all[np.asarray(rec["node"]) - 1] = rec["qx"]
            alh = uniform(p["alh"], "alh", notes)
            diffc = uniform(p["diffc"], "diffc", notes)
            q = float(np.median(qx_all[: mg.ncol][1:-1]))
            ok_lin = sorp in (None, "linear") and not p["decay0"]
            k = (lam1 * theta + lams1 * rho * kd) if p["decay1"] else 0.0
            Rf = 1.0 + rho * kd / theta if sorp == "linear" else 1.0
            if a.column:
                if not ok_lin:
                    skip(f"{tag}--column", "needs linear (or no) sorption and first-order (or no) decay")
                else:
                    X, c0 = a.column
                    j = int(np.argmin(np.abs(xc - X)))
                    sim_c = call[:, 0, 0, j]
                    ana = T.column_breakthrough(times, float(xc[j]), q, theta, alh, c0, R=Rf, k=k, diffc=diffc)
                    nr = float(np.sqrt(np.mean((sim_c - ana) ** 2)) / abs(c0))
                    t50 = R.time_to_threshold(times, sim_c, 0.5 * c0) if sim_c.max() >= 0.5 * c0 else float("nan")
                    t50a = R.time_to_threshold(times, ana, 0.5 * c0) if ana.max() >= 0.5 * c0 else float("nan")
                    add(nr <= a.nrmse, f"{tag}column breakthrough vs flux-inlet solution at x = {xc[j]:.4g}",
                        f"NRMSE={nr:.3%} (R {Rf:.4g}, k {k:.4g}, q {q:.4g}); t50 {t50:.4g} vs {t50a:.4g}; "
                        f"C_end {sim_c[-1]:.4g} vs {ana[-1]:.4g}")
            if a.steady is not None:
                if not ok_lin:
                    skip(f"{tag}--steady", "needs linear (or no) sorption and first-order (or no) decay")
                else:
                    m = xc <= 0.8 * (xc[-1] + np.asarray(mg.delr)[-1] / 2)
                    prof = call[-1, 0, 0, :]
                    sp = T.steady_profile(xc, q, theta, alh, a.steady, k, diffc)
                    e = float(np.max(np.abs(prof[m] - sp[m])) / abs(a.steady))
                    jm = int(np.argmin(np.abs(xc - 0.5 * xc[m][-1])))
                    add(e <= a.nrmse, f"{tag}steady profile vs flux-inlet solution (x <= 0.8 L)",
                        f"max|dC|/C0={e:.3%}; C({xc[jm]:.3g}) {prof[jm]:.4g} vs {sp[jm]:.4g} "
                        f"(no-dispersion exp(-k x/q) {a.steady * math.exp(-k * xc[jm] / q):.4g})")
            if a.front is not None:
                if sorp != "freundlich":
                    skip(f"{tag}--front", "needs Freundlich sorption")
                else:
                    c0 = a.front
                    u, beta = T.freundlich_wave_params(q, theta, rho, kd, sp2, c0)
                    dxs = np.asarray(mg.delr)

                    def xlev(prof, lev):
                        i = np.where(prof < lev)[0]
                        if not len(i) or i[0] == 0:
                            return float("nan")
                        i = i[0]
                        return float(np.interp(lev, [prof[i], prof[i - 1]], [xc[i], xc[i - 1]]))
                    prof = call[-1, 0, 0, :]
                    xm = float(np.sum((theta * prof + rho * T.isotherm(prof, sorp, kd, sp2)) * dxs)) / \
                        (theta * c0 + rho * float(T.isotherm(c0, sorp, kd, sp2)))
                    wave = T.freundlich_wave(xc, q, theta, rho, kd, sp2, alh, c0, xm)
                    nr = float(np.sqrt(np.mean((prof - wave) ** 2)) / c0)
                    add(nr <= 0.03, f"{tag}Freundlich profile vs traveling wave (t = {times[-1]:g})", f"NRMSE={nr:.3%}")
                    w = xlev(prof, 0.1 * c0) - xlev(prof, 0.9 * c0)
                    wa = T.freundlich_wave_width(alh, beta, sp2)
                    add(abs(w - wa) <= 0.15 * wa, f"{tag}front width x(0.1) - x(0.9) vs traveling wave",
                        f"{w:.4g} vs {wa:.4g} m (constant in time for sp2 < 1)")
                    i1 = int(np.argmin(np.abs(times - times[-1] / 2)))
                    sp_ = (xlev(prof, 0.5 * c0) - xlev(call[i1, 0, 0, :], 0.5 * c0)) / (times[-1] - times[i1])
                    add(abs(sp_ - u) <= 0.02 * u, f"{tag}front speed vs u = q C0 / (theta C0 + rho_b S(C0))",
                        f"{sp_:.5g} vs {u:.5g}")
        if a.batch:
            if gwf and np.any(np.abs(R._cbc_records(R._cbc(ws / f"{gwf}.cbc"), "DATA-SPDIS")[-1][2]["qx"]) > 0):
                skip(f"{tag}--batch", "flow is not zero: the batch solution does not apply")
            else:
                nper = len(sim.tdis.perioddata.get_data())
                perlen = np.array([float(r[0]) for r in sim.tdis.perioddata.get_data()])
                rates = src_rates(gm, nper, shp, ws) / p["vol"].ravel()[None, :]
                edges = np.r_[0.0, np.cumsum(perlen)]
                worst = (0.0, -1)
                for n in range(int(np.prod(shp))):
                    g = lambda arr: float(np.asarray(arr).ravel()[n])          # noqa: E731
                    src = (lambda tt, n=n: float(rates[min(np.searchsorted(edges, tt, side="right") - 1, nper - 1), n])) \
                        if np.any(rates[:, n]) else None
                    order = 1 if p["decay1"] and not p["decay0"] else (0 if p["decay0"] else None)
                    ana = T.batch_series(times, g(p["strt"]), g(p["theta_m"]), g(p["rho"]) if sorp else 0.0, sorp,
                                         g(p["kd"]) if sorp else 0.0, g(p["sp2"]) if sorp else 0.0, order,
                                         g(p["lam"]) if order is not None else 0.0,
                                         g(p["lams"]) if order is not None and sorp else 0.0, src)
                    sim_c = call[:, :, :, :].reshape(len(times), -1)[:, n]
                    nr = float(np.sqrt(np.mean((sim_c - ana) ** 2)) / max(np.max(np.abs(ana)), np.max(np.abs(sim_c)), 1e-30))
                    if nr >= worst[0]:
                        worst = (nr, n)
                    if nr > a.nrmse:
                        add(False, f"{tag}batch cell {n + 1} vs batch ODE", f"NRMSE={nr:.3%}; C_end {sim_c[-1]:.5g} vs {ana[-1]:.5g}")
                add(worst[0] <= a.nrmse, f"{tag}batch: every cell vs the batch ODE (isotherm, decay, SRC)",
                    f"worst NRMSE={worst[0]:.3%} (cell {worst[1] + 1})")
        if chain:
            pp = T.mst_props(ws, chain)
            if (pp["sorption"] or "linear").lower() != "linear" or (sorp or "linear") != "linear" or not pp["decay1"]:
                skip(f"{tag}--chain", "needs linear (or no) sorption and first-order decay in both models")
            else:
                thp = uniform(pp["theta_m"], "parent porosity", notes)
                rp = uniform(pp["rho"], "parent rho", notes) if pp["sorption"] else 0.0
                kp = uniform(pp["kd"], "parent kd", notes) if pp["sorption"] else 0.0
                ka = T.effective_rate(thp, rp, kp, uniform(pp["lam"], "parent decay", notes),
                                      uniform(pp["lams"], "parent decay_sorbed", notes) if pp["sorption"] else 0.0)
                kb = T.effective_rate(theta, rho, kd, lam1, lams1) if p["decay1"] else 0.0
                ma0 = (thp + rp * kp) * uniform(pp["strt"], "parent strt", notes)
                ana = T.bateman(times, ma0, ka, kb, a.yld) / (theta + rho * kd)
                sim_c = call[:, 0, 0, 0]
                nr = float(np.sqrt(np.mean((sim_c - ana) ** 2)) / max(ana.max(), 1e-30))
                ip = int(np.argmax(sim_c))
                add(nr <= a.nrmse, f"{tag}daughter vs Bateman (A -> B, yield {a.yld:g})",
                    f"NRMSE={nr:.3%}; peak {sim_c[ip]:.5g} at {times[ip]:g} vs {ana.max():.5g} "
                    f"(error ~ first order in dt: dt {dts.max():g}, ka dt {ka * dts.max():.3g})")

    for n_ in notes:
        print(f"[NOTE] {n_}")
    for st, name, txt in res:
        print(f"[{st}] {name} {txt}")
    return 1 if any(st == "FAIL" for st, _, _ in res) else 0


if __name__ == "__main__":
    sys.exit(main())

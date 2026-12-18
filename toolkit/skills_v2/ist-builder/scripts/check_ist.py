"""Post-run checks for a GWT model with IST (dual domain) and/or SRC (mass source). Exit code 1 if any check fails.

Usage:
  python check_ist.py WS [--gwt trans] [--gwf flow] [--tol 1] [--mass-tol 1] [--cmin C --cmax C]
                         [--thm THM --thim THIM] [--zeta ZETA]
                         [--mim X C0 [--pulse T0] [--x0 X0] [--row R] [--nrmse 0.02]]
                         [--mdot MDOT [--src PNAME]] [--point X Y [X Y ...]]

Default checks (no options):
  1. mfsim.lst Normal termination
  2. GWF, GWT and IST-table budget |percent discrepancy| <= --tol (%): printed steps (steps with ~0 flow skipped)
     and the cumulative column of the last table; SKIP without a budget table
  Tags: [PASS] [FAIL] [WARN] [INFO] [SKIP]; exit code 1 only on FAIL.
  3. immobile concentration saved (IST cim_filerecord; SKIP if not: 4-5 not checked)
  4. immobile concentration bounds: within [min, max] of the mobile C and the initial C (no source can
     push the immobile domain outside them; skipped with zero-order decay or negative decay rates),
     and within --cmin/--cmax when given (mobile too)
  5. total mass balance: (mobile + immobile, aqueous + sorbed) mass at the end - at t = 0 equals the
     cumulative external net inflow minus mobile and immobile decay (.lst), within --mass-tol %
  6. SRC: mass in by each SRC package (.lst) = sum(smassrate x auxmult x period length) of its input
     (a dry-cell source takes nothing: 0 of 1e5 g, details.md P14; an empty PERIOD block switches the source
     off); WARN for an unused CONCENTRATION aux
  7. WARN: mobile IC is non-zero but IST cim is not given (immobile starts clean, details.md P6)
Options (only when they describe what you meant):
  --thm/--thim  intended BULK porosities (pore volume per cell volume): FAIL if MST porosity x (1 - sum
                volfrac) or IST porosity x volfrac differ by > 1 % (details.md P1)
  --zeta        intended transfer coefficient (1/d, per cell volume): FAIL if IST zetaim differs (P3)
  --mim X C0    1D column (flow along the row, WEL/CHD + SSM flux inlet at x0) vs the Laplace-domain
                mobile-immobile solution (van Genuchten & Wierenga 1976) at x0 + X: NRMSE / max(C) <= --nrmse.
                Uses --thm/--thim/--zeta when given, else the model's; linear sorption and first-order
                decay, uniform IC strt and IST cim from the model. --pulse T0: inlet C0 for T0 then 0;
                adds the temporal moments (mean arrival, spread) vs the closed form when there is no decay.
  --mdot        intended total SRC rate (mass/time, e.g. g/d when C is g/m3): FAIL if the input differs (P9)
  --point X Y   SRC point source in 2D uniform flow along +x vs Wilson & Miller (1978) at (X, Y)
                (model coordinates, y from the south edge): NRMSE / max <= 5 %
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
import tools_ist as T  # noqa: E402

R = T.R


def percent_discrepancies(lst: Path, tables=("ENTIRE MODEL",), t_total: float | None = None) -> list[float]:
    """|% discrepancy| of the budget tables (rate column of every printed step, then the cumulative column of the
    last one), skipping steps with ~0 flow (round-off)."""
    txt = lst.read_text(errors="replace")
    out = []
    for m in re.finditer(r"BUDGET FOR (.+?) AT END OF TIME STEP.*?TOTAL IN =\s*([-+0-9.Ee]+)\s+TOTAL IN =\s*([-+0-9.Ee]+).*?"
                         r"PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)\s+PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)", txt, re.S):
        name = m.group(1).strip().upper()
        if name not in tables:
            continue
        out.append((abs(float(m.group(2))), abs(float(m.group(3))), abs(float(m.group(4))), abs(float(m.group(5)))))
    if not out:
        return []
    # steps whose total rate is < 1e-4 of the largest are skipped: a plume that has left the column gives
    # rates ~1e-6 whose % discrepancy is solver round-off (tested: -46.7 % at 2.2e-8 g/d, cumulative -0.00 %).
    # With PRINT BUDGET LAST only one step is printed, so the largest printed rate is no reference: also skip
    # rates < 1e-6 of the run's mean rate (cumulative TOTAL IN / t_total). Bench MTR03 (40 yr, pump-and-treat
    # done): -130.94 % on 8.9e-9 g/d with 82 462 g in, cumulative -0.00 %.
    # v2.6.3: every step judged against max(its rate, 1e-3 x the run's peak or mean rate), the rule of the other
    # balance checks (mf6_read.judged_pct): a step at 1e-5 of the peak printed 67-71 % with a closed cumulative budget
    big = max(t for _, t, _, _ in out)
    mean = out[-1][0] / t_total if t_total else 0.0
    ref = max(big, mean)
    live = [p * t / max(t, 1e-3 * ref) for _, t, _, p in out if t > 0 and p / 100.0 * t > 1e-9]
    return live + [out[-1][2]]


def spdis_at(ws, gwf, node0):
    """(qx, qy) of 0-based node from the last DATA-SPDIS record (needs NPF save_specific_discharge)."""
    rec = R._cbc_records(R._cbc(ws / f"{gwf}.cbc"), "DATA-SPDIS")
    if not rec:
        raise KeyError("no DATA-SPDIS in the GWF budget: set NPF save_specific_discharge=True")
    d = rec[-1][2]
    i = np.flatnonzero(np.asarray(d["node"]) == node0 + 1)
    return (float(d["qx"][i[0]]), float(d["qy"][i[0]])) if len(i) else (0.0, 0.0)


def uniform(a, what, notes):
    a = np.asarray(a, float)
    v = float(a.ravel()[0])
    if not np.allclose(a, v, rtol=1e-6, atol=1e-12):
        notes.append(f"{what} is not uniform: using the first cell value {v:g}")
    return v


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwt", default=None)
    ap.add_argument("--gwf", default=None)
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--mass-tol", type=float, default=1.0)
    ap.add_argument("--cmin", type=float)
    ap.add_argument("--cmax", type=float)
    ap.add_argument("--thm", type=float)
    ap.add_argument("--thim", type=float)
    ap.add_argument("--zeta", type=float)
    ap.add_argument("--rhob", type=float, help="intended aquifer bulk density (solid mass per cell volume)")
    ap.add_argument("--cim0", type=float, help="intended initial immobile concentration (IST cim)")
    ap.add_argument("--decay-im", nargs="+", type=float, metavar="LAM [LAMS]",
                    help="intended first-order decay of the immobile domain (aqueous [sorbed]), 1/d")
    ap.add_argument("--mim", nargs=2, type=float, metavar=("X", "C0"))
    ap.add_argument("--pulse", type=float)
    ap.add_argument("--x0", type=float, default=0.0)
    ap.add_argument("--row", type=int, default=0)
    ap.add_argument("--nrmse", type=float, default=0.02)
    ap.add_argument("--mdot", type=float)
    ap.add_argument("--src")
    ap.add_argument("--point", nargs="+", type=float)
    a = ap.parse_args()
    ws = a.ws
    res: list[tuple[str, str, str]] = []          # (status, name, info)

    def add(ok, name, info=""):
        res.append(("PASS" if ok else "FAIL", name, info))

    def warn(name, info=""):
        res.append(("WARN", name, info))

    def skip(name, info=""):
        res.append(("SKIP", name, info))

    sim_lst = (ws / "mfsim.lst").read_text(errors="replace") if (ws / "mfsim.lst").exists() else ""
    if "Normal termination" not in sim_lst:
        lines = sim_lst.splitlines()
        start = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), max(len(lines) - 12, 0))
        print("[FAIL] normal termination\n" + "\n".join(lines[start:start + 12]))
        return 1
    add(True, "normal termination")

    p = T.props(ws, a.gwt)
    gwt, gwf = p["gwt"], a.gwf or p["gwf"]
    lst = ws / f"{gwt}.lst"
    notes: list[str] = []

    # ---------------------------------------------------------------- 2. budgets
    t_total = sum(float(r[0]) for r in p["sim"].tdis.perioddata.get_data())
    for name, tabs in ([(gwf, ("ENTIRE MODEL",))] if gwf else []) + [(gwt, ("ENTIRE MODEL",))]:
        pd = percent_discrepancies(ws / f"{name}.lst", tabs, t_total) if (ws / f"{name}.lst").exists() else []
        if pd:
            add(max(pd) <= a.tol, f"{name} budget |%diff| <= {a.tol}",
                f"max={max(pd):.3g}% (steps with ~0 flow skipped; cumulative {pd[-1]:.3g}%)")
        else:
            skip(f"{name} budget |%diff| <= {a.tol}", f"no budget table in {name}.lst: set OC printrecord BUDGET")
    for d in p["ist"]:
        pd = percent_discrepancies(lst, (d["pname"].upper(),), t_total)
        if pd:
            add(max(pd) <= a.tol, f"{d['pname']} (immobile) budget |%diff| <= {a.tol}", f"max={max(pd):.3g}%")

    # ---------------------------------------------------------------- 3-4. immobile concentration
    ucn = R._oc_file(ws, gwt, "CONCENTRATION") or ws / f"{gwt}.ucn"
    import flopy
    hf = flopy.utils.HeadFile(str(ucn), text="CONCENTRATION")
    call = hf.get_alldata()
    act = call[np.abs(call) < T.DRY]
    lo = min(float(act.min()), float(np.min(p["strt"])))
    hi = max(float(act.max()), float(np.max(p["strt"])))
    cim_ok = True
    for d in p["ist"]:
        lo, hi = min(lo, float(d["cim0"].min())), max(hi, float(d["cim0"].max()))
    for d in p["ist"]:
        if not d["cim_file"] or not (ws / d["cim_file"]).exists():
            skip(f"{d['pname']} immobile concentration saved",
                 "no cim_filerecord: the .ucn is the MOBILE domain only; immobile bounds and the total mass balance "
                 "not checked (add IST cim_filerecord, P7)")
            cim_ok = False
            continue
        _, ci = T.immobile_concentration(ws / d["cim_file"], time="all")
        ci = ci[np.isfinite(ci)]
        add(True, f"{d['pname']} immobile concentration saved", f"{d['cim_file']}")
        prod = (d["decay0"] or p["decay0"] or (d["decay1"] and (d["lam"].min() < 0 or d["lams"].min() < 0)))
        if prod:
            notes.append(f"{d['pname']}: zero-order or negative decay, immobile range check skipped")
        else:
            slack = 0.01 * max(hi - lo, 1e-12)
            add(ci.min() >= lo - slack and ci.max() <= hi + slack, f"{d['pname']} immobile C within mobile/initial range",
                f"Cim [{ci.min():.4g}, {ci.max():.4g}] vs [{lo:.4g}, {hi:.4g}]")
        if a.cmin is not None and a.cmax is not None:
            slack = 0.01 * max(a.cmax - a.cmin, 1e-12)
            add(ci.min() >= a.cmin - slack and ci.max() <= a.cmax + slack, f"{d['pname']} immobile C bounds",
                f"[{ci.min():.4g}, {ci.max():.4g}]")
    if a.cmin is not None and a.cmax is not None:
        slack = 0.01 * max(a.cmax - a.cmin, 1e-12)
        add(act.min() >= a.cmin - slack and act.max() <= a.cmax + slack, "mobile concentration bounds",
            f"[{act.min():.4g}, {act.max():.4g}]")
    for d in p["ist"]:
        if not d["cim_given"] and np.any(p["strt"] != 0):
            warn(f"{d['pname']} cim not given but mobile strt is non-zero",
                 "the immobile domain starts at C = 0; set IST cim for an old, diffused-in plume (P6)")

    # ---------------------------------------------------------------- 5. total mass balance
    if cim_ok:
        try:
            # CNC cells are left out: their content is set outside the budget (1.25 g in the compare/cnc run)
            m1 = T.mass_inventory(ws, model=gwt, exclude_cnc=True)
            m0 = T.mass_inventory(ws, model=gwt, initial=True, exclude_cnc=True)
            net = T.final_cumulative(lst)
            ext = sum(v for (term, pkg), v in net.items()
                      if not term.startswith(("STORAGE", "DECAY")) and term != "IMMOBILE DOMAIN")
            ext_in = sum(v for (term, pkg), v in net.items() if v > 0 and not term.startswith(("STORAGE", "DECAY"))
                         and term != "IMMOBILE DOMAIN")
            dec = sum(v for (term, pkg), v in net.items() if term.startswith("DECAY"))
            for d in p["ist"]:
                if d["decay1"] or d["decay0"]:
                    ist_net = T.final_cumulative(lst, d["pname"])
                    dec += sum(v for (term, pkg), v in ist_net.items() if term.startswith("DECAY"))
            dm = m1["total"] - m0["total"]
            scale = max(abs(ext_in), m0["total"], m1["total"], 1e-30)
            err = 100.0 * (dm - (ext + dec)) / scale
            add(abs(err) <= a.mass_tol, f"total mass balance (mobile + immobile + sorbed) within {a.mass_tol}%",
                f"dM={dm:.5g} vs net in {ext:.5g} + decay {dec:.5g} ({err:+.3f}%); immobile share "
                f"{m1['immobile_share']:.3f} of {m1['total']:.5g}")
        except (KeyError, FileNotFoundError, ValueError, OSError) as e:
            skip("total mass balance", f"not checked: {e}")

    # ---------------------------------------------------------------- 6. SRC mass
    try:
        exp = T.src_expected_mass(ws, model=gwt)
    except ValueError as e:
        exp = {}
        skip("SRC mass = rate x time", f"not checked: {e}")
    try:
        net = T.final_cumulative(lst) if exp else {}
    except KeyError as e:
        exp = {}
        skip("SRC mass = rate x time", f"not checked: {e}")
    if exp:
        for pn, want in exp.items():
            got = sum(v for (term, pkg), v in net.items() if term == "SRC" and pkg == pn)
            ok = abs(got - want) <= 0.01 * max(abs(want), 1e-30) + 1e-12
            add(ok, f"{pn} mass in = rate x time", f"{got:.6g} vs {want:.6g}" +
                ("" if ok else " (source cell dry or inactive? details.md P14)"))
        _, gm = T.gwt_model(ws, gwt)
        for pk in gm.packagelist:
            if pk.package_type.lower() == "src":
                aux = pk.auxiliary.get_data()
                names = [str(x).upper() for x in np.ravel(aux)] if aux is not None else []
                if "CONCENTRATION" in names and not T._opt(pk, "auxmultname"):
                    warn(f"{pk.package_name} has an aux CONCENTRATION", "SRC ignores it: the rate is mass/time (P11)")
        if a.mdot is not None:
            tot = sum(v for k, v in exp.items() if a.src is None or k == a.src.upper())
            perlen = sum(float(r[0]) for r in p["sim"].tdis.perioddata.get_data())
            got = tot / perlen
            add(abs(got - a.mdot) <= 0.01 * abs(a.mdot), "SRC rate = intended --mdot",
                f"mean input rate {got:.6g} vs {a.mdot:.6g} mass/time (units: g/d when C is g/m3, P9)")

    # ---------------------------------------------------------------- intended parameters
    if a.rhob is not None and p["sorption"]:
        vm = uniform(p["rho"], "MST bulk_density", notes)
        add(abs(vm - a.rhob) <= 0.01 * a.rhob, "MST bulk_density = aquifer rho_b (per mobile-domain volume)",
            f"{vm:.5g} vs {a.rhob:g}")
        for d in p["ist"]:
            vi = uniform(d["rho"], "IST bulk_density", notes)
            add(abs(vi - a.rhob) <= 0.01 * a.rhob, f"{d['pname']} bulk_density = aquifer rho_b (per immobile-domain volume)",
                f"{vi:.5g} vs {a.rhob:g}")
    if p["ist"] and a.cim0 is not None:
        v = uniform(p["ist"][0]["cim0"], "IST cim", notes)
        add(abs(v - a.cim0) <= 0.01 * max(abs(a.cim0), 1e-12), "IST cim = intended --cim0 (GWT IC is the mobile domain only)",
            f"{v:.5g} vs {a.cim0:g}")
    if p["ist"] and a.decay_im:
        d0 = p["ist"][0]
        v = uniform(d0["lam"], "IST decay", notes) if d0["decay1"] else 0.0
        add(abs(v - a.decay_im[0]) <= 0.01 * abs(a.decay_im[0]) + 1e-15, "IST decay = intended --decay-im (not taken from MST)",
            f"{v:.5g} vs {a.decay_im[0]:g} 1/d")
        if len(a.decay_im) > 1:
            v = uniform(d0["lams"], "IST decay_sorbed", notes) if d0["decay1"] else 0.0
            add(abs(v - a.decay_im[1]) <= 0.01 * abs(a.decay_im[1]) + 1e-15, "IST decay_sorbed = intended",
                f"{v:.5g} vs {a.decay_im[1]:g} 1/d")
    if a.thm is not None or a.thim is not None or a.zeta is not None:
        if a.thm is not None:
            v = uniform(p["theta_m"], "bulk mobile porosity", notes)
            add(abs(v - a.thm) <= 0.01 * a.thm, "bulk mobile porosity = MST porosity x (1 - sum volfrac)",
                f"{v:.5g} vs intended {a.thm:g}")
        if a.thim is not None:
            v = sum(uniform(d["theta"], "bulk immobile porosity", notes) for d in p["ist"])
            add(abs(v - a.thim) <= 0.01 * a.thim, "bulk immobile porosity = IST porosity x volfrac",
                f"{v:.5g} vs intended {a.thim:g}")
        if a.zeta is not None and p["ist"]:
            v = uniform(p["ist"][0]["zetaim"], "zetaim", notes)
            add(abs(v - a.zeta) <= 0.01 * a.zeta, "IST zetaim = intended --zeta (1/d, per cell volume)",
                f"{v:.5g} vs {a.zeta:g}")

    # ---------------------------------------------------------------- --mim analytical
    if a.mim:
        x_rel, c0 = a.mim
        grb = R._grb_of(ws, gwf)
        mg = flopy.mf6.utils.MfGrdFile(str(grb)).modelgrid
        xc = np.asarray(mg.xcellcenters)[a.row]
        j = int(np.argmin(np.abs(xc - a.x0 - x_rel)))
        x = float(xc[j] - a.x0)
        qx, _ = spdis_at(ws, gwf, a.row * mg.ncol + j)
        thm = a.thm if a.thm is not None else uniform(p["theta_m"], "bulk mobile porosity", notes)
        if len(p["ist"]) != 1:
            skip("--mim analytical", "needs exactly one IST package")
        else:
            d = p["ist"][0]
            thim = a.thim if a.thim is not None else uniform(d["theta"], "bulk immobile porosity", notes)
            zeta = a.zeta if a.zeta is not None else uniform(d["zetaim"], "zetaim", notes)
            alh = uniform(p["alh"], "alh", notes)
            D = alh * qx / thm + uniform(p["diffc"], "diffc", notes)
            kw = dict(Rm=1.0, Rim=1.0, km=0.0, kim=0.0)
            ok_iso = (p["sorption"] or "linear").lower() == "linear"
            if p["sorption"]:
                rm_ = a.rhob if a.rhob is not None else uniform(p["rho"], "MST bulk_density", notes)
                ri_ = a.rhob if a.rhob is not None else uniform(d["rho"], "IST bulk_density", notes)
                rho_m = rm_ * uniform(p["fm"], "1 - volfrac", notes)
                rho_i = ri_ * uniform(d["volfrac"], "volfrac", notes)
                kd_m, kd_i = uniform(p["kd"], "MST distcoef", notes), uniform(d["kd"], "IST distcoef", notes)
                kw["Rm"] = 1 + rho_m * kd_m / thm
                kw["Rim"] = 1 + rho_i * kd_i / thim
            else:
                rho_m = rho_i = kd_m = kd_i = 0.0
            if p["decay1"]:
                kw["km"] = uniform(p["lam"], "MST decay", notes) * thm + uniform(p["lams"], "MST decay_sorbed", notes) * rho_m * kd_m
            if a.decay_im:
                kw["kim"] = a.decay_im[0] * thim + (a.decay_im[1] if len(a.decay_im) > 1 else 0.0) * rho_i * kd_i
            elif d["decay1"]:
                kw["kim"] = uniform(d["lam"], "IST decay", notes) * thim + uniform(d["lams"], "IST decay_sorbed", notes) * rho_i * kd_i
            if not ok_iso or p["decay0"]:
                skip("--mim analytical", "only linear sorption and first-order decay are supported")
            else:
                cm0 = uniform(p["strt"][..., j] if p["strt"].ndim == 3 else p["strt"], "IC strt", notes)
                cim0 = a.cim0 if a.cim0 is not None else uniform(d["cim0"], "IST cim", notes)
                t = np.array(hf.get_times())
                sim_c = call[:, 0, a.row, j]
                ana = T.mim_breakthrough(t, x, qx, thm, D, zeta, thim, pulse=a.pulse, c_in=c0, cm0=cm0, cim0=cim0, **kw)
                scale = max(abs(c0), abs(cm0), abs(cim0), 1e-12)
                nr = float(np.sqrt(np.mean((sim_c - ana) ** 2)) / scale)
                add(nr <= a.nrmse, f"mobile-immobile analytical (Laplace) at x - x0 = {x:.3f} m",
                    f"NRMSE={nr:.3%} (thm {thm:g}, thim {thim:g}, zeta {zeta:g}, Rm {kw['Rm']:.4g}, Rim {kw['Rim']:.4g}, "
                    f"q {qx:.4g}, D {D:.4g})")
                if a.pulse and kw["km"] == 0 and kw["kim"] == 0 and cm0 == 0 and cim0 == 0:
                    m0 = np.trapezoid(sim_c, t)
                    ms = np.trapezoid(sim_c * t, t) / m0
                    vs = np.trapezoid(sim_c * (t - ms) ** 2, t) / m0
                    mean, var = T.mim_moments(x, qx, thm, thim, alh, zeta, a.pulse, kw["Rm"], kw["Rim"])
                    rec = m0 / (c0 * a.pulse)
                    if rec < 0.99:
                        skip("temporal moments", f"only {rec:.1%} of the pulse passed x by the end: run longer")
                    else:
                        add(abs(ms - mean) <= 0.02 * mean, "mean arrival time vs theory (Theta (x + aL)/q + T0/2)",
                            f"{ms:.3f} vs {mean:.3f} d")
                        add(abs(math.sqrt(vs) - math.sqrt(var)) <= 0.05 * math.sqrt(var),
                            "arrival-time spread (std) vs theory", f"{math.sqrt(vs):.3f} vs {math.sqrt(var):.3f} d")

    # ---------------------------------------------------------------- --point Wilson-Miller
    if a.point:
        _, gm = T.gwt_model(ws, gwt)
        srcs = [pk for pk in gm.packagelist if pk.package_type.lower() == "src"]
        spd0 = srcs[0].stress_period_data.get_data(0) if srcs else None
        if len(srcs) != 1 or spd0 is None or len(spd0) != 1 or p["ist"]:
            skip("--point Wilson-Miller", "needs one SRC package with one cell and no IST")
        else:
            cell = tuple(spd0[0]["cellid"])
            mdot = float(spd0[0]["smassrate"])
            grb = R._grb_of(ws, gwf)
            mg = flopy.mf6.utils.MfGrdFile(str(grb)).modelgrid
            lay = cell[0]
            xs, ys = float(mg.xcellcenters[cell[1], cell[2]]), float(mg.ycellcenters[cell[1], cell[2]])
            satall = T._saturation(ws, p, None)
            if T._opt(srcs[0], "highest_saturated"):      # mass goes to the highest cell with saturation > 0
                while lay < mg.nlay - 1 and satall[lay, cell[1], cell[2]] <= 0:
                    lay += 1
            node = (lay * mg.nrow + cell[1]) * mg.ncol + cell[2]
            qx, qy = spdis_at(ws, gwf, node)
            sat = satall.ravel()[node]
            b = float(mg.cell_thickness.ravel()[node]) * sat
            th = float(p["theta_m"].ravel()[node])
            v = qx / th
            DL = float(p["alh"].ravel()[node]) * v + float(p["diffc"].ravel()[node])
            DT = float(p["ath1"].ravel()[node]) * v + float(p["diffc"].ravel()[node])
            if abs(qy) > 0.01 * abs(qx) or qx <= 0:
                skip("--point Wilson-Miller", f"flow is not along +x (qx {qx:g}, qy {qy:g})")
            else:
                for X, Y in zip(a.point[::2], a.point[1::2]):
                    t, cs = R.series_at(str(ucn), str(grb), X, Y, text="CONCENTRATION", layer=lay)
                    ana = T.wilson_miller(X - xs, Y - ys, t, mdot, b, th, v, DL, DT)
                    nr = float(np.sqrt(np.mean((cs - ana) ** 2)) / max(ana.max(), 1e-30))
                    add(nr <= 0.05, f"SRC point source vs Wilson-Miller at ({X:g}, {Y:g})",
                        f"NRMSE={nr:.3%} (C_end {cs[-1]:.4g} vs {ana[-1]:.4g}; b {b:g}, theta {th:g}, v {v:.4g})")

    for n in notes:
        print(f"[NOTE] {n}")
    for st, name, info in res:
        print(f"[{st}] {name} {info}")
    return 1 if any(st == "FAIL" for st, _, _ in res) else 0


if __name__ == "__main__":
    sys.exit(main())

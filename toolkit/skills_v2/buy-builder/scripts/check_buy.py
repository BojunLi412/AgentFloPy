"""Post-run checks for a variable-density (GWF + BUY [+ VSC] + GWT/GWE) simulation. Exit code 1 if any check fails.

Usage:
  python check_buy.py WS [--gwf flow] [--gwt trans | --gwe heat] [--tol 1] [--cmin 0 --cmax 35]
                         [--henry X_REF [--toe-tol 0.03]]
                         [--wedge Q K B X_COAST [--alpha-t AT] [--toe-tol 0.10]]
                         [--sherwood SH_REF [--sh-tol 0.08]]
                         [--vsc [--vsc-tol 0.02]]

Checks (always):
  1. mfsim.lst reports Normal termination (prints the ERROR REPORT block if not)
  2. model-level budget PERCENT DISCREPANCY <= --tol for GWF (VOLUME) and GWT/GWE (MASS/ENERGY),
     every printed step (needs OC printrecord BUDGET ALL); steps with |IN - OUT| <= 1e-6 count as round-off
  3. concentration/temperature bounds [cmin, cmax] (+/- 1 % of the range)
  4. input wiring that MF6 accepts silently (SKILL.md P2-P5):
     - BUY packagedata modelname is a GWT/GWE model of this simulation coupled to this GWF by an exchange
     - every GHB/RIV/DRN package has aux DENSITY or the BUY auxspeciesname column; otherwise MF6 treats
       that boundary water as FRESH (DENSEREF): a sea GHB then lets no seawater in
     - every GWF stress package with an aux column for the species appears in the transport SSM;
       otherwise its inflow enters at C = 0 (not required for packages that only extract: DRN, EVT, and a
       WEL whose every rate is <= 0)
     - solution-group MXITER in mfsim.nam must be 1 (MXITER > 1 creates solute mass on MF6 6.8.1)
  5. density consistency: rho = DENSEREF + sum DRHODC (C - CRHOREF) over the simulated C range. FAIL if the
     range is not physical (rho < 950 or > 1300 kg/m3: C in mg/L with DRHODC = 0.7, or a wrong sign); prints the
     density contrast drho/rho0 (seawater 0.0245), WARN if it and |rho - DENSEREF| / DENSEREF are both < 1e-3
     (DRHODC units vs C?); INFO for a uniform density away from DENSEREF; INFO: density lag at the last step.
     If a .rho density file exists, it must equal the EOS applied to the C of the previous time step
     (BUY lags one step); [SKIP] when C is not saved at that previous step (OC FREQUENCY / LAST).

Checks (optional):
  --henry X_REF   toe of the 0.5 C_max isochlor on the bottom layer, x from the inland (left) edge, vs X_REF.
                  Published toes (x from the fresh side, 2 m x 1 m box): standard Henry a=0.2637, b=0.1:
                  1.371-1.393 (use 1.38); Pinder b=0.035: 1.154-1.245 (1.17); modified a=0.1315, b=0.2:
                  1.056-1.078 (1.07). Sources in SKILL.md.
  --wedge Q K B X_COAST  steady wedge in a confined aquifer with its top at sea level: toe of the 0.5 isochlor on
                  the base (x landward of X_COAST, x measured from the model's left edge) vs Glover (1959) with
                  the Pool & Carrera (2011) mixing correction delta* = delta (1 - (alpha_T/B)^(1/6)):
                  x_toe = delta* K B^2 / (2 Q) - Q / (2 delta* K). Sharp Glover (no correction) is printed too.
                  Also prints the Ghyben-Herzberg depth h/delta from the simulated top-layer head.
  --sherwood SH   closed-box free convection (CNC top/bottom): Sh = CNC mass flux / (n * diffc * dC * A / H),
                  H = distance between the CNC layer centres. Published: Sh = 1 for Ra < 4 pi^2;
                  Ra = 100, wavenumber pi: Sh = 2.651 (Kimura, Schubert & Straus 1986).
  --vsc           1D row between two CHD cells with VSC on a GWE species: the CHD flow at every saved time vs
                  the series resistance sum(w_i dx mu(T_i)/(K viscref)) from the simulated T (Voss law or linear).
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np


# ------------------------------------------------------------------ text helpers
def read(p: Path) -> str:
    return p.read_text(errors="replace")


def block(text: str, name: str) -> str:
    m = re.search(rf"(?ims)^\s*BEGIN\s+{name}\b[^\n]*\n(.*?)^\s*END\s+{name}", text)
    return m.group(1) if m else ""


def lines(txt: str) -> list[list[str]]:
    out = []
    for ln in txt.splitlines():
        ln = ln.split("#")[0].strip()
        if ln:
            out.append(ln.replace("'", "").replace('"', "").split())
    return out


def option_value(text: str, key: str, default=None):
    for tok in lines(block(text, "options")):
        if tok[0].upper() == key.upper() and len(tok) > 1:
            return tok[1]
    return default


def aux_names(text: str) -> list[str]:
    out = []
    for tok in lines(block(text, "options")):
        if tok[0].upper() in ("AUXILIARY", "AUX"):
            out += [t.upper() for t in tok[1:]]
    return out


def model_packages(ws: Path, nam: str) -> list[tuple[str, Path, str]]:
    """(ftype, file, pname) of every package in a model name file."""
    out = []
    for tok in lines(block(read(ws / nam), "packages")):
        ftype = tok[0].upper().rstrip("6")
        pname = tok[2].upper() if len(tok) > 2 else ""
        out.append((ftype, ws / tok[1], pname))
    return out


def percent_discrepancies(lst: Path, abs_tol: float = 1e-6) -> list[float]:
    """|rate PERCENT DISCREPANCY| of every model-level budget table (VOLUME / MASS / ENERGY).

    Steps whose |IN - OUT| <= abs_tol are round-off and count as 0 %: a closed box (convect mode) has only a
    pinning CHD cell in its GWF budget, TOTAL IN ~ 1e-7 m3/d, and its percent is meaningless."""
    text = read(lst)
    steps = []
    for blk in re.split(r"\n\s*(?=\S+ BUDGET FOR ENTIRE MODEL)", text):
        if blk.lstrip().split(" ", 1)[0] not in ("VOLUME", "MASS", "ENERGY"):
            continue
        tin = re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", blk)
        dif = re.findall(r"IN - OUT =\s*([-+0-9.Ee]+)", blk)
        pdc = re.findall(r"PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)", blk)
        if tin and pdc:
            small = bool(dif) and abs(float(dif[-1])) <= abs_tol
            steps.append((abs(float(tin[-1])), 0.0 if small else abs(float(pdc[-1]))))
    big = max((t for t, _ in steps), default=0.0)
    # v2.6.3: each table judged against max(its inflow, 1e-3 x the run's peak inflow): a table with ~zero flow (a
    # decayed tail, the steps before a solute or heat front arrives) no longer turns round-off into tens of percent
    return [p * t / max(t, 1e-3 * big) for t, p in steps if t > 0] or ([0.0] if steps else [])


def last_rate(lst: Path, pname: str) -> float:
    """Rate IN - OUT of a package (by package name) in the last model budget table of a .lst file."""
    text = read(lst)
    blk = re.split(r"\n\s*(?=\S+ BUDGET FOR ENTIRE MODEL)", text)[-1]
    rin = rout = 0.0
    part = blk.split("OUT:")
    for k, seg in enumerate(part[:2]):
        for m in re.finditer(rf"=\s*[-+0-9.Ee]+\s+\S+\s*=\s*([-+0-9.Ee]+)\s+{re.escape(pname)}\s", seg, re.I):
            if k == 0:
                rin += float(m.group(1))
            else:
                rout += float(m.group(1))
    return rin - rout


def may_inject(ftype: str, f: Path, ncid: int) -> bool:
    """False for a package that can only take water out of the aquifer: DRN / EVT, or a WEL whose every rate is
    <= 0 (its water leaves at the cell C, so it needs no SSM entry). Rates given by name (time series) count as
    possible inflow."""
    if ftype in ("DRN", "EVT", "EVTA"):
        return False
    if ftype != "WEL":
        return True
    rows = [tok for m in re.finditer(r"(?ims)^\s*BEGIN\s+period\b[^\n]*\n(.*?)^\s*END\s+period", read(f))
            for tok in lines(m.group(1))]
    for tok in rows:
        if tok[0].upper() == "OPEN/CLOSE":
            return True                                  # rows in another file: not read, assume inflow
        if len(tok) <= ncid:
            continue
        try:
            if float(tok[ncid]) > 0:
                return True
        except ValueError:
            return True
    return False


def nstp_per_period(ws: Path) -> list[int]:
    """NSTP of every stress period from the TDIS file named in mfsim.nam."""
    simnam = read(ws / "mfsim.nam")
    m = re.search(r"(?im)^\s*TDIS6\s+(\S+)", block(simnam, "timing"))
    if not m:
        return []
    return [int(tok[1]) for tok in lines(block(read(ws / m.group(1).strip("'\"")), "perioddata")) if len(tok) >= 2]


def consecutive(k0, k1, ws: Path) -> bool:
    """True if saved record k0 = (kstp, kper) (0-based) is the time step just before k1."""
    (s0, p0), (s1, p1) = (int(k0[0]), int(k0[1])), (int(k1[0]), int(k1[1]))
    if p0 == p1:
        return s1 == s0 + 1
    nstp = nstp_per_period(ws)
    return p1 == p0 + 1 and s1 == 0 and p0 < len(nstp) and s0 == nstp[p0] - 1


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default="flow")
    ap.add_argument("--gwt", default=None)
    ap.add_argument("--gwe", default=None)
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--cmin", type=float)
    ap.add_argument("--cmax", type=float)
    ap.add_argument("--henry", type=float, metavar="X_REF")
    ap.add_argument("--wedge", nargs=4, type=float, metavar=("Q", "K", "B", "X_COAST"))
    ap.add_argument("--alpha-t", type=float, default=None, help="transverse dispersivity for the Pool-Carrera factor "
                    "(default: read ATH1 from the GWT DSP file)")
    ap.add_argument("--toe-tol", type=float, default=None, help="relative toe tolerance (henry 0.03, wedge 0.10)")
    ap.add_argument("--sherwood", type=float, metavar="SH_REF")
    ap.add_argument("--sh-tol", type=float, default=0.08)
    ap.add_argument("--vsc", action="store_true")
    ap.add_argument("--vsc-tol", type=float, default=0.02)
    a = ap.parse_args()
    if (a.henry is not None or a.wedge is not None) and a.cmax is None:
        ap.error("--henry/--wedge need --cmax = the seawater concentration (the isochlor is 0.5*cmax)")
    ws = a.ws
    tname = a.gwe or a.gwt or "trans"
    heat = a.gwe is not None
    results: list[tuple[str, bool | None, str]] = []   # None = WARN / info

    # 1. termination ---------------------------------------------------------
    sim_lst = read(ws / "mfsim.lst")
    if "Normal termination" not in sim_lst:
        ls = sim_lst.splitlines()
        start = next((i for i, l in enumerate(ls) if "ERROR REPORT" in l.upper()), max(len(ls) - 12, 0))
        print("[FAIL] normal termination\n" + "\n".join(ls[start:start + 14]))
        return 1
    results.append(("normal termination", True, ""))

    # 2. budgets ------------------------------------------------------------
    for name in (a.gwf, tname):
        pd = percent_discrepancies(ws / f"{name}.lst")
        if not pd:
            results.append((f"{name} budget |%diff| <= {a.tol}", "SKIP",
                            f"no budget table in {name}.lst: set OC printrecord BUDGET"))
            continue
        worst = max(pd)
        results.append((f"{name} budget |%diff| <= {a.tol}", worst <= a.tol, f"max={worst:.3g}% over {len(pd)} tables"))

    # 3. bounds -------------------------------------------------------------
    import flopy

    text = "TEMPERATURE" if heat else "CONCENTRATION"
    cobj = flopy.utils.HeadFile(str(ws / f"{tname}.ucn"), text=text)
    call = cobj.get_alldata()
    act = call[np.abs(call) < 1e29]
    if a.cmin is not None and a.cmax is not None:
        slack = 0.01 * max(abs(a.cmax - a.cmin), 1e-12)
        ok = act.min() >= a.cmin - slack and act.max() <= a.cmax + slack
        results.append(("value bounds", ok, f"[{act.min():.4g}, {act.max():.4g}] vs [{a.cmin:g}, {a.cmax:g}]"))

    # 4. wiring -------------------------------------------------------------
    simnam = read(ws / "mfsim.nam")
    models = {tok[2].upper(): (tok[0].upper(), tok[1]) for tok in lines(block(simnam, "models"))}
    exch = [(tok[0].upper(), tok[2].upper(), tok[3].upper()) for tok in lines(block(simnam, "exchanges"))]
    mx = re.search(r"(?im)^\s*MXITER\s+(\d+)", block(simnam, "solutiongroup"))
    if mx and int(mx.group(1)) > 1:
        results.append(("solution-group MXITER = 1", False,
                        f"MXITER {mx.group(1)}: on MF6 6.8.1 this creates solute mass (SKILL.md P13)"))
    gwf_pk = model_packages(ws, models[a.gwf.upper()][1])
    buy = next((p for p in gwf_pk if p[0] == "BUY"), None)
    vsc = next((p for p in gwf_pk if p[0] == "VSC"), None)
    species = []          # (drhodc, crhoref, model, aux)
    denseref = 1000.0
    if buy:
        bt = read(buy[1])
        denseref = float(option_value(bt, "DENSEREF", 1000.0))
        for tok in lines(block(bt, "packagedata")):
            species.append((float(tok[1]), float(tok[2]), tok[3].upper(), tok[4].upper()))
        for _, _, mname, aux in species:
            coupled = any(e[1] == a.gwf.upper() and e[2] == mname for e in exch)
            results.append((f"BUY species model {mname} coupled", mname in models and coupled,
                            "" if coupled else "no GWF6-GWT6/GWE6 exchange: density never updates (P2)"))
        aux_species = {s[3] for s in species}
        for ftype, f, pname in gwf_pk:
            if ftype in ("GHB", "RIV", "DRN"):
                aux = set(aux_names(read(f)))
                ok = "DENSITY" in aux or bool(aux & aux_species)
                results.append((f"{ftype} {pname} boundary density", ok,
                                f"aux {sorted(aux) or 'none'}" + ("" if ok else
                                " -> MF6 uses DENSEREF (fresh) for this boundary; add aux "
                                f"{sorted(aux_species)} or DENSITY (P4)")))
        # heads that vary with depth in one column of a CHD/GHB carrying seawater = SEAWAT-style freshwater-
        # equivalent heads. MF6 BUY expects HYDRAULIC heads: sea level at every depth (P6).
        for ftype, f, pname in gwf_pk:
            if ftype not in ("CHD", "GHB"):
                continue
            cols: dict = {}
            for tok in lines(block(read(f), r"period\s+1")):
                if len(tok) >= 4 and all(t.lstrip("-").isdigit() for t in tok[:3]):
                    cols.setdefault((tok[1], tok[2]), []).append(float(tok[3]))
            spread = max((max(v) - min(v) for v in cols.values() if len(v) > 1), default=0.0)
            if spread > 1e-6:
                results.append((f"{ftype} {pname} head constant with depth", False,
                                f"heads differ by up to {spread:.4g} m within one column: freshwater-equivalent "
                                "heads? MF6 BUY wants the hydraulic head (sea level) at every depth (P6). "
                                "Ignore only if the vertical head gradient is real."))
    # SSM coverage
    tnam = models.get(tname.upper())
    if tnam:
        t_pk = model_packages(ws, tnam[1])
        ssm = next((p for p in t_pk if p[0] == "SSM"), None)
        listed = set()
        if ssm:
            for tok in lines(block(read(ssm[1]), "sources")):
                listed.add(tok[0].upper())
        want = {s[3] for s in species} | {"CONCENTRATION", "TEMPERATURE", "SALT", "SALINITY", "TDS"}
        ncid = {"DISV": 2, "DISU": 1}.get(next((p[0] for p in gwf_pk if p[0] in ("DIS", "DISV", "DISU")), "DIS"), 3)
        for ftype, f, pname in gwf_pk:
            if ftype in ("CHD", "GHB", "RIV", "DRN", "WEL", "RCH", "EVT", "RCHA", "EVTA"):
                aux = set(aux_names(read(f)))
                if aux & want and pname and pname not in listed and may_inject(ftype, f, ncid):
                    results.append((f"SSM lists {pname}", False,
                                    f"{pname} has aux {sorted(aux & want)} but no SSM entry: its inflow enters at 0 (P3)"))
        if listed:
            results.append(("SSM sources", True, ", ".join(sorted(listed))))

    # 5. density consistency -----------------------------------------------
    if species:
        cmin_s, cmax_s = float(act.min()), float(act.max())
        rhos = []
        for c in (cmin_s, cmax_s):
            rhos.append(denseref + sum(d * (c - cr) for d, cr, m, _ in species if m == tname.upper()))
        lo, hi = min(rhos), max(rhos)
        contrast = (hi - lo) / denseref
        ok = 950.0 <= lo and hi <= 1300.0
        results.append(("density range from EOS", ok,
                        f"rho = {lo:.2f}..{hi:.2f} kg/m3 (DENSEREF {denseref:g}, "
                        + ", ".join(f"DRHODC {d:g} CRHOREF {cr:g} on {m}" for d, cr, m, _ in species)
                        + f"), drho/rho0 = {contrast:.4g}"
                        + ("" if ok else " -> not physical: C in mg/L with DRHODC 0.7? (P1)")))
        # a units error (P1) makes BOTH the contrast and the departure from DENSEREF tiny; a uniform brine far
        # from DENSEREF (bench ESP01: 1098 everywhere, DENSEREF 1000, answer correct) has no contrast by design
        dev = max(abs(lo - denseref), abs(hi - denseref)) / denseref
        if contrast < 1e-3 and dev < 1e-3:
            results.append(("density contrast", None, f"drho/rho0 = {contrast:.2g} and |rho - DENSEREF|/DENSEREF = "
                            f"{dev:.2g} < 1e-3 (seawater 0.0245): check DRHODC units vs C (normalized C needs DRHODC "
                            "24.5, mg/L needs 7e-4) (P1)"))
        elif contrast < 1e-3:
            results.append(("density contrast", "INFO", f"drho/rho0 = {contrast:.2g}: density uniform at "
                            f"{0.5 * (lo + hi):.2f} kg/m3 vs DENSEREF {denseref:g} ({dev:.2%}); BUY acts through "
                            "rho / DENSEREF only"))
        rho_f = ws / f"{a.gwf}.rho"
        if rho_f.exists() and rho_f.stat().st_size > 0 and len(species) == 1:
            # BUY computes density from the concentration of the PREVIOUS time step (one-step lag, P11).
            rf = flopy.utils.HeadFile(str(rho_f), text="DENSITY")
            tr = rf.get_times()[-1]
            r = rf.get_data(totim=tr)
            d, cr = species[0][0], species[0][1]
            ct = np.array(cobj.get_times())
            drho = max(contrast * denseref, 1e-12)
            if np.any(np.isclose(ct, tr)):
                c_now = cobj.get_data(totim=float(ct[np.isclose(ct, tr)][0]))
                lag = np.abs(r - (denseref + d * (c_now - cr))).max()
                prev = ct[ct < tr - 1e-9]
                kk = cobj.get_kstpkper()                       # 0-based (kstp, kper) of each saved C record
                i_now = int(np.flatnonzero(np.isclose(ct, tr))[0])
                if len(prev) and not consecutive(kk[i_now - 1], kk[i_now], ws):
                    # C saved every N steps (OC FREQUENCY / LAST): the saved record before the last is not the
                    # previous time step, so the one-step lag cannot be checked from the files
                    results.append((".rho file = EOS(C of previous step)", "SKIP",
                                    f"C is not saved at the step before t = {tr:g} (saved (kstp, kper) "
                                    f"{tuple(int(v) + 1 for v in kk[i_now - 1])} then "
                                    f"{tuple(int(v) + 1 for v in kk[i_now])}, 1-based): save CONCENTRATION ALL to "
                                    "check it"))
                elif len(prev):
                    err = np.abs(r - (denseref + d * (cobj.get_data(totim=float(prev[-1])) - cr))).max()
                    results.append((".rho file = EOS(C of previous step)", err <= 1e-3 * drho,
                                    f"max |rho - EOS(C_prev)| = {err:.3g} kg/m3"))
                results.append(("density lag at the last step", "INFO" if lag > 0.02 * drho else True,
                                 f"max |rho - EOS(C_end)| = {lag:.3g} kg/m3 = {lag / drho:.1%} of drho"
                                 + (" -> C still changing per step; smaller steps or longer run if the answer is a "
                                    "transient one (P11)" if lag > 0.02 * drho else "")))
    elif not vsc:
        results.append(("BUY package", False, "no BUY package in the GWF model: flow ignores density"))

    # grid geometry for the optional checks
    grb = flopy.mf6.utils.MfGrdFile(str(ws / f"{a.gwf}.dis.grb"))
    mg = grb.modelgrid
    xc = np.asarray(mg.xcellcenters)[0]
    c_end = cobj.get_data(totim=cobj.get_times()[-1])

    def toe_x(cbot, level, sea="right"):
        """x (from the model's left edge) where the bottom-layer profile first drops below `level`,
        scanning from the sea side landward; interpolated between cell centres."""
        v = cbot - level
        order = range(len(v) - 1, 0, -1) if sea == "right" else range(len(v) - 1)
        for j in order:
            jn = j - 1 if sea == "right" else j + 1
            if v[j] >= 0 > v[jn]:
                return float(xc[j] + (-v[j]) * (xc[jn] - xc[j]) / (v[jn] - v[j]))
        return float("nan")

    # --henry -------------------------------------------------------------
    if a.henry is not None:
        tol = a.toe_tol or 0.03
        cbot = c_end[-1, 0, :]
        level = 0.5 * a.cmax
        x = toe_x(cbot, level, "right")
        err = abs(x - a.henry) / a.henry
        results.append((f"Henry toe (0.5 isochlor on base) vs {a.henry:g}", err <= tol,
                        f"x_toe = {x:.4f} m, error {err:.2%} (tol {tol:.0%})"))

    # --wedge -------------------------------------------------------------
    if a.wedge is not None:
        q, k, b, x0 = a.wedge
        tol = a.toe_tol or 0.10
        if not species:
            results.append(("wedge", False, "needs BUY"))
        else:
            d, cr = species[0][0], species[0][1]
            cs = a.cmax
            delta = d * (cs - cr) / denseref
            at = a.alpha_t
            if at is None:
                dsp = next((p for p in model_packages(ws, models[tname.upper()][1]) if p[0] == "DSP"), None)
                m = re.search(r"(?ims)ath1\s*\n?\s*CONSTANT\s+([-+0-9.Ee]+)", read(dsp[1])) if dsp else None
                at = float(m.group(1)) if m else 0.0
            dstar = delta * (1.0 - (at / b) ** (1.0 / 6.0)) if at > 0 else delta
            glover = delta * k * b * b / (2 * q) - q / (2 * delta * k)
            pc = dstar * k * b * b / (2 * q) - q / (2 * dstar * k)
            cbot = c_end[-1, 0, :]
            x = toe_x(cbot, 0.5 * cs, "left") - x0       # sea on the LEFT (template layout); x landward of coast
            err = abs(x - pc) / pc
            results.append(("wedge toe vs Glover + Pool-Carrera", err <= tol,
                            f"x_toe = {x:.2f} m landward of the coast; corrected Glover {pc:.2f} m "
                            f"(delta* = {dstar:.4g}, alpha_T/B = {at / b:.2g}); error {err:.1%} (tol {tol:.0%}); "
                            f"sharp Glover {glover:.2f} m ({(x - glover) / glover:+.1%})"))
            # Ghyben-Herzberg from the simulated head in the top layer at the middle of the wedge
            hds = flopy.utils.HeadFile(str(ws / f"{a.gwf}.hds")).get_data()
            zc = np.asarray(mg.zcellcenters)[:, 0, :]
            xm = x0 + 0.5 * x
            j = int(np.argmin(np.abs(xc - xm)))
            col = c_end[:, 0, j]
            kk = np.where(col >= 0.5 * cs)[0]
            if len(kk):
                k0 = kk[0]
                z_iso = zc[k0, j] if k0 == 0 else np.interp(0.5 * cs, [col[k0 - 1], col[k0]], [zc[k0 - 1, j], zc[k0, j]])
                gh = hds[0, 0, j] / delta
                gl = np.sqrt(2 * q * (xc[j] - x0) / (dstar * k) + (q / (dstar * k)) ** 2)
                results.append(("wedge interface depth", "INFO",
                                f"at x = {xc[j] - x0:.1f} m: 0.5-isochlor depth {-z_iso:.2f} m; Glover+PC {gl:.2f} m; "
                                f"Ghyben-Herzberg h/delta = {gh:.2f} m (h = {hds[0, 0, j]:.4f} m)"))

    # --sherwood ------------------------------------------------------------
    if a.sherwood is not None:
        t_pk = model_packages(ws, models[tname.upper()][1])
        cnc = next((p for p in t_pk if p[0] == "CNC"), None)
        mst = next((p for p in t_pk if p[0] == "MST"), None)
        dsp = next((p for p in t_pk if p[0] == "DSP"), None)
        n = float(re.search(r"(?ims)porosity\s*\n?\s*CONSTANT\s+([-+0-9.Ee]+)", read(mst[1])).group(1))
        dm = float(re.search(r"(?ims)diffc\s*\n?\s*CONSTANT\s+([-+0-9.Ee]+)", read(dsp[1])).group(1))
        rows = lines(block(read(cnc[1]), r"period\s+1"))
        lays = sorted({int(r[0]) for r in rows})
        vals = [float(r[-1]) for r in rows]
        zc = np.asarray(mg.zcellcenters)[:, 0, 0]
        h = abs(zc[lays[0] - 1] - zc[lays[-1] - 1])
        area = float(np.sum(mg.delr) * np.sum(mg.delc))
        ref = n * dm * (max(vals) - min(vals)) * area / h
        pname = cnc[2] or "CNC"
        rate = abs(last_rate(ws / f"{tname}.lst", pname)) / 2.0   # in (top) = out (bottom) at steady state
        tl = read(ws / f"{tname}.lst")
        blk = re.split(r"\n\s*(?=\S+ BUDGET FOR ENTIRE MODEL)", tl)[-1]
        rin = [float(x) for x in re.findall(rf"CNC\s*=\s*[-+0-9.Ee]+\s+CNC\s*=\s*([-+0-9.Ee]+)\s+{re.escape(pname)}", blk)]
        rate = rin[0] if rin else rate
        sh = rate / ref
        err = abs(sh - a.sherwood) / a.sherwood
        results.append((f"Sherwood number vs {a.sherwood:g}", err <= a.sh_tol,
                        f"Sh = {sh:.4f} (CNC in {rate:.5g}, diffusive {ref:.5g}; n={n:g}, diffc={dm:g}, H={h:g}); "
                        f"error {err:.1%} (tol {a.sh_tol:.0%})"))

    # --vsc ---------------------------------------------------------------
    if a.vsc:
        if not vsc:
            results.append(("VSC", False, "no VSC package"))
        else:
            vt = read(vsc[1])
            viscref = float(option_value(vt, "VISCREF", 1.0))
            nonlin = (option_value(vt, "THERMAL_FORMULATION", "LINEAR") or "").upper() == "NONLINEAR"
            a2 = float(option_value(vt, "THERMAL_A2", 10.0))
            a3 = float(option_value(vt, "THERMAL_A3", 248.37))
            a4 = float(option_value(vt, "THERMAL_A4", 133.15))
            pdv = lines(block(vt, "packagedata"))[0]
            dvdc, cref = float(pdv[1]), float(pdv[2])

            def mu(t):
                if nonlin:
                    return viscref * a2 ** (a3 * (cref - t) / ((t + a4) * (cref + a4)))
                return viscref + dvdc * (t - cref)

            npf = next(p for p in gwf_pk if p[0] == "NPF")
            kval = float(re.search(r"(?ims)^\s*k\s*\n\s*CONSTANT\s+([-+0-9.Ee]+)", read(npf[1])).group(1))
            chd = next(p for p in gwf_pk if p[0] == "CHD")
            rows = lines(block(read(chd[1]), r"period\s+1"))
            (j0, h0), (j1, h1) = sorted((int(r[2]) - 1, float(r[3])) for r in rows)
            delr = np.asarray(mg.delr)
            area = float(mg.delc[0] * (mg.top[0, 0] - mg.botm[0, 0, 0]))
            cbc = flopy.utils.CellBudgetFile(str(ws / f"{a.gwf}.cbc"))
            worst, first, last = 0.0, None, None
            for t in cbc.get_times():
                q = cbc.get_data(text="CHD", totim=t)[0]
                qin = float(q["q"][q["q"] > 0].sum())
                tt = cobj.get_data(totim=t)[0, 0, :]
                w = np.ones(j1 - j0 + 1); w[0] = w[-1] = 0.5
                r = np.sum(w * delr[j0:j1 + 1] * mu(tt[j0:j1 + 1]) / (kval * viscref * area))
                qa = abs(h0 - h1) / r
                worst = max(worst, abs(qin - qa) / qa)
                q_ref = abs(h0 - h1) / np.sum(w * delr[j0:j1 + 1] / (kval * area))
                first = first or (t, qin, q_ref)
                last = (t, qin, q_ref)
            results.append(("VSC flow vs series resistance of mu(T)", worst <= a.vsc_tol,
                            f"max rel. error {worst:.2%} (tol {a.vsc_tol:.0%}); Q/Q(mu=viscref): "
                            f"t={first[0]:g} d {first[1] / first[2]:.3f}, t={last[0]:g} d {last[1] / last[2]:.3f}"))

    nfail = 0
    for name, ok, info in results:
        if ok in ("SKIP", "INFO"):
            print(f"[{ok}] {name} {info}")
            continue
        tag = "WARN" if ok is None else ("PASS" if bool(ok) else "FAIL")
        nfail += ok is not None and not bool(ok)
        print(f"[{tag}] {name} {info}")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())

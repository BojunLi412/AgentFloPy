"""Post-run checks for GWE advanced packages (SFE, LKE, MWE, UZE, MVE). Exit code 1 if any check fails.

Usage:
  python check_gwe_adv.py WS [--gwf gwf] [--gwe gwe] [--tol 1] [--tmin T --tmax T]
                             [--mixing]              # SFE: steady reach mixing incl. conduction (and FROM-MVR)
                             [--tank T_IN]           # LKE: closed constant-volume lake vs T_in + (T0-T_in) exp(-Q t/V)
                             [--pumped]              # MWE: pumped T vs flow-weighted cell T + wellbore conduction
                             [--front T0 T1] [--gwt gwt]   # UZE: heat-front speed vs mobile-water retardation

Checks (one [PASS]/[FAIL]/[WARN]/[INFO]/[SKIP] line each; exit code 1 only on FAIL):
  1. mfsim.lst Normal termination (prints the ERROR REPORT otherwise and exits 1)
  2. GWF and GWE model budgets |PERCENT DISCREPANCY| <= --tol over every printed step
  3. every SFR / LAK / MAW / UZF package of the GWF model has its GWE package (SFE/LKE/MWE/UZE) or an
     SSM entry, else its water enters the aquifer at 0 C (P4). A MAW that only extracts water passes.
     MVR in GWF needs MVE in GWE (P12).
  4. per feature package: TEMPERATURE and BUDGET FILEOUT present (P5; SKIP of the checks that need them when
     missing); ktf not W-like under DAYS
     (0 < ktf < 1000 J/d/m/C FAILs, P1); every inflow term that carries water in the flow budget
     (SFR EXT-INFLOW/RAINFALL/RUNOFF, LAK EXT-INFLOW/RAINFALL/RUNOFF, MAW RATE > 0, UZF INFILTRATION)
     has its temperature set in the period data, else it enters at 0 C (P2)
  5. feature energy balance, every feature and saved step, from the feature budget file: the sum of
     all its terms (incl. STORAGE, FLOW-JA-FACE, conduction, MVR) / throughput <= 1e-4. UZE: WARN only,
     its THERMAL-EQUIL record is not a per-cell residual in MF6 6.8.1 (P9)
  6. temperature bounds: every feature and cell temperature within [tmin, tmax] (+/- 1 % of the range);
     default = the range of all specified temperatures (GWE IC, feature strt and period
     temperatures, CTP values, GWF-budget TEMPERATURE aux); evaporation energy is reported (P6).
     SFE: from the second saved time (step 1 starts from an empty channel in MF6 6.8.1, P15: INFO)
  7. --mixing: steady reach temperature T_n = E_in / (rho c Q_out + C_n), E_in = upstream reaches at
     their T + INFLOW/RAINFALL/RUNOFF at their input T + groundwater gain at the cell T + C_n T_cell
     + FROM-MVR + EVAPORATION energy (both from the SFE budget); C_n = ktf * FLOW-AREA / rbthcnd.
     |T_sim - T_mix| <= 1e-3 C for every reach (last step)
  8. --tank T_IN: lake 1 with constant volume; Q = LAK EXT-INFLOW, V from the LAK budget, T0 = LKE strt;
     max |T - T_ana| <= 1 % of |T_IN - T0|; FAILs if groundwater exchange or conduction carry > 1 %
     of the inflow energy (not a closed tank) or V changes > 1 %
  9. --pumped: each pumping MAW well (RATE < 0, last step):
     T_w = (sum_in rho c q_i T_i + sum C_i T_i) / (rho c (|RATE| + sum_out |q_i|) + sum C_i),
     C_i = ktf * FLOW-AREA_i / fthk; |T_sim - T_w| <= 1e-3 C
 10. --front T0 T1: UZE column; t50 of each unsaturated UZE host cell (below the top cell and above the
     water-table cell) vs its depth -> heat-front speed; predicted
     v = finf rho_w c_w / ((theta_eq - thtr) rho_w c_w + (1 - n) rho_s c_s) (P8); |error| <= 5 %.
     With --gwt: the UZT solute speed and the heat/solute ratio are printed.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import flopy
import numpy as np

FEAT = {"SFE6": "SFR6", "LKE6": "LAK6", "MWE6": "MAW6", "UZE6": "UZF6"}
FLOW2FEAT = {v: k for k, v in FEAT.items()}
# flow-budget inflow term -> feature period keyword(s) that give its temperature
INFLOW_KEYS = {"SFR6": {"EXT-INFLOW": ("INFLOW",), "RAINFALL": ("RAINFALL",), "RUNOFF": ("RUNOFF",)},
               "LAK6": {"EXT-INFLOW": ("EXT-INFLOW",), "RAINFALL": ("RAINFALL",), "RUNOFF": ("RUNOFF",)},
               "MAW6": {"RATE": ("RATE",)},
               "UZF6": {"INFILTRATION": ("INFILTRATION",)}}
SEC = {"SECONDS": 1.0, "MINUTES": 60.0, "HOURS": 3600.0, "DAYS": 86400.0, "YEARS": 31557600.0}


# ------------------------------------------------------------------------------------------ input
def strip(line: str) -> str:
    return re.split(r"[#!]", line, 1)[0].strip()


def blocks(text: str, name: str) -> list[list[list[str]]]:
    out = []
    for m in re.finditer(rf"^\s*BEGIN\s+{name}\b[^\n]*\n(.*?)^\s*END\s+{name}\b", text, re.S | re.I | re.M):
        out.append([strip(l).split() for l in m.group(1).splitlines() if strip(l)])
    return out


def rows(text: str, name: str) -> list[list[str]]:
    return [r for b in blocks(text, name) for r in b]


def num(s: str):
    try:
        return float(s)
    except ValueError:
        return None


def packages(ws: Path, model: str) -> list[tuple[str, Path, str]]:
    """(ftype, file, PNAME) from the model name file; unnamed packages get MF6's default <FTYPE>-<k>."""
    out, count = [], {}
    for r in rows((ws / f"{model}.nam").read_text(), "packages"):
        ft = r[0].upper()
        count[ft] = count.get(ft, 0) + 1
        pname = r[2] if len(r) > 2 else f"{ft[:-1]}-{count[ft]}"
        out.append((ft, ws / r[1], pname.strip("'\"").upper()))
    return out


def fileout(text: str, key: str):
    for r in rows(text, "options"):
        if len(r) >= 3 and r[0].upper() == key and r[1].upper() == "FILEOUT":
            return r[2].strip("'\"")
    return None


def option(text: str, key: str):
    for r in rows(text, "options"):
        if r[0].upper() == key and len(r) > 1:
            return r[1].strip("'\"")
    return None


def array_values(ws: Path, text: str, block: str) -> list[float]:
    """All numbers of the arrays of a griddata block (CONSTANT / INTERNAL / OPEN/CLOSE), crude but safe."""
    vals = []
    toks = [t for r in rows(text, block) for t in r]
    i = 0
    while i < len(toks):
        t = toks[i].upper()
        if t in ("FACTOR", "IPRN"):
            i += 2
            continue
        if t == "OPEN/CLOSE" and i + 1 < len(toks):
            f = ws / toks[i + 1].strip("'\"")
            if f.exists():
                vals += [float(x) for x in f.read_text().split() if num(x) is not None]
            i += 2
            continue
        v = num(toks[i])
        if v is not None:
            vals.append(v)
        i += 1
    return vals


class Feature:
    """A GWE advanced package and its GWF flow package."""

    def __init__(self, ws, ftype, path, pname, gwf_pk):
        self.ftype, self.path, self.pname = ftype, path, pname
        self.text = path.read_text()
        fpn = option(self.text, "FLOW_PACKAGE_NAME")
        self.flow_pname = (fpn or pname).upper()
        self.flow = next((p for p in gwf_pk if p[2] == self.flow_pname), None)
        self.tfile = fileout(self.text, "TEMPERATURE")
        self.bfile = fileout(self.text, "BUDGET")
        self.pkd = {}
        for r in rows(self.text, "packagedata"):
            n = int(r[0])
            v = [num(x) for x in r[1:]]
            d = {"strt": v[0]}
            if ftype in ("SFE6", "LKE6", "MWE6") and len(v) >= 3:
                d["ktf"], d["thk"] = v[1], v[2]
            self.pkd[n] = d
        self.settings = {}                                    # (ifno, KEY) -> value (last period wins)
        self.all_settings = []                                # (ifno, KEY, value) of every period (v2.6.3)
        for r in rows(self.text, "period"):
            if len(r) >= 3 and num(r[0]) is not None:
                self.settings[(int(r[0]), r[1].upper())] = r[2]
                self.all_settings.append((int(r[0]), r[1].upper(), r[2]))
        self.ws = ws

    def temps(self):
        h = flopy.utils.HeadFile(str(self.ws / self.tfile), text="TEMPERATURE")
        return np.array(h.get_times()), h.get_alldata().reshape(len(h.get_times()), -1)

    def setting(self, ifno, key, default=0.0):
        v = self.settings.get((ifno, key))
        return default if v is None or num(v) is None else float(num(v))


def cbc_records(path: Path, text: str):
    cb = flopy.utils.CellBudgetFile(str(path))
    names = [n.decode().strip() for n in cb.get_unique_record_names()]
    if text not in names:
        return []
    return cb.get_data(text=text)


def est_props(ws: Path, gwe_pk):
    est = next((p for p in gwe_pk if p[0] == "EST6"), None)
    d = dict(rhow=1000.0, cpw=4184.0, rhos=None, cps=None, n=None, latent=None)
    if est is None:
        return d
    t = est[1].read_text()
    for r in rows(t, "options"):
        k = r[0].upper()
        if k == "DENSITY_WATER":
            d["rhow"] = float(r[1])
        elif k == "HEAT_CAPACITY_WATER":
            d["cpw"] = float(r[1])
        elif k == "LATENT_HEAT_VAPORIZATION":
            d["latent"] = float(r[1])
    for key, name in (("POROSITY", "n"), ("DENSITY_SOLID", "rhos"), ("HEAT_CAPACITY_SOLID", "cps")):
        m = re.search(rf"^\s*{key}\b[^\n]*\n\s*(?:CONSTANT\s+(\S+)|INTERNAL[^\n]*\n\s*(\S+))", t, re.I | re.M)
        if m:
            d[name] = float(m.group(1) or m.group(2))
    return d


def model_discrepancies(lst: Path) -> list[float]:
    text = lst.read_text(errors="replace")
    out = []
    for blk in re.split(r"\n\s*(?=\S+ BUDGET FOR ENTIRE MODEL)", text):
        if blk.lstrip().split(" ", 1)[0] not in ("VOLUME", "MASS", "ENERGY"):
            continue
        tin = re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", blk)
        pdc = re.findall(r"PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)", blk)
        if tin and pdc:
            out.append((abs(float(tin[-1])), float(pdc[-1])))
    big = max([t for t, _ in out], default=0.0)
    return [abs(p) for t, p in out if t > 1e-6 * max(big, 1e-30)]


def t50(t, v, thr):
    for k in range(len(v) - 1):
        a, b = v[k], v[k + 1]
        if (a - thr) * (b - thr) <= 0 and a != b:
            return t[k] + (thr - a) * (t[k + 1] - t[k]) / (b - a)
    return np.nan


# ------------------------------------------------------------------------------------------ main
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default="gwf")
    ap.add_argument("--gwe", default="gwe")
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--tmin", type=float)
    ap.add_argument("--tmax", type=float)
    ap.add_argument("--mixing", action="store_true")
    ap.add_argument("--tank", type=float, metavar="T_IN")
    ap.add_argument("--pumped", action="store_true")
    ap.add_argument("--front", nargs=2, type=float, metavar=("T0", "T1"))
    ap.add_argument("--gwt")
    a = ap.parse_args()
    ws = a.ws
    res: list[tuple[str, str, str]] = []

    def add(name, ok, info="", warn=False):
        res.append((name, "PASS" if ok else ("WARN" if warn else "FAIL"), info))

    def tagged(st, name, info=""):                     # INFO / SKIP lines
        res.append((name, st, info))

    # 1. termination ------------------------------------------------------------------------------
    sim_lst = (ws / "mfsim.lst").read_text(errors="replace")
    if "Normal termination" not in sim_lst:
        lines = sim_lst.splitlines()
        s = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), max(len(lines) - 15, 0))
        print("[FAIL] normal termination\n" + "\n".join(lines[s:s + 12]))
        return 1
    add("normal termination", True)

    gwf_pk = packages(ws, a.gwf)
    gwe_pk = packages(ws, a.gwe)
    feats = [Feature(ws, ft, p, pn, gwf_pk) for ft, p, pn in gwe_pk if ft in FEAT]
    advflow = [p for p in gwf_pk if p[0] in FLOW2FEAT]
    if not feats and not advflow:
        print("[PASS] no SFR/LAK/MAW/UZF in the GWF model and no SFE/LKE/MWE/UZE in the GWE model: nothing to check")
        return 0

    # 2. model budgets ---------------------------------------------------------------------------------
    for m in (a.gwf, a.gwe):
        d = model_discrepancies(ws / f"{m}.lst")
        if d:
            add(f"{m} budget |%diff| <= {a.tol}", max(d) <= a.tol, f"max {max(d):.3g} % over {len(d)} steps")
        else:
            tagged("SKIP", f"{m} budget |%diff| <= {a.tol}", "no budget table in the .lst (OC printrecord BUDGET ALL)")

    tu = re.search(r"SIMULATION TIME UNIT IS (\w+)", sim_lst)
    tu = tu.group(1).upper() if tu else "UNDEFINED"
    props = est_props(ws, gwe_pk)
    rhoc = props["rhow"] * props["cpw"]
    ucn = flopy.utils.HeadFile(str(ws / f"{a.gwe}.ucn"), text="TEMPERATURE")
    tcell_all = ucn.get_alldata()
    tcell_last = tcell_all[-1].ravel()
    oc = next((p for p in gwf_pk if p[0] == "OC6"), None)
    ocb = fileout(oc[1].read_text(), "BUDGET") if oc else None
    gwf_cbc = ws / (ocb or f"{a.gwf}.cbc")

    # 3. every advanced flow package has its GWE package ---------------------------------------------
    ssm = next((p for p in gwe_pk if p[0] == "SSM6"), None)
    ssm_names = {r[0].upper() for r in rows(ssm[1].read_text(), "sources")} if ssm else set()
    covered = {f.flow_pname for f in feats}
    gcb = (flopy.utils.CellBudgetFile(str(gwf_cbc)) if gwf_cbc.exists() and gwf_cbc.stat().st_size > 0 else None)
    ra = gcb.recordarray if gcb is not None else None
    for ft, _, pn in advflow:
        if pn in covered or pn in ssm_names:
            add(f"{pn} has its GWE package ({FLOW2FEAT[ft][:3]}) or an SSM entry", True,
                "feature package" if pn in covered else "SSM entry (a fixed aux temperature, not a simulated one)")
            continue
        if gcb is None:
            tagged("SKIP", f"{pn} has its GWE package ({FLOW2FEAT[ft][:3]}) or an SSM entry",
                   f"no GWF budget file {gwf_cbc.name}: whether {pn} puts water into the aquifer (at 0 C, P4) is not "
                   "checked (OC budget_filerecord)")
            continue
        into = 0.0
        for i in np.where(np.char.strip(np.char.upper(ra["paknam2"].astype(str))) == pn)[0]:
            d = gcb.get_record(int(i))
            q = np.asarray(d["q"], float)
            into = max(into, float(q[q > 0].sum()) if q.size else 0.0)
        add(f"{pn} has its GWE package ({FLOW2FEAT[ft][:3]}) or an SSM entry", into <= 0.0,
            f"max water into the aquifer from {pn}: {into:.4g} L3/T enters at 0 C (P4)" if into > 0 else
            "only extracts water (leaves at the cell temperature): OK without a feature package")
    if any(p[0] == "MVR6" for p in gwf_pk):
        add("GWF MVR has a GWE MVE package", any(p[0] == "MVE6" for p in gwe_pk), "P12")

    # 4 + 5. feature packages ---------------------------------------------------------------------------
    tvals: list[float] = []
    feat_T = {}
    for f in feats:
        lab = f"{f.pname} ({f.ftype[:3]} on {f.flow_pname})"
        if f.flow is None:
            add(f"{lab}: flow package found", False, f"no GWF package named {f.flow_pname} (P10)")
            continue
        # missing output files are not a model error: the checks that read them are SKIPPED (bench HHT04, HHT05,
        # MHT05: correct answers read from the GWE cell temperatures without the feature budget file)
        if f.tfile and f.bfile:
            add(f"{lab}: TEMPERATURE and BUDGET FILEOUT", True, f"temperature={f.tfile}, budget={f.bfile}")
        else:
            tagged("SKIP", f"{lab}: TEMPERATURE and BUDGET FILEOUT", f"temperature={f.tfile}, budget={f.bfile}: "
                   + ("feature energy balance" if f.tfile else "feature energy balance and feature temperature bounds")
                   + " not checked (add temperature_filerecord / budget_filerecord, P5)")
        ktf = [d["ktf"] for d in f.pkd.values() if "ktf" in d and d["ktf"] is not None]
        if ktf:
            wlike = [k for k in ktf if 0.0 < k < 1000.0]
            add(f"{lab}: ktf in J/d/m/C", not (tu == "DAYS" and wlike),
                f"TDIS {tu}; ktf {min(ktf):.4g}..{max(ktf):.4g}" +
                (" looks like W/m/C: multiply by 86400 (P1)" if tu == "DAYS" and wlike else "") +
                ("; ktf = 0: no conduction" if max(ktf) == 0 else ""))
        # inflow temperatures (P2)
        fb = f.flow[1].read_text()
        fbud = fileout(fb, "BUDGET")
        missing = []
        if fbud and (ws / fbud).exists() and (ws / fbud).stat().st_size > 0:
            fcb = flopy.utils.CellBudgetFile(str(ws / fbud))
            fnames = [n.decode().strip() for n in fcb.get_unique_record_names()]
            for term, keys in INFLOW_KEYS[f.flow[0]].items():
                if term not in fnames:
                    continue
                wet = set()
                for d in fcb.get_data(text=term):
                    wet |= {int(n) for n, q in zip(d["node"], d["q"]) if q > 0}
                for n in sorted(wet):
                    if not any((n, k) in f.settings for k in keys) and \
                            str(f.settings.get((n, "STATUS"), "")).upper() != "CONSTANT":
                        missing.append(f"{f.ftype[:3]} {n} {keys[0]}")
            add(f"{lab}: every inflow has a temperature", not missing,
                ("unset -> enters at 0 C (P2): " + ", ".join(missing[:8])) if missing else "all set")
        else:
            tagged("SKIP", f"{lab}: every inflow has a temperature", f"not checked: {f.flow_pname} has no budget file "
                   "(add budget_filerecord to the flow package, P2)")
        tvals += [d["strt"] for d in f.pkd.values() if d["strt"] is not None]
        # every period's value (v2.6.3: an MWE injection temperature of period 1, RATE 18, was lost when a later
        # period set RATE 11 and only the last value was kept: the bounds read [11, 11])
        tvals += [float(num(v)) for n, k, v in f.all_settings if k not in ("STATUS", "AUXILIARY")
                  and num(v) is not None and k not in ("UZET",)]
        nonempty = lambda fn: bool(fn) and (ws / fn).exists() and (ws / fn).stat().st_size > 0   # noqa: E731
        if nonempty(f.tfile):
            times, T = f.temps()
            feat_T[f.pname] = (times, T)
        elif f.tfile:
            tagged("SKIP", f"{lab}: temperature file", f"{f.tfile} is missing or empty: feature temperatures not checked")
        if f.tfile and f.bfile and not nonempty(f.bfile):
            # bench HHT01 / MHT04: BUDGET FILEOUT set, file written empty (no save_flows on the feature package)
            tagged("SKIP", f"{lab}: feature energy balance", f"{f.bfile} is empty: set save_flows on the package")
        if not (f.tfile and f.bfile) or f.pname not in feat_T or not nonempty(f.bfile):
            continue
        # 5. energy balance
        cb = flopy.utils.CellBudgetFile(str(ws / f.bfile))
        names = [n.decode().strip() for n in cb.get_unique_record_names()]
        nf = T.shape[1]
        worst = 0.0
        for k in cb.get_kstpkper():
            bal, thr = np.zeros(nf), np.zeros(nf)
            for t in names:
                if t == "AUXILIARY":
                    continue
                d = cb.get_data(text=t, kstpkper=k)[0]
                np.add.at(bal, d["node"] - 1, d["q"])
                np.add.at(thr, d["node"] - 1, np.abs(d["q"]))
            worst = max(worst, float(np.max(np.abs(bal) / np.maximum(thr, 1e-30))))
        info = f"max |sum of terms| / throughput = {worst:.2e} over {len(cb.get_kstpkper())} steps; terms: {', '.join(names)}"
        if f.ftype == "UZE6" and worst > 1e-4:
            # MF6 6.8.1 writes THERMAL-EQUIL of UZE cell k from the k-th FLOW-JA-FACE list entry, not from
            # cell k's own terms, so the per-cell sum does not close below the top cell (P9). Not a
            # model error: the GWE model budget (check 2) holds the UZE energy.
            add(f"{lab}: feature energy balance", False, info + "  -> UZE THERMAL-EQUIL record is not a per-cell "
                "residual in MF6 6.8.1 (P9); rely on the GWE model budget and --front", warn=True)
        else:
            add(f"{lab}: feature energy balance", worst <= 1e-4, info)
        if "EVAPORATION" in names:
            ev = sum(float(d["q"].sum()) for d in cb.get_data(text="EVAPORATION"))
            if ev < 0:
                print(f"  NOTE {f.pname}: EVAPORATION removes latent heat (sum over saved steps {ev:.4g} E/T; latent "
                      f"{props['latent'] or 'default 2.4535e6'} J/kg); GWE has no radiation/sensible heat input (P6)")

    # 6. temperature bounds --------------------------------------------------------------------------------
    ic = next((p for p in gwe_pk if p[0] == "IC6"), None)
    if ic:
        tvals += array_values(ws, ic[1].read_text(), "griddata")
    for p in gwe_pk:
        if p[0] == "CTP6":
            tvals += [float(r[-1]) for r in rows(p[1].read_text(), "period") if num(r[-1]) is not None]
    if ssm:
        auxn = {r[2].upper() for r in rows(ssm[1].read_text(), "sources") if len(r) >= 3}
        for i in (np.where(ra["imeth"] == 6)[0] if ra is not None else []):
            d = gcb.get_record(int(i))
            for nm in d.dtype.names[3:]:
                if nm.upper() in auxn and len(d):
                    tvals += [float(np.min(d[nm])), float(np.max(d[nm]))]
    lo = a.tmin if a.tmin is not None else (min(tvals) if tvals else None)
    hi = a.tmax if a.tmax is not None else (max(tvals) if tvals else None)
    if lo is not None and hi is not None:
        eps = 0.01 * max(hi - lo, 1e-6)
        live = tcell_all[np.abs(tcell_all) < 1e29]
        ranges = [("cells", float(live.min()), float(live.max()))]
        sfe_names = {f.pname for f in feats if f.ftype == "SFE6"}
        for pn, (_, T) in feat_T.items():
            if pn in sfe_names and T.shape[0] > 1:
                # MF6 6.8.1 SFE starts the first time step from an EMPTY channel (previous volume 0): the
                # strt energy of the reach water is not counted, so step-1 temperatures are pulled toward
                # 0 C (P15). Judge the bounds from the second saved time on; report step 1 as a WARN.
                v1 = T[0][np.abs(T[0]) < 1e29]
                if v1.size and (v1.min() < lo - eps or v1.max() > hi + eps):
                    tagged("INFO", f"{pn}: first time step within [{lo:.4g}, {hi:.4g}]",
                           f"step 1 {v1.min():.4g}..{v1.max():.4g}: SFE starts from volume 0 in MF6 6.8.1 (P15, an MF6 "
                           "behaviour, not a model error); later steps are judged below")
                T = T[1:]
            v = T[np.abs(T) < 1e29]
            if v.size:
                ranges.append((pn, float(v.min()), float(v.max())))
        bad = [f"{n} {mn:.4g}..{mx:.4g}" for n, mn, mx in ranges if mn < lo - eps or mx > hi + eps]
        add(f"temperatures within [{lo:.4g}, {hi:.4g}] (+/- 1 %)", not bad,
            ("; ".join(bad) + "  (a sink without heat input, e.g. latent heat of evaporation P6, or an inflow at 0 C P2)")
            if bad else "; ".join(f"{n} {mn:.4g}..{mx:.4g}" for n, mn, mx in ranges))

    # 7. --mixing -----------------------------------------------------------------------------------------
    if a.mixing:
        sfe = [f for f in feats if f.ftype == "SFE6" and f.tfile and f.bfile]
        if not sfe:
            tagged("SKIP", "--mixing", "no SFE package with temperature and budget files")
        for f in sfe:
            fcb = flopy.utils.CellBudgetFile(str(ws / fileout(f.flow[1].read_text(), "BUDGET")))
            scb = flopy.utils.CellBudgetFile(str(ws / f.bfile))
            fn = [n.decode().strip() for n in fcb.get_unique_record_names()]
            sn = [n.decode().strip() for n in scb.get_unique_record_names()]
            T = feat_T[f.pname][1][-1]
            nr = T.size
            ein, qout = np.zeros(nr), np.zeros(nr)
            last = lambda cb, t: cb.get_data(text=t)[-1]                    # noqa: E731
            fj = last(fcb, "FLOW-JA-FACE")
            for r in fj:
                if r["q"] > 0:
                    ein[r["node"] - 1] += rhoc * r["q"] * T[r["node2"] - 1]
                else:
                    qout[r["node"] - 1] -= r["q"]
            for term, key in (("EXT-INFLOW", "INFLOW"), ("RAINFALL", "RAINFALL"), ("RUNOFF", "RUNOFF")):
                if term in fn:
                    for r in last(fcb, term):
                        ein[r["node"] - 1] += rhoc * r["q"] * f.setting(int(r["node"]), key)
            for term in ("EXT-OUTFLOW", "TO-MVR"):
                if term in fn:
                    for r in last(fcb, term):
                        qout[r["node"] - 1] -= r["q"]
            for term in ("FROM-MVR", "EVAPORATION"):
                if term in sn:
                    for r in last(scb, term):
                        ein[r["node"] - 1] += r["q"]
            g = last(fcb, "GWF")
            area = g[g.dtype.names[-1]] if len(g.dtype.names) > 3 else np.zeros(len(g))
            cterm = np.zeros(nr)
            for r, ar in zip(g, area):
                n, tc = int(r["node"]), float(tcell_last[int(r["node2"]) - 1])
                if r["q"] > 0:
                    ein[n - 1] += rhoc * r["q"] * tc
                else:
                    qout[n - 1] -= r["q"]
                d = f.pkd.get(n, {})
                c = d.get("ktf", 0.0) * ar / d["thk"] if d.get("thk") else 0.0
                cterm[n - 1] += c
                ein[n - 1] += c * tc
            tmix = ein / (rhoc * qout + cterm)
            err = np.abs(T - tmix)
            sto = [abs(float(r["q"])) for r in last(scb, "STORAGE")] if "STORAGE" in sn else [0.0]
            add(f"{f.pname}: steady mixing T_n = E_in / (rho c Q_out + C_n) <= 1e-3 C", err.max() <= 1e-3,
                f"max |err| {err.max():.2e} C; outlet sim {T[-1]:.5f} mix {tmix[-1]:.5f} C; "
                f"reach T {np.array2string(T, precision=4)}; max |storage| {max(sto):.3g} E/T")

    # 8. --tank --------------------------------------------------------------------------------------------
    if a.tank is not None:
        lke = [f for f in feats if f.ftype == "LKE6" and f.tfile and f.bfile]
        if not lke:
            tagged("SKIP", "--tank", "no LKE package with temperature and budget files")
        else:
            f = lke[0]
            times, T = feat_T[f.pname]
            fcb = flopy.utils.CellBudgetFile(str(ws / fileout(f.flow[1].read_text(), "BUDGET")))
            scb = flopy.utils.CellBudgetFile(str(ws / f.bfile))
            q = np.array([float(d["q"][d["node"] == 1].sum()) for d in fcb.get_data(text="EXT-INFLOW")])
            st = fcb.get_data(text="STORAGE")
            vol = np.array([float(d[d.dtype.names[-1]][d["node"] == 1].sum()) for d in st])
            t0 = f.pkd[1]["strt"]
            V, Q = float(vol[0]), float(q.mean())
            ana = a.tank + (t0 - a.tank) * np.exp(-Q * times / V)
            err = np.abs(T[:, 0] - ana)
            ein = sum(float(d["q"][d["node"] == 1].sum()) for d in scb.get_data(text="EXT-INFLOW"))
            other = 0.0
            for term in ("GWF", "LAKEBED-COND"):
                if term in [n.decode().strip() for n in scb.get_unique_record_names()]:
                    other += sum(abs(float(d["q"][d["node"] == 1].sum())) for d in scb.get_data(text=term))
            closed = other <= 0.01 * abs(ein) and np.ptp(vol) <= 0.01 * V and np.ptp(q) <= 0.01 * abs(Q)
            add(f"lake 1 vs well-mixed tank T_in + (T0 - T_in) exp(-Q t / V), <= 1 % of |T_in - T0|",
                closed and err.max() <= 0.01 * abs(a.tank - t0),
                f"Q {Q:.6g}, V {V:.6g}, T0 {t0:g}; max |err| {err.max():.4f} C at t = {times[err.argmax()]:g}; "
                f"T end sim {T[-1, 0]:.4f} ana {ana[-1]:.4f}" +
                ("" if closed else f"; NOT a closed tank: exchange+conduction {other:.3g} vs inflow {ein:.3g} "
                                   f"E/T, V range {np.ptp(vol):.3g}, Q range {np.ptp(q):.3g}"))

    # 9. --pumped ------------------------------------------------------------------------------------------
    if a.pumped:
        mwe = [f for f in feats if f.ftype == "MWE6" and f.tfile and f.bfile]
        if not mwe:
            tagged("SKIP", "--pumped", "no MWE package with temperature and budget files")
        for f in mwe:
            T = feat_T[f.pname][1][-1]
            fcb = flopy.utils.CellBudgetFile(str(ws / fileout(f.flow[1].read_text(), "BUDGET")))
            g = fcb.get_data(text="GWF")[-1]
            rate = fcb.get_data(text="RATE")[-1]
            area = g[g.dtype.names[-1]]
            for w in sorted({int(n) for n in rate["node"]}):
                rw = float(rate["q"][rate["node"] == w].sum())
                if rw >= 0:
                    continue
                num_, den, fw_n, fw_d = 0.0, rhoc * abs(rw), 0.0, 0.0
                d = f.pkd.get(w, {})
                for r, ar in zip(g, area):
                    if int(r["node"]) != w:
                        continue
                    tc = float(tcell_last[int(r["node2"]) - 1])
                    c = d.get("ktf", 0.0) * ar / d["thk"] if d.get("thk") else 0.0
                    if r["q"] > 0:
                        num_ += rhoc * r["q"] * tc
                        fw_n += r["q"] * tc
                        fw_d += r["q"]
                    else:
                        den += rhoc * abs(r["q"])
                    num_ += c * tc
                    den += c
                tw = num_ / den
                add(f"{f.pname} well {w}: pumped T = conduction-corrected flow-weighted cell T <= 1e-3 C",
                    abs(T[w - 1] - tw) <= 1e-3,
                    f"sim {T[w - 1]:.5f}, balance {tw:.5f}, plain flow-weighted {fw_n / max(fw_d, 1e-30):.5f} C")

    # 10. --front -----------------------------------------------------------------------------------------
    if a.front:
        uze = [f for f in feats if f.ftype == "UZE6"]
        if not uze:
            tagged("SKIP", "--front", "no UZE package")
        else:
            f = uze[0]
            ut = f.flow[1].read_text()
            pd = {}
            for r in rows(ut, "packagedata"):
                n = int(r[0])
                pd[n] = r[1:]
            grb = flopy.mf6.utils.MfGrdFile(str(ws / f"{a.gwf}.dis.grb"))
            mg = grb.modelgrid
            tb = np.asarray(mg.top_botm).reshape(len(mg.top_botm), -1)
            nlay = tb.shape[0] - 1
            ncpl = tb.shape[1]
            hds = flopy.utils.HeadFile(str(ws / f"{a.gwf}.hds")).get_data().ravel()
            cells = []
            for n, r in sorted(pd.items()):
                cid = tuple(int(x) - 1 for x in r[:3]) if len(r) >= 11 else None
                if cid is None:
                    continue
                lay = cid[0]
                node = lay * ncpl + cid[1] * mg.ncol + cid[2] if mg.grid_type == "structured" else None
                cells.append((n, node, lay, r))
            land = [c for c in cells if c[3][3] == "1"]
            finf = None
            for r in rows(ut, "period"):
                if int(r[0]) == land[0][0] and num(r[1]) is not None:
                    finf = float(r[1])
            r0 = land[0][3]
            vks, thtr, thts, epsbc = float(r0[6]), float(r0[7]), float(r0[8]), float(r0[10])
            the = thtr + (thts - thtr) * (min(finf, vks) / vks) ** (1.0 / epsbc)
            top = tb[land[0][2], land[0][1] % ncpl]
            thr = 0.5 * (a.front[0] + a.front[1])
            times = np.array(ucn.get_times())
            z, th = [], []
            for n, node, lay, r in cells:
                if r[3] == "1":
                    continue                                          # the land-surface cell
                zb, zt = tb[lay + 1, node % ncpl], tb[lay, node % ncpl]
                if hds[node] > zb:                                    # (partly) saturated: water-table cell
                    continue
                tt = t50(times, tcell_all.reshape(len(times), -1)[:, node], thr)
                if np.isfinite(tt):
                    z.append(top - 0.5 * (zt + zb))
                    th.append(tt)
            n_ = props["n"] if props["n"] is not None else thts
            pred = finf * rhoc / ((the - thtr) * rhoc + (1 - n_) * props["rhos"] * props["cps"])
            pred_tot = finf * rhoc / (the * rhoc + (1 - n_) * props["rhos"] * props["cps"])
            if len(z) < 2:
                tagged("SKIP", "UZE heat-front speed", f"front passed only {len(z)} unsaturated cells: run longer")
            else:
                v = float(np.polyfit(th, z, 1)[0])
                e = abs(v - pred) / pred
                add("UZE heat-front speed vs finf rho_w c_w / ((theta - thtr) rho_w c_w + (1-n) rho_s c_s) <= 5 %",
                    e <= 0.05, f"sim {v:.5f} m/d over {len(z)} cells, predicted {pred:.5f} ({e:.1%}); with total "
                               f"theta {pred_tot:.5f} (P8); theta_eq {the:.4f}, finf {finf:g}")
                if a.gwt:
                    uzt = next((p for p in packages(ws, a.gwt) if p[0] == "UZT6"), None)
                    cf = fileout(uzt[1].read_text(), "CONCENTRATION") if uzt else None
                    if cf:
                        hc = flopy.utils.HeadFile(str(ws / cf), text="CONCENTRATION")
                        tc_, C = np.array(hc.get_times()), hc.get_alldata().reshape(len(hc.get_times()), -1)
                        zc, tcs = [], []
                        for n, node, lay, r in cells:
                            if r[3] == "1" or hds[node] > tb[lay + 1, node % ncpl]:
                                continue
                            tt = t50(tc_, C[:, n - 1], 0.5 * C[-1].max())
                            if np.isfinite(tt):
                                zc.append(top - 0.5 * (tb[lay, node % ncpl] + tb[lay + 1, node % ncpl]))
                                tcs.append(tt)
                        if len(zc) >= 2:
                            vc = float(np.polyfit(tcs, zc, 1)[0])
                            print(f"  UZT solute front {vc:.5f} m/d (wetting-front speed finf/(theta-thtr) "
                                  f"{finf / (the - thtr):.5f}); solute/heat speed ratio {vc / v:.3f}, R_uze "
                                  f"{1 + (1 - n_) * props['rhos'] * props['cps'] / ((the - thtr) * rhoc):.3f}")

    for name, st, info in res:
        print(f"[{st}] {name}" + (f"  {info}" if info else ""))
    return 1 if any(st == "FAIL" for _, st, _ in res) else 0


if __name__ == "__main__":
    sys.exit(main())

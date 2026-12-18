"""Tests for the lean agent tools: units.py, pitfalls.py, build.py, answer.py and search.py (MF6 6.8.1, flopy 3.11).

  units     conversions against hand values (gpm, in/yr, cm/s, S <-> Ss, F, W/m/K, NO3-N, ...) and error cases
  docs      AGENTS.md size and pointers, CLAUDE.md import, build.py index size, every docstring example call
            binds to the function signature
  pitfalls  every "P<n> Silent|Loud" line of every SKILL.md is printed once; output size; unknown names
  build     every mode of the gwf/gwt/gwe/prt-builder templates rebuilt with build.py functions, run, and
            compared with the template run (heads, concentrations, temperatures, particle end points); DISV
            equals DIS; storativity = Ss*b; RIV/DRN/GHB against hand conductance laws; graded_axis; input checks;
            check_all.py on build.py workspaces gives 0 FAIL
  answer    every helper against an independent reading (raw flopy HeadFile / CellBudgetFile / track csv and
            hand mixing): head/conc/temp at points and times, drawdown from IC, time_to, pumped (WEL x 2
            packages, MAW, GWE), time_to_pumped, budget rate and volume, capture, travel_times, write_answer
  search    find_limit / find_root on analytic functions, the time-budget stop with the answer on disk, and an
            MF6 maximum-rate search against superposition

Run:  PYTHONNOUSERSITE=1 python skills_v2/tools/test_agent_tools.py --exe .bin/mf6 [--keep DIR] [--only units,build]
Exit code 1 if any check fails.
"""
from __future__ import annotations

import argparse
import contextlib
import importlib.util
import io
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
import traceback
from pathlib import Path

sys.dont_write_bytecode = True

import flopy  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import answer as A  # noqa: E402
import build as B  # noqa: E402
import mf6_read as R  # noqa: E402
import pitfalls as P  # noqa: E402
import search as S  # noqa: E402
import units as U  # noqa: E402

RESULTS: list[tuple[str, bool, str]] = []
EXE = "mf6"
BASE = Path(".")
PY = sys.executable


# ------------------------------------------------------------------------------ helpers
def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""), flush=True)


def close(name, got, want, rtol=1e-9, atol=1e-12):
    got, want = np.asarray(got, float), np.asarray(want, float)
    ok = got.shape == want.shape and np.allclose(got, want, rtol=rtol, atol=atol, equal_nan=True)
    if got.size <= 3:
        det = f"got {np.array2string(got.ravel(), precision=8)} want {np.array2string(want.ravel(), precision=8)}"
    else:
        det = (f"n={got.size} max|d|={np.nanmax(np.abs(got - want)):.3g}" if got.shape == want.shape
               else f"shape {got.shape} vs {want.shape}")
    check(name, ok, det)


def raises(name, fn, exc=Exception, text=""):
    try:
        with quiet(dump=False):
            fn()
    except exc as e:
        check(name, text.lower() in str(e).lower(), f"raised: {str(e)[:100]}")
        return
    except Exception as e:  # noqa: BLE001
        check(name, False, f"raised {type(e).__name__}: {e}")
        return
    check(name, False, "no exception")


@contextlib.contextmanager
def quiet(dump=True):
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            yield buf
    except Exception:
        if dump:
            sys.stdout.write(buf.getvalue()[-3000:])
        raise


def tmpl(rel):
    p = ROOT / rel
    spec = importlib.util.spec_from_file_location("_t_" + p.stem, p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def run_t(sim):
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise RuntimeError("MF6 failed:\n" + "\n".join(buff[-20:]))
    return sim


def tighten(sim):
    """Give a template simulation the solver closure build.py uses (outer 1e-6, inner 1e-8) so that the
    comparison measures the model, not the solver tolerance (template GWT/GWE IMS use the SIMPLE defaults)."""
    for p in sim.sim_package_list:
        if p.package_type == "ims":
            p.outer_dvclose.set_data(1e-6)
            p.inner_dvclose.set_data(1e-8)
            p.outer_maximum.set_data(200)
            p.inner_maximum.set_data(300)
    return sim


def hds_all(path, text="HEAD"):
    f = flopy.utils.HeadFile(str(path), text=text) if text != "HEAD" else flopy.utils.HeadFile(str(path))
    return np.array(f.get_times()), f.get_alldata()


def check_all(ws, extra=()):
    r = subprocess.run([PY, str(HERE / "check_all.py"), str(ws), *extra], capture_output=True, text=True,
                       env=dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg"))
    fails = [l for l in r.stdout.splitlines() if "[FAIL]" in l]
    return r.returncode, fails, r.stdout


# ============================================================================ units
def test_units():
    c = U.convert
    gal = 3.785411784e-3
    close("units: 650 gpm -> m3/d", c("650 gpm", "m3/d"), 650 * gal * 1440)
    close("units: 350 US gal/min -> m3/d", c("350 US gal/min", "m3/d"), 350 * gal * 1440)
    close("units: 400 impgal/min -> m3/d", c("400 impgal/min", "m3/d"), 400 * 4.54609e-3 * 1440)
    close("units: 4 in/yr -> m/d (365.25)", c("4 in/yr", "m/d"), 4 * 0.0254 / 365.25)
    close("units: 300 mm/yr -> m/d, year_days=365", c("300 mm/yr", "m/d", year_days=365), 0.3 / 365)
    close("units: 3e-4 cm/s -> m/d", c("3e-4 cm/s", "m/d"), 3e-4 * 0.01 * 86400)
    close("units: 60 ft/d -> m/d", c("60 ft/d", "m/d"), 60 * 0.3048)
    close("units: S 3e-4 -> Ss with b = 25 m", c("3e-4", "1/m", thickness="25 m"), 1.2e-5)
    close("units: Ss -> S with b = 82 ft", c("1e-5 1/m", "1", thickness="82 ft"), 1e-5 * 82 * 0.3048)
    close("units: T 500 m2/d -> K with b = 20 m", c("500 m2/d", "m/d", thickness=20), 25.0)
    close("units: leakance 2e-4 1/d -> Kv with b = 5 m", c("2e-4 1/d", "m/d", thickness="5 m"), 1e-3)
    close("units: 68 F -> C (absolute)", c("68 F", "C"), 20.0)
    close("units: 10 C -> F (absolute)", c("10 C", "F"), 50.0)
    close("units: 20 C -> K (absolute)", c("20 C", "K"), 293.15)
    close("units: 12 deg C -> F (absolute, spelled)", c("12 deg C", "F"), 53.6)
    close("units: 54 °F -> C (absolute, symbol)", c("54 °F", "C"), (54 - 32) * 5 / 9)
    close("units: 0.35 per year -> 1/d", c("0.35 per year", "1/d"), 0.35 / 365.25)
    close("units: 2.6 W/m/K -> J/d/m/C", c("2.6 W/m/K", "J/d/m/C"), 2.6 * 86400)
    close("units: 2.6 W/(m K) -> J/d/m/C", c("2.6 W/(m K)", "J/d/m/C"), 2.6 * 86400)
    close("units: 0.85 kJ/kg/K -> J/kg/C", c("0.85 kJ/kg/K", "J/kg/C"), 850.0)
    close("units: 1 BTU/lb/F -> J/kg/C", c("1 BTU/lb/F", "J/kg/C"), 1055.05585262 / 0.45359237 / (5 / 9))
    close("units: 45 m3/h -> m3/d", c("45 m3/h", "m3/d"), 1080.0)
    close("units: 3 acre-ft/yr -> m3/d", c("3 acre-ft/yr", "m3/d"), 3 * 1233.48183754752 / 365.25)
    close("units: 2 cfs -> m3/d", c("2 cfs", "m3/d"), 2 * 0.3048 ** 3 * 86400)
    close("units: 1.5 MGD -> m3/d", c("1.5 MGD", "m3/d"), 1.5e6 * gal)
    close("units: 46.3 L/s -> m3/d", c("46.3 L/s", "m3/d"), 46.3 * 86.4)
    close("units: 12 gpd/ft2 -> m/d", c("12 gpd/ft2", "m/d"), 12 * gal / 0.3048 ** 2)
    close("units: 1.2 MWh -> J", c("1.2 MWh", "J"), 4.32e9)
    close("units: 100 W -> J/d", c("100 W", "J/d"), 8.64e6)
    close("units: 5 ppb -> ug/L", c("5 ppb", "ug/L"), 5.0)
    close("units: 2 ppm -> mg/L", c("2 ppm", "mg/L"), 2.0)
    close("units: 1 g/cm3 -> kg/m3", c("1 g/cm3", "kg/m3"), 1000.0)
    close("units: 100 psi -> m of water", c("100 psi", "m"), 100 * 6894.757293168 / (1000 * 9.80665))
    mn, mo = 14.007, 15.999
    close("units: 10 mg/L NO3-N -> mg/L NO3", c("10 mg/L NO3-N", "mg/L NO3"), 10 * (mn + 3 * mo) / mn)
    close("units: 44.27 mg/L NO3 -> as N", c("44.27 mg/L NO3", "mg/L as N"), 44.27 * mn / (mn + 3 * mo))
    close("units: 10 mg/L as N -> mg/L NO3", c("10 mg/L as N", "mg/L NO3"), 10 * (mn + 3 * mo) / mn)
    close("units: 5 mg/L NH4-N -> mg/L NH4", c("5 mg/L NH4-N", "mg/L NH4"), 5 * (mn + 4 * 1.008) / mn)
    close("units: 1,200 m3/d (comma) -> L/s", c("1,200 m3/d", "L/s"), 1200 / 86.4)
    close("units: m³/s superscript", c("0.3 m³/s", "m3/d"), 0.3 * 86400)
    close("units: 16 in -> m", c("16 in", "m"), 0.4064)
    raises("units: different dimensions refused", lambda: c("5 m/s", "kg"), ValueError, "different dimensions")
    raises("units: S -> Ss without thickness refused", lambda: c("3e-4", "1/m"), ValueError, "thickness")
    raises("units: unknown unit named", lambda: c("5 furlongs", "m"), ValueError, "unknown unit")
    raises("units: NO3 -> NH4 refused", lambda: c("1 mg/L NO3-N", "mg/L NH4"), ValueError, "chemistry")
    with quiet() as buf:
        rc = U.main(["4 in/yr", "m/d"])
    out = buf.getvalue()
    check("units: CLI prints value and the year note", rc == 0 and "0.000278" in out and "365.25" in out, out[:120])


# ============================================================================ pitfalls
def test_pitfalls():
    total = 0
    for sk in sorted(p.parent.name for p in ROOT.glob("*/SKILL.md")):
        n_skill = sum(1 for l in (ROOT / sk / "SKILL.md").read_text().splitlines() if P.LINE_RE.match(l))
        raw = sum(1 for l in (ROOT / sk / "SKILL.md").read_text().splitlines()
                  if __import__("re").match(r"^\s*-\s+\*\*P\d+", l))
        out = P.render([sk])
        n_out = sum(1 for l in out.splitlines() if l.startswith("P"))
        total += n_out
        check(f"pitfalls: {sk} prints all {raw} P-lines", n_skill == raw == n_out, f"skill {raw}, parsed {n_skill}, "
              f"printed {n_out}")
    out = P.render(["GWT", "MAW", "SSM"])
    check("pitfalls: GWT MAW SSM -> gwt-builder + maw-builder only",
          "== gwt-builder" in out and "== maw-builder" in out and out.count("== ") == 2, out.splitlines()[0])
    check("pitfalls: GWT MAW SSM output <= 2300 chars", len(out) <= 2300, f"{len(out)} chars")
    out = P.render(["MWE"])
    check("pitfalls: MWE -> gwe-adv-builder + maw-builder", "gwe-adv-builder" in out and "maw-builder" in out)
    out = P.render(["foo", "gwf"])
    check("pitfalls: unknown name reported, known one printed", "no skill for: foo" in out and "gwf-builder" in out)
    out = P.render(["maw"])
    check("pitfalls: skill short name accepted", "== maw-builder" in out)
    full = P.render(["GWF"], full=True)
    check("pitfalls: --full keeps the tested numbers", "7.906" in full and "7.906" not in P.render(["GWF"]))
    check("pitfalls: every mapped skill exists", all((ROOT / s / "SKILL.md").exists() for s in P._MAP),
          str([s for s in P._MAP if not (ROOT / s / "SKILL.md").exists()]))


# ============================================================================ build vs templates
def b_gwf(ws, mode, T):
    transient = mode == "theis"
    with quiet():
        sim = B.new_sim(ws, periods=[(T.PERLEN, T.NSTP, T.TSMULT)] if transient else [(1.0, 1, 1.0)], exe=EXE)
        gwf = B.add_gwf(sim, "gwf")
        if mode in ("well", "theis"):
            d = T.graded()
            n = d.size
            B.dis(gwf, 1, n, n, d, d, top=10.0, botm=[0.0])
            B.npf(gwf, k=T.K, unconfined=False)
            B.ic(gwf, strt=T.H0)
            B.chd(gwf, B.edge(gwf, "all"), head=T.H0)
            B.wel(gwf, [(0, n // 2, n // 2)], q=T.Q_WELL)
            if transient:
                B.sto(gwf, transient=True, ss=T.SS, sy=T.SY)
        else:
            unconf = mode == "unconfined"
            B.dis(gwf, 1, 1, T.NCOL_1D, T.DELR_1D, T.DELC_1D, top=20.0 if unconf else 10.0, botm=[0.0])
            hl, hr = (T.H_LEFT_U, T.H_RIGHT_U) if unconf else (T.H_LEFT_C, T.H_RIGHT_C)
            B.npf(gwf, k=T.K, unconfined=unconf)
            B.ic(gwf, strt=hl)
            if mode == "ghb":
                B.ghb(gwf, B.edge(gwf, "west"), bhead=hl, cond=T.GHB_COND)
                B.chd(gwf, B.edge(gwf, "east"), head=hr)
            else:
                B.chd(gwf, B.edge(gwf, "west") + B.edge(gwf, "east"), head=[hl, hr])
            if mode in ("recharge", "unconfined"):
                B.rch(gwf, rate=T.RCH)
        B.oc(gwf)
        B.run(sim)
    return sim


def b_gwt(ws, mode, T, disv=False):
    with quiet():
        sim = B.new_sim(ws, periods=[(T.PERLEN, T.NSTP, 1.0)], exe=EXE)
        gwf = B.add_gwf(sim, T.GWF)
        if disv:
            v, c2d = struct_to_disv(np.full(T.NCOL, T.DELR), np.full(T.NROW, T.DELC))
            B.disv(gwf, v, c2d, top=T.TOP, botm=[T.BOTM])
        else:
            B.dis(gwf, T.NLAY, T.NROW, T.NCOL, T.DELR, T.DELC, T.TOP, [T.BOTM])
        B.npf(gwf, k=T.K, unconfined=False)
        B.ic(gwf, strt=T.H_LEFT)
        w, e = B.edge(gwf, "west"), B.edge(gwf, "east")
        cin = T.C_SOURCE if mode == "chd_aux" else 0.0
        B.chd(gwf, w + e, head=[T.H_LEFT] * len(w) + [T.H_RIGHT] * len(e),
              aux={"CONCENTRATION": [cin] * len(w) + [0.0] * len(e)})
        if mode == "well":
            cell = (0, T.NROW // 2, T.NCOL // 5) if not disv else (0, T.NCOL // 5)
            B.wel(gwf, [cell], q=0.5, aux={"CONCENTRATION": T.C_SOURCE})
        B.oc(gwf)
        strt = np.zeros(T.NCOL)
        if mode == "plume":
            strt[20:30] = T.C_SOURCE
        strt = strt.reshape((1, T.NCOL) if disv else (1, 1, T.NCOL))
        gwt = B.add_gwt(sim, gwf, porosity=T.POROSITY, alpha_l=T.ALPHA_L, alpha_th=T.ALPHA_TH, diffc=T.DIFFC,
                        strt=strt, name=T.GWT, xt3d=False)
        if mode == "cnc":
            B.cnc(gwt, B.edge(gwt, "west"), conc=T.C_SOURCE)
        B.run(sim)
    return sim


def b_gwe(ws, mode, T):
    no_flow = mode in ("conduction", "esl")
    with quiet():
        sim = B.new_sim(ws, periods=[(T.PERLEN, T.NSTP, 1.0)], exe=EXE)
        gwf = B.add_gwf(sim, T.GWF)
        B.dis(gwf, T.NLAY, T.NROW, T.NCOL, T.DELR, T.DELC, T.TOP, [T.BOTM])
        B.npf(gwf, k=T.K, unconfined=False)
        B.ic(gwf, strt=T.H_LEFT)
        w, e = B.edge(gwf, "west"), B.edge(gwf, "east")
        tin = T.T_SRC if mode == "chd_aux" else T.T_AMB
        B.chd(gwf, w + e, head=[T.H_LEFT] * len(w) + [T.H_LEFT if no_flow else T.H_RIGHT] * len(e),
              aux={"TEMPERATURE": [tin] * len(w) + [T.T_AMB] * len(e)})
        if mode == "well":
            B.wel(gwf, [(0, T.NROW // 2, T.NCOL // 10)], q=T.Q_WELL, aux={"TEMPERATURE": T.T_SRC})
        B.oc(gwf)
        strt = np.full((T.NLAY, T.NROW, T.NCOL), T.T_AMB)
        if mode == "ic_zone":
            strt[:, :, 20:60] = T.T_SRC
        gwe = B.add_gwe(sim, gwf, porosity=T.POROSITY, alpha_l=T.ALPHA_L, alpha_th=T.ALPHA_TH,
                        ktw=f"{T.KTW / 86400} W/m/K", kts=f"{T.KTS / 86400} W/m/K", rho_s=T.RHO_S, cp_s=T.C_S,
                        rho_w=T.RHO_W, cp_w=T.C_W, strt=strt, name=T.GWE, xt3d=False)
        if mode in ("ctp", "conduction"):
            B.ctp(gwe, B.edge(gwe, "west"), temp=T.T_SRC)
        if mode == "esl":
            B.esl(gwe, [(0, 0, T.NCOL // 2)], rate=f"{T.ESL_W} W")
        B.run(sim)
    return sim


def b_prt(ws, mode, T):
    top, botm, kh = T.layer_setup(mode)
    with quiet():
        sim = B.new_sim(ws, periods=[(T.PERLEN, 1, 1.0)], exe=EXE)
        gwf = B.add_gwf(sim, "gwf")
        B.dis(gwf, len(botm), T.NROW, T.NCOL, T.DELR, T.DELC, top, botm)
        B.npf(gwf, k=kh, unconfined=False)
        B.ic(gwf, strt=T.H_LEFT)
        w, e = B.edge(gwf, "west"), B.edge(gwf, "east")
        B.chd(gwf, w + e, head=[T.H_LEFT] * len(w) + [T.H_RIGHT] * len(e))
        stops = []
        if mode in ("capture", "weaksink"):
            B.wel(gwf, [B.cell_at(gwf, *T.WELL_XY, z=5.0)], q=T.Q_STRONG if mode == "capture" else T.Q_WEAK)
            stops = B.package_cells(gwf, "WEL-1")
        B.oc(gwf)
        rp = [(x, y, z) for (_, _, x, y, z) in T.release_points(mode, gwf.modelgrid)]
        B.add_prt(sim, gwf, porosity=T.POROSITY, release=rp, stop_cells=stops, name="prt")
        B.run(sim)
    return sim


def b_maw(ws, mode, T, condeqn="THIEM"):
    per = {"transient": [(T.PERLEN, T.NSTP, T.TSMULT)], "multilayer": [(1.0, 1, 1.0), (1.0, 1, 1.0)]}.get(
        mode, [(1.0, 1, 1.0)])
    d = T.graded()
    n = d.size
    c = n // 2
    if mode == "multilayer":
        nlay, top, botm, k, strt, chd_h, unconf = 3, T.ML_TOP, T.ML_BOTM, T.ML_K, T.ML_CHD[1], T.ML_CHD, False
    elif mode == "headlimit":
        nlay, top, botm, k, strt, chd_h, unconf = 1, T.HL_TOP, [0.0], T.K, T.HL_H0, [T.HL_H0], True
    else:
        nlay, top, botm, k, strt, chd_h, unconf = 1, 10.0, [0.0], T.K, T.H0, [T.H0], False
    with quiet():
        sim = B.new_sim(ws, periods=per, exe=EXE)
        gwf = B.add_gwf(sim, "gwf", newton=mode == "headlimit")
        B.dis(gwf, nlay, n, n, d, d, top, botm)
        B.ic(gwf, strt=strt)
        B.npf(gwf, k=k, unconfined=unconf)
        cells = B.edge(gwf, "all")
        B.chd(gwf, cells, head=[chd_h[cc[0]] for cc in cells])
        if mode == "transient":
            B.sto(gwf, transient=True, ss=T.SS, sy=0.2)
        layers = [0, 2] if mode == "multilayer" else [0]
        rate = {"multilayer": {0: 0.0, 1: T.Q_WELL}, "headlimit": T.HL_Q}.get(mode, T.Q_WELL)
        w = dict(x=d.sum() / 2, y=d.sum() / 2, layers=layers, radius=f"{T.RW * 100} cm", strt=strt, rate=rate,
                 condeqn=condeqn if mode == "thiem" else "THIEM", hk_skin=T.HK_SKIN, radius_skin=T.R_SKIN)
        if mode == "headlimit":
            w["settings"] = [("rate_scaling", T.PUMP_ELEV, T.SCALING_LEN)]
        B.maw(gwf, [w])
        B.oc(gwf)
        B.run(sim)
    return sim


def struct_to_disv(delr, delc):
    """vertices / cell2d of a structured grid (origin SW corner; rows north to south, clockwise vertices)."""
    xe = np.r_[0, np.cumsum(delr)]
    ye = np.r_[0, np.cumsum(delc[::-1])][::-1]          # row 0 at the top (north)
    nr, nc = len(delc), len(delr)
    vid = lambda i, j: i * (nc + 1) + j  # noqa: E731
    verts = [(vid(i, j), float(xe[j]), float(ye[i])) for i in range(nr + 1) for j in range(nc + 1)]
    c2d = []
    for i in range(nr):
        for j in range(nc):
            c2d.append((i * nc + j, 0.5 * (xe[j] + xe[j + 1]), 0.5 * (ye[i] + ye[i + 1]), 4,
                        vid(i, j), vid(i, j + 1), vid(i + 1, j + 1), vid(i + 1, j)))
    return verts, c2d


def test_build():
    T = tmpl("gwf-builder/reference/gwf_template.py")
    for mode in ("confined", "recharge", "ghb", "unconfined", "well", "theis"):
        wt, wb = BASE / f"tpl_gwf_{mode}", BASE / f"bld_gwf_{mode}"
        rch = T.RCH
        run_t(T.build(wt, EXE, mode, rch))
        b_gwf(wb, mode, T)
        t1, h1 = hds_all(wt / "gwf.hds")
        t2, h2 = hds_all(wb / "gwf.hds")
        k = [int(np.argmin(np.abs(t2 - t))) for t in t1]
        close(f"build gwf {mode}: heads = template (max |dh|)", h2[k], h1, rtol=0, atol=2e-5)
    # storativity + thickness = ss
    wb = BASE / "bld_gwf_theis_S"
    with quiet():
        sim = B.new_sim(wb, periods=[(T.PERLEN, T.NSTP, T.TSMULT)], exe=EXE)
        gwf = B.add_gwf(sim, "gwf")
        d = T.graded()
        n = d.size
        B.dis(gwf, 1, n, n, d, d, top=10.0, botm=[0.0])
        B.npf(gwf, k=f"{T.K / 86400} m/s", unconfined=False)
        B.ic(gwf, strt=T.H0)
        B.chd(gwf, B.edge(gwf, "all"), head=T.H0)
        B.wel(gwf, [B.cell_at(gwf, d.sum() / 2, d.sum() / 2)], q=f"{T.Q_WELL / 86.4} L/s")
        B.sto(gwf, transient=True, storativity=T.SS * 10.0, thickness="10 m", sy=T.SY)
        B.oc(gwf)
        B.run(sim)
    close("build gwf theis: storativity/thickness, K in m/s, Q in L/s, cell_at = template",
          hds_all(wb / "gwf.hds")[1], hds_all(BASE / "tpl_gwf_theis" / "gwf.hds")[1], rtol=0, atol=2e-5)

    T = tmpl("gwt-builder/reference/gwt_template.py")
    for mode in ("chd_aux", "cnc", "plume", "well"):
        wt, wb = BASE / f"tpl_gwt_{mode}", BASE / f"bld_gwt_{mode}"
        run_t(T.build(wt, EXE, mode))
        run_t(tighten(T.build(Path(f"{wt}_tight"), EXE, mode)))
        b_gwt(wb, mode, T)
        t1, c1 = hds_all(wt / "trans.ucn", "CONCENTRATION")
        c1t = hds_all(Path(f"{wt}_tight") / "trans.ucn", "CONCENTRATION")[1]
        t2, c2 = hds_all(wb / "trans.ucn", "CONCENTRATION")
        close(f"build gwt {mode}: C(t, x) = template with the same solver closure ({len(t1)} times)", c2, c1t,
              rtol=0, atol=2e-6)
        close(f"build gwt {mode}: C(t, x) = template as shipped (its SIMPLE closure)", c2, c1, rtol=0, atol=1e-3)
    wb = BASE / "bld_gwt_chd_aux_disv"
    b_gwt(wb, "chd_aux", T, disv=True)
    c2 = hds_all(wb / "trans.ucn", "CONCENTRATION")[1]
    c1 = hds_all(BASE / "tpl_gwt_chd_aux" / "trans.ucn", "CONCENTRATION")[1]
    c1 = hds_all(BASE / "tpl_gwt_chd_aux_tight" / "trans.ucn", "CONCENTRATION")[1]
    close("build gwt chd_aux on DISV (edge on DISV, disv copied to GWT) = DIS template", c2.ravel(), c1.ravel(),
          rtol=0, atol=2e-6)

    T = tmpl("gwe-builder/reference/gwe_template.py")
    for mode in ("chd_aux", "ctp", "ic_zone", "well", "esl", "conduction"):
        wt, wb = BASE / f"tpl_gwe_{mode}", BASE / f"bld_gwe_{mode}"
        run_t(T.build(wt, EXE, mode))
        run_t(tighten(T.build(Path(f"{wt}_tight"), EXE, mode)))
        b_gwe(wb, mode, T)
        t1, c1 = hds_all(wt / "heat.ucn", "TEMPERATURE")
        c1t = hds_all(Path(f"{wt}_tight") / "heat.ucn", "TEMPERATURE")[1]
        t2, c2 = hds_all(wb / "heat.ucn", "TEMPERATURE")
        close(f"build gwe {mode}: T(t, x) = template with the same solver closure (W/m/K, W strings)", c2, c1t,
              rtol=0, atol=2e-5)
        close(f"build gwe {mode}: T(t, x) = template as shipped (its SIMPLE closure)", c2, c1, rtol=0, atol=2e-3)

    T = tmpl("prt-builder/reference/prt_template.py")
    import pandas as pd
    for mode in ("point", "capture", "weaksink", "multilayer"):
        wt, wb = BASE / f"tpl_prt_{mode}", BASE / f"bld_prt_{mode}"
        with quiet():
            pws = T.build_and_run(wt, EXE, mode, "exchange")
        b_prt(wb, mode, T)
        e1 = T.endpoints(T.read_tracks(pws))
        d2 = pd.read_csv(wb / "prt.trk.csv")
        e2 = d2[d2["ireason"] == 3].sort_values("irpt")
        e1 = np.sort(e1, order="irpt")
        ok = len(e1) == len(e2)
        check(f"build prt {mode}: same number of end points", ok, f"{len(e2)} vs {len(e1)}")
        if ok:
            close(f"build prt {mode}: travel times = template", (e2["t"] - e2["trelease"]).to_numpy(),
                  e1["t"] - e1["trelease"], rtol=1e-4)
            close(f"build prt {mode}: end x, y = template", np.c_[e2["x"], e2["y"]], np.c_[e1["x"], e1["y"]],
                  rtol=0, atol=1e-2)
            check(f"build prt {mode}: istatus = template", list(e2["istatus"]) == list(e1["istatus"]),
                  f"{sorted(set(e2['istatus']))}")

    # MAW: every mode of the maw-builder template
    T = tmpl("maw-builder/reference/maw_template.py")
    for mode, ce in (("thiem", "THIEM"), ("thiem", "CUMULATIVE"), ("multilayer", "THIEM"), ("transient", "THIEM"),
                     ("headlimit", "THIEM")):
        wt, wb = BASE / f"tpl_maw_{mode}_{ce}", BASE / f"bld_maw_{mode}_{ce}"
        run_t(T.build(wt, EXE, mode, ce))
        b_maw(wb, mode, T, ce)
        close(f"build maw {mode} {ce}: well-bore head (all times) = template",
              hds_all(wb / "gwf.maw.hds")[1].ravel(), hds_all(wt / "gwf.maw.hds")[1].ravel(), rtol=0,
              atol=2e-4 if mode == "headlimit" else 2e-5)
        close(f"build maw {mode} {ce}: aquifer heads = template", hds_all(wb / "gwf.hds")[1],
              hds_all(wt / "gwf.hds")[1], rtol=0, atol=2e-4 if mode == "headlimit" else 2e-5)
    raises("build maw: radius / condeqn / rate / strt required", lambda: B.maw(gwf, [dict(x=1, y=1, layers=[0])]),
           ValueError, "required")

    # DISV flow = DIS flow (2D well)
    T = tmpl("gwf-builder/reference/gwf_template.py")
    wb = BASE / "bld_gwf_well_disv"
    d = T.graded()
    with quiet():
        sim = B.new_sim(wb, periods=[(1.0, 1, 1.0)], exe=EXE)
        gwf = B.add_gwf(sim, "gwf")
        v, c2d = struct_to_disv(d, d)
        B.disv(gwf, v, c2d, top=10.0, botm=[0.0])
        B.npf(gwf, k=T.K, unconfined=False)
        B.ic(gwf, strt=T.H0)
        B.chd(gwf, B.edge(gwf, "all"), head=T.H0)
        B.wel(gwf, [B.cell_at(gwf, d.sum() / 2, d.sum() / 2)], q=T.Q_WELL)
        B.oc(gwf)
        B.run(sim)
    h2 = hds_all(wb / "gwf.hds")[1].ravel()
    h1 = hds_all(BASE / "tpl_gwf_well" / "gwf.hds")[1].ravel()
    close("build disv: 2D well heads on DISV = DIS template", h2, h1, rtol=0, atol=2e-5)
    check("build disv: edge(all) on DISV = perimeter cell count", len(B.edge(gwf, "all")) == 4 * d.size - 4,
          f"{len(B.edge(gwf, 'all'))} vs {4 * d.size - 4}")

    # RIV / DRN / GHB against their laws (hand), with answer.budget
    wb = BASE / "bld_gwf_riv"
    with quiet():
        sim = B.new_sim(wb, periods=[(1.0, 1, 1.0)], exe=EXE)
        gwf = B.add_gwf(sim, "gwf")
        B.dis(gwf, 1, 1, 101, 10.0, 1.0, top=20.0, botm=[0.0])
        B.npf(gwf, k=10.0, unconfined=False)
        B.ic(gwf, strt=10.0)
        B.chd(gwf, B.edge(gwf, "west"), head=10.0)
        B.chd(gwf, B.edge(gwf, "east"), head=4.0)
        cond = B.conductance("1 m/d", length=10.0, width=1.0, thickness="1 m")
        B.riv(gwf, [(0, 0, 30)], stage=12.0, cond=cond, rbot=9.0)                 # head < stage: losing
        B.riv(gwf, [(0, 0, 80)], stage=6.0, cond=cond, rbot=5.5)                  # head below rbot? cap
        B.drn(gwf, [(0, 0, 50)], elev=7.0, cond=cond)
        B.ghb(gwf, [(0, 0, 60)], bhead=9.0, cond=cond)
        B.oc(gwf)
        B.run(sim)
    h = hds_all(wb / "gwf.hds")[1][-1, 0, 0]
    with quiet():
        q1 = A.budget(wb, "RIV", package="RIV-1")
        q2 = A.budget(wb, "RIV", package="RIV-2")
        qd = A.budget(wb, "DRN")
        qg = A.budget(wb, "GHB")
    close("build riv: RIV-1 = C (stage - h)", q1, cond * (12.0 - h[30]), rtol=1e-6)
    want2 = cond * (6.0 - max(h[80], 5.5))
    close("build riv: RIV-2 = C (stage - max(h, rbot))", q2, want2, rtol=1e-6)
    close("build drn: DRN = -C max(h - elev, 0)", qd, -cond * max(h[50] - 7.0, 0.0), rtol=1e-6, atol=1e-9)
    close("build ghb: GHB = C (bhead - h)", qg, cond * (9.0 - h[60]), rtol=1e-6)

    # graded_axis and input checks
    with quiet():
        ax = B.graded_axis(0, 2000, focus=1000, d_core=2, core=20, grow=1.15, d_max=25)
    cen = np.cumsum(ax) - ax / 2
    check("build graded_axis: sums to the length, a cell centred on focus, growth <= grow, <= d_max",
          abs(ax.sum() - 2000) < 1e-9 and np.min(np.abs(cen - 1000)) < 1e-9 and np.max(ax[1:] / ax[:-1]) <= 1.15 + 1e-9
          and np.max(ax[:-1] / ax[1:]) <= 1.15 + 1e-9 and ax.max() <= 25 + 1e-9 and np.all(ax[np.abs(cen - 1000) < 20] == 2),
          f"n={ax.size} max {ax.max():.4g} ratio {np.max(ax[1:] / ax[:-1]):.4g}")
    sim = None
    with quiet():
        sim = B.new_sim(BASE / "bld_bad", periods=[(1.0, 1, 1.0)], exe=EXE)
        gwf = B.add_gwf(sim, "gwf")
    raises("build dis: botm above top refused", lambda: B.dis(gwf, 2, 3, 3, 1.0, 1.0, top=10.0, botm=[12.0, 0.0]),
           ValueError, "thickness")
    raises("build dis: delr length checked", lambda: B.dis(gwf, 1, 3, 3, [1.0, 2.0], 1.0, top=1.0, botm=[0.0]),
           ValueError, "delr")
    with quiet():
        B.dis(gwf, 2, 3, 3, 1.0, 1.0, top=10.0, botm=[5.0, 0.0])
    raises("build npf: unconfined is required", lambda: B.npf(gwf, k=1.0), TypeError, "unconfined")
    raises("build cell_at: layer required on a multi-layer grid", lambda: B.cell_at(gwf, 0.5, 0.5), ValueError, "layer")
    raises("build chd: 0-based cellid checked", lambda: B.chd(gwf, [(2, 0, 0)], head=1.0), ValueError, "outside")
    with quiet():
        B.npf(gwf, k=1.0, unconfined=[True, False])
    raises("build sto: unconfined transient needs sy", lambda: B.sto(gwf, transient=True, ss=1e-5), ValueError, "sy")
    raises("build add_gwe: ktw in W/m/K refused", lambda: B.add_gwe(sim, gwf, 0.3, 1, 0.1, ktw=0.6, kts=2.5, rho_s=2650,
                                                               cp_s=880, rho_w=1000, cp_w=4184, strt=10.0),
           ValueError, "W/m/K")

    # flat per-cell arrays, half-life, sorbed decay must be explicit, convert re-exported
    with quiet():
        sim = B.new_sim(BASE / "bld_misc", periods=[(10.0, 2, 1.0)], exe=EXE)
        gwf = B.add_gwf(sim, "gwf")
        B.dis(gwf, 1, 1, 20, 5.0, 1.0, top=10.0, botm=[0.0])
        B.npf(gwf, k=np.linspace(1.0, 20.0, 20), unconfined=False)
    close("build npf: a flat (ncol,) K array on a one-row grid", np.asarray(gwf.npf.k.array).ravel(),
          np.linspace(1.0, 20.0, 20))
    with quiet():
        B.ic(gwf, strt=10.0)
        B.chd(gwf, B.edge(gwf, "west") + B.edge(gwf, "east"), head=[10.0, 9.0], aux={"CONCENTRATION": [1.0, 0.0]})
        B.oc(gwf)
    raises("build add_gwt: decay with sorption needs the sorbed rate", lambda: B.add_gwt(
        sim, gwf, 0.3, 1.0, 0.1, diffc=0.0, strt=0.0, half_life="2 yr", sorption="linear",
        bulk_density="1.6 g/cm3", kd="0.25 L/kg"), ValueError, "decay_sorbed")
    with quiet():
        sim = B.new_sim(BASE / "bld_misc2", periods=[(10.0, 2, 1.0)], exe=EXE)
        gwf = B.add_gwf(sim, "gwf")
        B.dis(gwf, 1, 1, 20, 5.0, 1.0, top=10.0, botm=[0.0])
        B.npf(gwf, k=5.0, unconfined=False)
        B.ic(gwf, strt=10.0)
        B.chd(gwf, B.edge(gwf, "west") + B.edge(gwf, "east"), head=[10.0, 9.0], aux={"CONCENTRATION": [1.0, 0.0]})
        B.oc(gwf)
        gwt = B.add_gwt(sim, gwf, 0.3, 1.0, 0.1, diffc="1e-9 m2/s", strt=0.0, half_life="2 yr", sorption="linear",
                        bulk_density="1.6 g/cm3", kd="0.25 L/kg", half_life_sorbed="2 yr")
        B.run(sim)
    lam = math.log(2) / (2 * 365.25)
    close("build add_gwt: half_life -> decay and decay_sorbed (1/d)", [float(np.asarray(gwt.mst.decay.array).ravel()[0]),
          float(np.asarray(gwt.mst.decay_sorbed.array).ravel()[0])], [lam, lam], rtol=1e-12)
    close("build add_gwt: kd L/kg -> m3/kg, bulk density g/cm3 -> kg/m3, diffc m2/s -> m2/d",
          [float(np.asarray(gwt.mst.distcoef.array).ravel()[0]), float(np.asarray(gwt.mst.bulk_density.array).ravel()[0]),
           float(np.asarray(gwt.dsp.diffc.array).ravel()[0])], [2.5e-4, 1600.0, 8.64e-5], rtol=1e-12)
    check("build: convert re-exported by build", B.convert("45 m3/h", "m3/d") == 1080.0)

    # check_all on build.py workspaces
    for ws, extra in ((BASE / "bld_gwf_theis", ["--pass", "gwf:--expect transient"]),
                      (BASE / "bld_gwf_unconfined", []), (BASE / "bld_gwt_chd_aux", []),
                      (BASE / "bld_gwt_well", []), (BASE / "bld_gwe_well", []), (BASE / "bld_prt_capture", []),
                      (BASE / "bld_gwf_riv", []), (BASE / "bld_maw_multilayer_THIEM", []),
                      (BASE / "bld_maw_thiem_CUMULATIVE", []),
                      (BASE / "bld_maw_headlimit_THIEM", ["--pass", "maw:--allow-reduction"])):
        rc, fails, out = check_all(ws, extra)
        check(f"build: check_all {ws.name} has 0 FAIL", rc == 0 and not fails, "; ".join(fails)[:300] or f"rc {rc}")


# ============================================================================ answer
def test_answer():
    T = tmpl("gwf-builder/reference/gwf_template.py")
    ws = BASE / "bld_gwf_theis"
    if not (ws / "gwf.hds").exists():
        b_gwf(ws, "theis", T)
    g = flopy.mf6.utils.MfGrdFile(str(ws / "gwf.dis.grb")).modelgrid
    xc, yc = np.asarray(g.xcellcenters), np.asarray(g.ycellcenters)
    tt, hh = hds_all(ws / "gwf.hds")
    n = hh.shape[2]
    c = n // 2
    with quiet():
        v = A.head_at(ws, xc[c, c + 5], yc[c, c + 5])
    close("answer head_at: cell centre, last time = raw head", v, hh[-1, 0, c, c + 5])
    k = len(tt) // 2
    with quiet():
        v = A.head_at(ws, xc[c, c + 5], yc[c, c + 5], time=tt[k])
    close("answer head_at: saved time = raw head", v, hh[k, 0, c, c + 5])
    tm = 0.3 * tt[k] + 0.7 * tt[k + 1]
    with quiet():
        v = A.head_at(ws, xc[c, c + 5], yc[c, c + 5], time=tm)
    close("answer head_at: between saved times = linear in time", v,
          0.7 * hh[k + 1, 0, c, c + 5] + 0.3 * hh[k, 0, c, c + 5], rtol=1e-12)
    with quiet():
        v = A.head_at(ws, xc[c, c] + 33.0, yc[c, c] - 7.0)
    close("answer head_at: off-centre = mf6_read.value_at", v, R.value_at(ws / "gwf.hds", ws / "gwf.dis.grb",
                                                                          xc[c, c] + 33.0, yc[c, c] - 7.0))
    wsr = BASE / "bld_gwf_recharge"
    if (wsr / "gwf.hds").exists():
        with quiet():
            xf, yf, hf = A.field(wsr, "head")
        hr = hds_all(wsr / "gwf.hds")[1][-1, 0]
        close("answer field: values = raw layer heads", hf, hr)
        close("answer field: x of the largest head = raw argmax centre", xf.ravel()[np.nanargmax(hf)],
              flopy.mf6.utils.MfGrdFile(str(wsr / "gwf.dis.grb")).modelgrid.xcellcenters.ravel()[np.argmax(hr)])
    with quiet():
        s = A.drawdown(ws, xc[c, c + 5], yc[c, c + 5], t0=0.0, t1=tt[-1])
    close("answer drawdown: t0 = 0 uses IC (H0 - h_end)", s, T.H0 - hh[-1, 0, c, c + 5])
    with quiet():
        s = A.drawdown(ws, xc[c, c + 5], yc[c, c + 5], t0=tt[3], t1=tt[-1])
    close("answer drawdown: between two saved times", s, hh[3, 0, c, c + 5] - hh[-1, 0, c, c + 5])
    target = T.H0 - 0.5 * (T.H0 - hh[-1, 0, c, c + 5])
    with quiet():
        tr = A.time_to(ws, xc[c, c + 5], yc[c, c + 5], target, what="head", direction="down")
    sr = np.r_[T.H0, hh[:, 0, c, c + 5]]
    close("answer time_to: head falls to a value = hand interpolation incl. t=0",
          tr, R.time_to_threshold(np.r_[0.0, tt], sr, target, "down"))
    # budget: rate and volume
    cb = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
    with quiet():
        q = A.budget(ws, "WEL")
    close("answer budget: WEL rate = Q (pumping negative)", q, T.Q_WELL)
    chd = cb.get_data(text="CHD")
    dts = np.diff(np.r_[0.0, cb.get_times()])
    vol = sum(float(np.sum(r["q"])) * dt for r, dt in zip(chd, dts))
    with quiet():
        v = A.budget(ws, "CHD", t0=0.0, t1=tt[-1])
    close("answer budget: CHD volume over the run = sum(q dt)", v, vol, rtol=1e-9)
    with quiet():
        v = A.budget(ws, "STO-SS", t0=0.0, t1=tt[-1])
    sto = cb.get_data(text="STO-SS")
    close("answer budget: STO-SS volume (+ = released from storage)", v,
          sum(float(np.sum(a)) * dt for a, dt in zip(sto, dts)), rtol=1e-9)

    wsm = BASE / "bld_maw_multilayer_THIEM"
    if (wsm / "gwf.maw.hds").exists():
        with quiet():
            v = A.well_head(wsm, well=1, time=1.0)
            v2 = A.well_head(wsm, well=1)
        th, hm = hds_all(wsm / "gwf.maw.hds")
        close("answer well_head: MAW bore head at t = 1 and last = raw MAW head file", [v, v2],
              [hm[0].ravel()[0], hm[-1].ravel()[0]])

    # GWT: conc_at, time_to, pumped from two WEL packages
    ws = BASE / "ans_gwt_pumped"
    with quiet():
        sim = B.new_sim(ws, periods=[(200.0, 40, 1.0)], exe=EXE)
        gwf = B.add_gwf(sim, "gwf")
        B.dis(gwf, 1, 21, 41, 10.0, 10.0, top=10.0, botm=[0.0])
        B.npf(gwf, k=20.0, unconfined=False)
        B.ic(gwf, strt=10.0)
        B.chd(gwf, B.edge(gwf, "west"), head=10.0, aux={"CONCENTRATION": 1.0})
        B.chd(gwf, B.edge(gwf, "east"), head=8.0, aux={"CONCENTRATION": 0.0})
        B.wel(gwf, [B.cell_at(gwf, 205, 105), B.cell_at(gwf, 205, 45)], q=[-40.0, -15.0])
        B.wel(gwf, [B.cell_at(gwf, 305, 155)], q=-25.0)
        B.oc(gwf)
        strt = np.zeros((1, 21, 41))
        B.add_gwt(sim, gwf, porosity=0.3, alpha_l=5.0, alpha_th=0.5, diffc=0.0, strt=strt)
        B.run(sim)
    tt, cc = hds_all(ws / "gwt.ucn", "CONCENTRATION")
    fc = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
    k = 25

    def manual(kidx, pk):
        num = den = 0.0
        for i, r in enumerate(fc.recordarray):
            if R._txt(r["text"]) == "WEL" and abs(r["totim"] - tt[kidx]) < 1e-9 and R._txt(r["paknam2"]) in pk:
                d = fc.get_record(i)
                for node, qq in zip(d["node"], d["q"]):
                    num += cc[kidx].ravel()[node - 1] * -qq
                    den += -qq
        return num / den

    with quiet():
        v = A.pumped(ws, ["WEL-1", "WEL-2"], time=tt[k])
    close("answer pumped: WEL-1 + WEL-2 = hand flow-weighted mix of cell C", v, manual(k, ("WEL-1", "WEL-2")),
          rtol=1e-9)
    with quiet():
        v = A.pumped(ws, "WEL-2", time=tt[k])
    close("answer pumped: one package", v, manual(k, ("WEL-2",)), rtol=1e-9)
    with quiet():
        ts, vs = A.pumped_series(ws, ["WEL-1", "WEL-2"])
    thr = 0.5 * vs[-1]
    hand = np.array([manual(i, ("WEL-1", "WEL-2")) for i in range(len(tt))])
    close("answer pumped_series = hand mix at every step", vs, hand, rtol=1e-9)
    with quiet():
        tp = A.time_to_pumped(ws, thr, ["WEL-1", "WEL-2"], direction="up")
    close("answer time_to_pumped = hand crossing", tp, R.time_to_threshold(tt, hand, thr, "up"))
    gx, gy = 205.0, 105.0
    with quiet():
        v = A.conc_at(ws, gx, gy, time=tt[k])
    close("answer conc_at: cell centre = raw C", v, cc[k, 0, 10, 20])
    with quiet():
        tr = A.time_to(ws, 105.0, 105.0, 0.1, what="conc")
    close("answer time_to: C = 0.1 at x = 105", tr, R.time_to_threshold(np.r_[0.0, tt], np.r_[0.0, cc[:, 0, 10, 10]], 0.1))

    # MAW (no MWT) pumping from two layers of a stratified plume
    ws = BASE / "ans_gwt_maw"
    with quiet():
        sim = B.new_sim(ws, periods=[(100.0, 20, 1.0)], exe=EXE)
        gwf = B.add_gwf(sim, "gwf")
        B.dis(gwf, 2, 21, 21, 10.0, 10.0, top=20.0, botm=[10.0, 0.0])
        B.npf(gwf, k=[10.0, 30.0], unconfined=False)
        B.ic(gwf, strt=20.0)
        B.chd(gwf, B.edge(gwf, "west"), head=20.0, aux={"CONCENTRATION": [1.0] * 21 + [0.2] * 21})
        B.chd(gwf, B.edge(gwf, "east"), head=19.0, aux={"CONCENTRATION": 0.0})
        flopy.mf6.ModflowGwfmaw(gwf, pname="MAW-1", save_flows=True, packagedata=[(0, 0.1, 0.0, 20.0, "THIEM", 2)],
                                connectiondata=[(0, 0, (0, 10, 12), 20.0, 10.0, 0, 0), (0, 1, (1, 10, 12), 10.0, 0.0, 0, 0)],
                                perioddata={0: [(0, "RATE", -300.0)]})
        B.oc(gwf)
        B.add_gwt(sim, gwf, porosity=0.25, alpha_l=2.0, alpha_th=0.2, diffc=0.0, strt=0.0)
        B.run(sim)
    tt, cc = hds_all(ws / "gwt.ucn", "CONCENTRATION")
    fc = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
    mrec = fc.get_data(text="MAW", totim=tt[-1])[0]
    q = np.asarray(mrec["q"], float)
    cn = cc[-1].ravel()[np.asarray(mrec["node"]) - 1]
    with quiet():
        v = A.pumped(ws, "MAW-1")
        ts, vs = A.pumped_series(ws, "MAW-1")
    close("answer pumped: MAW = hand connection-flow-weighted cell C", v, float(np.sum(cn * -q) / np.sum(-q)),
          rtol=1e-9)
    close("answer pumped_series: MAW last = pumped()", vs[-1], v, rtol=1e-9)

    # GWE doublet with MAW + MWE: pumped (MWE temperature) and pumped_series agree
    ws = BASE / "ans_gwe_mwe"
    with quiet():
        sim = B.new_sim(ws, periods=[(200.0, 20, 1.0)], exe=EXE)
        gwf = B.add_gwf(sim, "gwf")
        B.dis(gwf, 2, 30, 40, 5.0, 5.0, top=0.0, botm=[-10.0, -22.0])
        B.npf(gwf, k=["9e-5 m/s", "4.6e-4 m/s"], unconfined=False)
        B.ic(gwf, strt=5.0)
        B.chd(gwf, B.edge(gwf, "west"), head=5.0, aux={"TEMPERATURE": 12.0})
        B.chd(gwf, B.edge(gwf, "east"), head=5.3, aux={"TEMPERATURE": 12.0})
        B.maw(gwf, [dict(x=82.5, y=72.5, layers=[0, 1], radius=0.15, condeqn="THIEM", rate=-300.0, strt=5.0),
                    dict(x=122.5, y=72.5, layers=[0, 1], radius=0.15, condeqn="THIEM", rate=300.0, strt=5.0)])
        B.oc(gwf)
        gwe = B.add_gwe(sim, gwf, porosity=0.3, alpha_l=1.0, alpha_th=0.1, ktw="0.6 W/m/K", kts="2.6 W/m/K",
                        rho_s=2650, cp_s=820, rho_w=1000, cp_w=4184, strt=12.0)
        flopy.mf6.ModflowGwemwe(gwe, pname="MWE-1", flow_package_name="MAW-1", temperature_filerecord="gwe.mwe.bin",
                                budget_filerecord="gwe.mwe.cbc", packagedata=[(0, 12.0, 0.0, 1.0), (1, 12.0, 0.0, 1.0)],
                                mweperioddata={0: [(1, "RATE", 20.0)]})
        B.run(sim)
        ts, vs = A.pumped_series(ws, "MAW-1")
        pv = [A.pumped(ws, "MAW-1", time=t) for t in ts[[4, 12, -1]]]
    wt = flopy.utils.HeadFile(str(ws / "gwe.mwe.bin"), text="TEMPERATURE").get_alldata()
    close("answer pumped_series (MAW + MWE) = pumped() at 3 times", vs[[4, 12, -1]], pv, rtol=1e-9)
    close("answer pumped (MAW + MWE) = MWE temperature of the pumping well", pv[-1], wt[-1].ravel()[0], rtol=1e-9)
    check("answer pumped (MAW + MWE): the produced water warms up", vs[-1] > 12.01, f"{vs[-1]:.4f}")

    # GWE: temperature of pumped water and temp_at
    ws = BASE / "ans_gwe_pumped"
    with quiet():
        sim = B.new_sim(ws, periods=[(60.0, 60, 1.0)], exe=EXE)
        gwf = B.add_gwf(sim, "gwf")
        B.dis(gwf, 1, 1, 100, 1.0, 1.0, top=10.0, botm=[0.0])
        B.npf(gwf, k=50.0, unconfined=False)
        B.ic(gwf, strt=10.0)
        B.chd(gwf, B.edge(gwf, "west") + B.edge(gwf, "east"), head=[10.0, 9.0],
              aux={"TEMPERATURE": [25.0, 10.0]})
        B.wel(gwf, [(0, 0, 60)], q=-1.0)
        B.oc(gwf)
        B.add_gwe(sim, gwf, porosity=0.25, alpha_l=0.5, alpha_th=0.05, ktw="0.58 W/m/K", kts="2.5 W/m/K",
                  rho_s=2650, cp_s="0.88 kJ/kg/K", rho_w=1000, cp_w=4184, strt=10.0)
        B.run(sim)
    tt, te = hds_all(ws / "gwe.ucn", "TEMPERATURE")
    with quiet():
        v = A.pumped(ws, "WEL-1", time=tt[40])
    close("answer pumped (GWE): T of pumped water = cell T", v, te[40, 0, 0, 60], rtol=1e-6)
    with quiet():
        v = A.temp_at(ws, 60.5, 0.5, time=tt[40])
    close("answer temp_at = raw T", v, te[40, 0, 0, 60])

    # PRT capture and travel times
    ws = BASE / "bld_prt_capture"
    if not (ws / "prt.trk.csv").exists():
        b_prt(ws, "capture", tmpl("prt-builder/reference/prt_template.py"))
    import pandas as pd
    df = pd.read_csv(ws / "prt.trk.csv")
    end = df[df["ireason"] == 3]
    nrel = len(df[["iprp", "irpt", "trelease"]].drop_duplicates())
    gw = flopy.mf6.utils.MfGrdFile(str(ws / "gwf.dis.grb")).modelgrid
    Tm = tmpl("prt-builder/reference/prt_template.py")
    wi = R.icell(ws / "gwf.dis.grb", *Tm.WELL_XY)
    with quiet():
        f = A.capture(ws, package="WEL-1")
        fz = A.capture(ws, zone=1)
        st = A.travel_times(ws, package="WEL-1")
        sty = A.travel_times(ws, package="WEL-1", unit="yr", year_days=365.25)
    mine = end[end["icell"] == wi]
    close("answer capture: WEL-1 cells = hand count / released", f, len(mine) / nrel)
    close("answer capture: zone 1 = package cells", fz, f)
    check("answer capture: some but not all particles captured", 0 < f < 1, f"{f:.4f}")
    close("answer travel_times: median = hand", st["median"], float(np.median(mine["t"] - mine["trelease"])))
    close("answer travel_times: yr = d / 365.25", sty["max"], st["max"] / 365.25)

    # write_answer
    ws = BASE / "ans_write"
    ws.mkdir(exist_ok=True)
    raises("answer write_answer: a typed number is refused (v2.7)", lambda: A.write_answer(ws, {"a": 98765.4321}),
           A.UntracedAnswer, "note_provenance")
    old = A._OFF[0]
    A._OFF[0] = True              # the value checks below, with provenance off (AGENT_FLOPY_PROVENANCE=0)
    try:
        with quiet():
            A.write_answer(ws, {"a": np.float64(1.5), "b": 2})
            A.write_answer(ws, {"c": -3.25e-4})
        d = json.loads((ws / "answer.json").read_text())
        check("answer write_answer: numpy -> float, keys merged", d == {"a": 1.5, "b": 2, "c": -3.25e-4}, str(d))
        raises("answer write_answer: string refused", lambda: A.write_answer(ws, {"x": "12 m"}), TypeError, "string")
        raises("answer write_answer: nan refused", lambda: A.write_answer(ws, {"x": float("nan")}), ValueError,
               "finite")
        raises("answer write_answer: dry marker refused", lambda: A.write_answer(ws, {"x": 1e30}), ValueError, "dry")
        raises("answer write_answer: missing key", lambda: A.write_answer(ws, {"a": 1.0}, keys=["a", "zz"]), KeyError,
               "zz")
    finally:
        A._OFF[0] = old
    with quiet() as buf:
        rc = A.main(["head", str(BASE / "bld_gwf_theis"), str(xc[c, c + 5]), str(yc[c, c + 5])])
    check("answer CLI head prints the value and its source", rc == 0 and "gwf.hds" in buf.getvalue(),
          buf.getvalue()[:150])


# ============================================================================ search
def test_search():
    ws = BASE / "search"
    ws.mkdir(exist_ok=True)
    g = lambda q: 0.25 * (q / 1000.0) ** 1.3  # noqa: E731
    with quiet():
        r = S.find_limit(g, 0.0, 5000.0, limit=0.25, xtol=0.5, ws=ws, answer_key="Q_L_s", to_answer=lambda q: q / 86.4)
    check("search find_limit: feasible end within xtol of the root", r["x"] <= 1000.0 and 1000.0 - r["x"] <= 0.5 + 1e-9
          and r["x_beyond"] > 1000.0, f"x {r['x']:.6f} beyond {r['x_beyond']:.6f}, {r['n_runs']} runs")
    check("search find_limit: <= 12 runs", r["n_runs"] <= 12, f"{r['n_runs']}")
    d = json.loads((ws / "answer.json").read_text())
    close("search find_limit: answer.json holds to_answer(x)", d["Q_L_s"], r["x"] / 86.4)
    log = json.loads((ws / "search_log.json").read_text())
    check("search: search_log.json has every run", len(log["runs"]) == r["n_runs"])
    with quiet():
        r = S.find_limit(lambda q: 2.0 - (q / 1000) ** 2, 2000.0, 0.0, limit=0.5, xtol=0.1)
    check("search find_limit: minimum (x_bad < x_ok)", r["x"] >= 1000 * 1.5 ** 0.5 and r["x"] - 1000 * 1.5 ** 0.5 <= 2.0,
          f"{r['x']:.4f}")
    with quiet():
        r = S.find_limit(lambda q: q / 1000.0, 0.0, 300.0, limit=1.0, xtol=1.0)
    check("search find_limit: bracket expanded when x_bad is feasible", 999.0 <= r["x"] <= 1000.0, f"{r['x']}")
    with quiet():
        r = S.find_limit(lambda q: 5.0 - q / 100.0, 0.0, 1000.0, limit=2.0, sense=">=", xtol=0.01)
    check("search find_limit: sense >=", 299.99 <= r["x"] <= 300.0, f"{r['x']}")
    with quiet():
        r = S.find_root(lambda x: x ** 3 - 2, 0.0, 1.0, xtol=1e-10)
    close("search find_root: cube root of 2", r["x"], 2 ** (1 / 3), rtol=1e-8)
    check("search find_root: <= 15 runs", r["n_runs"] <= 15, f"{r['n_runs']}")
    raises("search find_limit: infeasible x_ok refused", lambda: S.find_limit(g, 5000.0, 6000.0, limit=0.25),
           ValueError, "not feasible")

    def slow(q):
        time.sleep(0.6)
        return (q / 1000.0) ** 3, {"dep_L_s": q / 172.8}
    ws2 = BASE / "search_budget"
    ws2.mkdir(exist_ok=True)
    with quiet():
        r = S.find_limit(slow, 0.0, 3000.0, limit=1.0, xtol=0.01, budget_s=2.5, ws=ws2, answer_key="Qmax")
    d = json.loads((ws2 / "answer.json").read_text())
    check("search budget: stops before the budget, status says so", r["status"].startswith("stopped") and
          r["seconds"] <= 2.5 + 0.7, f"{r['status']} {r['seconds']} s")
    check("search budget: best feasible x and its extra keys on disk", d.get("Qmax") == r["x"] and r["x"] <= 1000.0
          and abs(d.get("dep_L_s", -1) - r["x"] / 172.8) < 1e-9, str(d))

    # MF6: maximum pumping with drawdown <= 1 m at r = 100 m (confined, linear) vs superposition
    T = tmpl("gwf-builder/reference/gwf_template.py")
    d = T.graded()
    n = d.size
    L = d.sum()
    wsm = BASE / "search_mf6"

    def s_at(qabs):
        with quiet():
            sim = B.new_sim(wsm, periods=[(1.0, 1, 1.0)], exe=EXE)
            gwf = B.add_gwf(sim, "gwf")
            B.dis(gwf, 1, n, n, d, d, top=10.0, botm=[0.0])
            B.npf(gwf, k=T.K, unconfined=False)
            B.ic(gwf, strt=T.H0)
            B.chd(gwf, B.edge(gwf, "all"), head=T.H0)
            B.wel(gwf, [B.cell_at(gwf, L / 2, L / 2)], q=-qabs)
            B.oc(gwf)
            B.run(sim)
            return T.H0 - A.head_at(wsm, L / 2 + 100.0, L / 2)
    s1 = s_at(100.0) / 100.0
    wsa = BASE / "search_mf6_answer"
    wsa.mkdir(exist_ok=True)
    with quiet():
        r = S.find_limit(s_at, 0.0, 5000.0, limit=1.0, xtol=1.0, ws=wsa, answer_key="Q_max_m3_d")
    qs = 1.0 / s1
    check("search mf6: find_limit Qmax = superposition 1/s(1) within xtol (feasible side)",
          r["x"] <= qs + 1e-6 and qs - r["x"] <= 1.0 + 1e-6, f"{r['x']:.4f} vs {qs:.4f}, {r['n_runs']} runs")


# ============================================================================ docs
def test_docs():
    import ast
    import inspect
    repo = ROOT.parent
    agents = (repo / "AGENTS.md").read_text()
    check("docs: AGENTS.md <= 3000 chars", len(agents) <= 3000, f"{len(agents)} chars")
    for tool in ("skill.py", "units.py", "build.py", "check_all.py", "answer.py", "search.py", "docs/agent_guide.md"):
        check(f"docs: AGENTS.md points to {tool}", tool in agents)
    import re as _re
    names = _re.search(r"`skills_v2/<skill>/`:([^(]*)\(`-builder`\)", agents)
    listed = set(names.group(1).split()) if names else set()
    for sk in sorted(p.parent.name for p in ROOT.glob("*-builder/SKILL.md")):      # v2.7: a list, skill.py routes
        check(f"docs: AGENTS.md lists {sk}", sk[:-len("-builder")] in listed)
    check("docs: CLAUDE.md imports AGENTS.md", (repo / "CLAUDE.md").read_text().strip() == "@AGENTS.md")
    check("docs: docs/agent_guide.md keeps the full skill table and the CHF/OLF gate",
          all(t in (repo / "docs/agent_guide.md").read_text() for t in ("recipes-builder", "MF6_DEVELOP", "spec_generator")))
    with quiet() as buf:
        B._index()
    check("docs: python build.py index <= 6000 chars (fits a truncated tool output)", len(buf.getvalue()) <= 6000,
          f"{len(buf.getvalue())} chars")
    mods = {"build": B, "answer": A, "search": S, "units": U}
    funcs = {n: getattr(m, n) for m in mods.values() for n in dir(m) if callable(getattr(m, n))
             and getattr(getattr(m, n), "__module__", "") == m.__name__ and not n.startswith("_")}
    bad, n_ok = [], 0
    for mname, m in mods.items():
        docs = [m.__doc__] + [f.__doc__ for f in funcs.values() if f.__module__ == mname]
        for doc in docs:
            for line in (doc or "").splitlines():
                code = line.strip().split("  #")[0].strip()
                try:
                    tree = ast.parse(code)
                except SyntaxError:
                    continue
                for node in ast.walk(tree):
                    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in funcs:
                        try:
                            inspect.signature(funcs[node.func.id]).bind(
                                *[None] * len(node.args), **{k.arg: None for k in node.keywords if k.arg})
                            n_ok += 1
                        except TypeError as e:
                            bad.append(f"{code[:60]}: {e}")
    check(f"docs: every example call in the docstrings fits its signature ({n_ok} calls)", not bad and n_ok > 40,
          "; ".join(bad)[:300])


TESTS = {"docs": test_docs, "units": test_units, "pitfalls": test_pitfalls, "build": test_build, "answer": test_answer,
         "search": test_search}


def main() -> int:
    global EXE, BASE
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True, help="path to mf6")
    ap.add_argument("--keep", type=Path, help="keep workspaces here (default: temp dir, deleted)")
    ap.add_argument("--only", default=",".join(TESTS))
    a = ap.parse_args()
    EXE = str(Path(a.exe).resolve())
    BASE = a.keep.resolve() if a.keep else Path(tempfile.mkdtemp(prefix="test_agent_tools_"))
    BASE.mkdir(parents=True, exist_ok=True)
    print(f"flopy {flopy.__version__}  numpy {np.__version__}  workspaces: {BASE}")
    for name in a.only.split(","):
        t0 = time.time()
        print(f"\n== {name}", flush=True)
        try:
            TESTS[name]()
        except Exception:  # noqa: BLE001
            tb = traceback.format_exc()
            check(f"{name}: ran without exception", False, tb.strip().splitlines()[-1])
            print(tb)
        print(f"   ({time.time() - t0:.1f} s)")
    nf = sum(not ok for _, ok, _ in RESULTS)
    print(f"\n{len(RESULTS)} checks, {nf} failed")
    for n, ok, d in RESULTS:
        if not ok:
            print(f"  FAIL {n}  {d}")
    if not a.keep:
        shutil.rmtree(BASE, ignore_errors=True)
    return 1 if nf else 0


if __name__ == "__main__":
    sys.exit(main())

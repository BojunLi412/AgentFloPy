"""Tests of the v2.6.3 bug fixes of the finish check (small models or synthetic files in a temp folder; MF6 6.8.1;
the CHF case only writes input files). One case per fix, named after the fix of scratch/gate_eval_v263/SUMMARY.txt:

  manning       (1) SFR UNIT_CONVERSION 1 with TIME_CONVERSION 86400 (MF6 multiplies them): range-manning INFO, not
                the 2.16e3 s/m^(1/3) FAIL; UNIT_CONVERSION 86400 alone also INFO; no conversion in a days model still
                FAIL (the real catch); check_sfr's time factor follows MF6 too
  zeroflow      (2) a table carrying 1e-51 of the run's flow (66 %) passes mf6_read.lst_balance and the GWT / IST /
                reactive balance functions; a 10 % imbalance at the peak still fails; the run's mean flow from the
                cumulative column is the reference when only ~zero tables are printed (csub ESP02)
  crashsource   (3) without provenance, a crashed run newer than a normal run of the same kind is a side run, the
                normal one the answer source; with only the crashed run it stays the source (a real catch)
  prt10         (4) PRT istatus 10 of the answer source is an answerable item "check_all:prt-istatus10:<sim>" with
                the --allow-timeout hint; a trace.json line releases it
  labels        (5) a CHF model whose explicit DFW TIME_CONVERSION 86400 disagrees with the TDIS label SECONDS:
                check_chf P1 INFO (not FAIL), physics range-manning INFO with the time unit taken from the factor,
                trace_request in days; without TIME_CONVERSION and a DAYS label P1 still FAILs. Two GWF models joined
                by an exchange whose XORIGIN does not place them side by side: check_exchange INFO, no geometry FAIL;
                rows no placement fits stay a FAIL
  lake          (6) recharge on removed top cells over a lake (LAK VERTICAL connections below) is not "lost":
                balance-applied INFO; a removed top cell elsewhere still WARNs (P6)
  api           (7) a temperature outside the input bounds in a run driven through the MF6 API (mfsim.stdout as
                recent as mfsim.lst): temp-bounds INFO; the same run by mf6: FAIL. api_request: on an API run a request
                number held only by the driver script (300 gpm) is a WARN, one in a model input file (K = 10 m/s as
                10 in NPF) still blocks
  mwe           (8) check_gwe_adv keeps the MWE injection temperature of every period (RATE 18 in period 1, 11 later)
  estimate      (9) the estimate under "value" is read; an exact closed form equal to the model is INFO; "no inputs"
                names the expected form; a copied estimate (no exact method) still WARNs
  placement     (10) per-year values with the request's 365-day year; a line on the domain outline is covered by
                boundary cells (interior cells it clips are not required; package cells off the line still WARN; a
                line across the domain whose ends lie on the outline is an ordinary line);
                check_disu tolerates vertices printed with 4 decimals
  zdisplace     (11) a hand provenance entry on a head-type file under another text (CSUB-ZDISPLACE) re-reads (the
                budget-file reader raised UnicodeDecodeError)

Run:  PYTHONNOUSERSITE=1 python skills_v2/tools/test_v263_fixes.py [--keep] [-k NAME]
      PYTHONNOUSERSITE=1 python -m pytest skills_v2/tools/test_v263_fixes.py
"""
from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SKILLS = HERE.parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
import flopy  # noqa: E402

_TMP: list[Path] = []
KEEP = False


def exe() -> str:
    import converge as C
    return C.find_exe(os.environ.get("MF6_EXE"))


def tmp(name: str) -> Path:
    d = Path(tempfile.mkdtemp(prefix=f"v263_{name}_"))
    _TMP.append(d)
    return d


def load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


def run(ws: Path):
    r = subprocess.run([exe()], cwd=str(ws), capture_output=True, text=True)
    assert "Normal termination" in (ws / "mfsim.lst").read_text(errors="replace"), r.stdout[-1500:]


def script(rel: str, *args, cwd=None) -> tuple[int, str]:
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg")
    p = subprocess.run([sys.executable, str(SKILLS / rel), *map(str, args)], capture_output=True, text=True, env=env,
                       cwd=cwd)
    return p.returncode, p.stdout + p.stderr


def physics_lines(ws: Path, only=("range",)) -> list[str]:
    import physics as PH
    lines, _, _ = PH.check_sim(ws, only)
    return lines


def has(lines, tag, check, text=None) -> bool:
    return any(l.startswith(f"[{tag}] {check}") and (text is None or text in l) for l in lines)


def _replace(path: Path, old: str, new: str):
    s = path.read_text()
    assert old in s, f"{old!r} not in {path}"
    path.write_text(s.replace(old, new, 1))


# ------------------------------------------------------------------------------------------------ 1. Manning factor
def _sfr_model(ws: Path):
    sim = flopy.mf6.MFSimulation(sim_name="s", sim_ws=str(ws), exe_name=exe())
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, complexity="MODERATE")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=10, delr=100.0, delc=100.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=5.0)
    flopy.mf6.ModflowGwfic(gwf, strt=8.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 8.0], [(0, 0, 9), 7.0]])
    pd = [(i, (0, 0, i), 100.0, 5.0, 0.001, 9.0 - 0.1 * i, 0.5, 0.1, 0.035, 1 if i in (0, 9) else 2, 1.0, 0)
          for i in range(10)]
    cd = [[0, -1]] + [[i, i - 1, -(i + 1)] for i in range(1, 9)] + [[9, 8]]
    flopy.mf6.ModflowGwfsfr(gwf, nreaches=10, packagedata=pd, connectiondata=cd,
                            perioddata={0: [(0, "INFLOW", 1000.0)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)


def test_manning():
    ws = tmp("manning")
    _sfr_model(ws)
    L = physics_lines(ws)
    assert has(L, "FAIL", "range-manning"), L                        # no conversion in a days model: the real catch
    _replace(ws / "gwf.sfr", "BEGIN options", "BEGIN options\n  UNIT_CONVERSION 1.0\n  TIME_CONVERSION 86400.0")
    run(ws)
    assert "UNIT CONVERSION VALUE (86400" in (ws / "gwf.lst").read_text(), "MF6 multiplies UNIT_ and TIME_CONVERSION"
    L = physics_lines(ws)
    assert has(L, "INFO", "range-manning") and not has(L, "FAIL", "range-manning"), L
    _replace(ws / "gwf.sfr", "  UNIT_CONVERSION 1.0\n  TIME_CONVERSION 86400.0", "  UNIT_CONVERSION 86400.0")
    L = physics_lines(ws)
    assert has(L, "INFO", "range-manning") and not has(L, "FAIL", "range-manning"), L


# ------------------------------------------------------------------------------------------------ 2. ~zero flow
def _lst(tables) -> str:
    """A .lst text with VOLUME / MASS tables [(kind, rin, rout, cin, cout, kper)]."""
    out = []
    for kind, rin, rout, cin, cout, kper in tables:
        pc = 100 * (cin - cout) / max(0.5 * (cin + cout), 1e-300)
        pr = 100 * (rin - rout) / max(0.5 * (rin + rout), 1e-300)
        out += [f"  {kind} BUDGET FOR ENTIRE MODEL AT END OF TIME STEP    1, STRESS PERIOD{kper:4d}",
                "  ---------------------------------------------------------------------------------------------",
                "", "           IN:                                      IN:",
                f"                 WEL =  {cin:16.6E}                 WEL =  {rin:16.6E}     WEL-1",
                f"            TOTAL IN =  {cin:16.6E}            TOTAL IN =  {rin:16.6E}",
                "", "          OUT:                                     OUT:",
                f"                 CHD =  {cout:16.6E}                 CHD =  {rout:16.6E}     CHD-1",
                f"           TOTAL OUT =  {cout:16.6E}           TOTAL OUT =  {rout:16.6E}",
                "", f"            IN - OUT =  {cin - cout:16.6E}            IN - OUT =  {rin - rout:16.6E}", "",
                f" PERCENT DISCREPANCY =  {pc:16.2f}     PERCENT DISCREPANCY =  {pr:16.2f}", ""]
    return "\n".join(out) + "\n"


def test_zeroflow():
    import mf6_read as R
    ws = tmp("zeroflow")
    tz = [("MASS", 5.8e-51, 2.9e-51, 5.8e-51, 2.9e-51, 1), ("MASS", 0.046, 0.046, 3.0, 3.0, 2),
          ("MASS", 0.03, 0.03, 4.0, 4.0, 3)]
    (ws / "a.lst").write_text(_lst(tz))
    b = R.lst_balance(ws / "a.lst")
    assert b["n"] == 3 and b["worst_raw"] > 60 and b["worst"] < 1e-3 and b["low"] == 1, b
    bad = tz + [("MASS", 0.046, 0.0414, 5.0, 5.0, 4)]                      # 10.5 % at the peak flow
    (ws / "b.lst").write_text(_lst(bad))
    b = R.lst_balance(ws / "b.lst")
    assert b["worst"] > 10, b
    G = load(SKILLS / "gwt-builder/scripts/check_gwt.py", "_t_gwt")
    assert max(G.percent_discrepancies(ws / "a.lst")) < 1e-3 and max(G.percent_discrepancies(ws / "b.lst")) > 10
    RE = load(SKILLS / "reactive-builder/scripts/check_reactive.py", "_t_reactive")
    assert max(RE.percent_discrepancies(ws / "a.lst")) < 1e-3 and max(RE.percent_discrepancies(ws / "b.lst")) > 10
    IS = load(SKILLS / "ist-builder/scripts/check_ist.py", "_t_ist")
    assert max(IS.percent_discrepancies(ws / "a.lst")) < 1e-3 and max(IS.percent_discrepancies(ws / "b.lst")) > 10
    # only a steady step at rest and a late ~zero step printed: the cumulative mean flow is the reference (ESP02)
    sim = flopy.mf6.MFSimulation(sim_name="z", sim_ws=str(ws / "rest"), exe_name=exe())
    flopy.mf6.ModflowTdis(sim, nper=3, perioddata=[(1.0, 1, 1.0), (10.0, 5, 1.0), (300.0, 10, 1.0)],
                          time_units="DAYS")
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=1, ncol=20, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(g, k=5.0)
    flopy.mf6.ModflowGwfic(g, strt=5.0)
    flopy.mf6.ModflowGwfsto(g, ss=1e-3, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 5.0]])
    flopy.mf6.ModflowGwfwel(g, stress_period_data={0: [], 1: [[(0, 0, 19), -5.0]], 2: []})
    flopy.mf6.ModflowGwfoc(g, printrecord=[("BUDGET", "FIRST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    run(ws / "rest")
    b = R.lst_balance(ws / "rest" / "gwf.lst")
    assert b is not None and b["ref"] > 1e-3 and b["worst"] < 1.0, b


# ------------------------------------------------------------------------------------------------ 3. crashed source
def _pump(ws: Path, crash: bool = False):
    sim = flopy.mf6.MFSimulation(sim_name="p", sim_ws=str(ws), exe_name=exe())
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    flopy.mf6.ModflowIms(sim, outer_maximum=1 if crash else 50, inner_maximum=2 if crash else 100,
                         outer_dvclose=1e-12 if crash else 1e-8, inner_dvclose=1e-14 if crash else 1e-9)
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=11, ncol=11, delr=50.0, delc=50.0, top=0.0, botm=-25.0)
    flopy.mf6.ModflowGwfnpf(g, k=20.0)
    flopy.mf6.ModflowGwfic(g, strt=0.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, i, j), 10.0] for i in range(11) for j in (0, 10)])
    flopy.mf6.ModflowGwfwel(g, stress_period_data=[[(0, 5, 5), -2000.0]])
    flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    subprocess.run([exe()], cwd=str(ws), capture_output=True)


def test_crashsource():
    import finish_gate as FG
    import time
    ws = tmp("crash")
    _pump(ws / "base")
    time.sleep(1.1)
    _pump(ws / "tight", crash=True)
    assert FG.ended_normally(ws / "base") and not FG.ended_normally(ws / "tight")
    chosen, source = FG.choose_sims(ws, FG.find_sims(ws), 4)
    assert source == {ws / "base"} and ws / "tight" in chosen, (chosen, source)
    one = tmp("crash1")
    _pump(one / "tight", crash=True)
    _, source = FG.choose_sims(one, FG.find_sims(one), 4)
    assert source == {one / "tight"}, source                             # nothing else ran: still the source


# ------------------------------------------------------------------------------------------------ 4. PRT istatus 10
def test_prt10():
    import finish_gate as FG
    T = load(SKILLS / "prt-builder/reference/prt_template.py", "_t_prt")
    ws = tmp("prt")
    T.build_and_run(ws, exe(), "point", "fmi")
    prp = next((ws / "prt").glob("*.prp"))
    s = prp.read_text()
    prp.write_text("\n".join(l for l in s.splitlines() if "EXTEND_TRACKING" not in l.upper()) + "\n")
    tdis = next((ws / "prt").glob("*.tdis"))
    run(ws / "gwf")
    run(ws / "prt")
    (ws / "answer.json").write_text('{"t": 1.0}')
    rc, out = script("prt-builder/scripts/check_prt.py", ws)
    if "istatus 10" not in out or "[FAIL] no particle stopped" not in out:
        raise AssertionError("the test model has no particle at istatus 10: " + out[-800:])
    ok, text = FG.gate(ws, ["t"], 4, 2, 600.0, None, checks=True, session="off", converge_budget_s=0.0,
                       statements="optional")
    assert not ok and '"check_all:prt-istatus10:.' in text and "--allow-timeout" in text, text[-1500:]
    (ws / "trace.json").write_text(json.dumps({"check_all:prt-istatus10:.": "the request tracks to the end of year 6"}))
    ok, text = FG.gate(ws, ["t"], 4, 2, 600.0, None, checks=True, session="off", converge_budget_s=0.0,
                       statements="optional")
    assert "istatus 10), answered" in text and "prt-istatus10" not in "".join(
        l for l in text.splitlines() if l.startswith("[FAIL]")), text[-1500:]
    assert tdis.exists()


# ------------------------------------------------------------------------------------------------ 5. inert labels
def test_labels():
    T = load(SKILLS / "chf-builder/reference/chf_template.py", "_t_chf")
    ws = tmp("chf")
    T.build_uniform(ws, outlet="cdb")                                    # days model, DFW TIME_CONVERSION 86400
    tdis = next(ws.glob("*.tdis"))
    s = tdis.read_text()
    import re
    tdis.write_text(re.sub(r"(?im)^(\s*TIME_UNITS\s+)\S+", r"\1seconds", s))
    rc, out = script("chf-builder/scripts/check_chf.py", ws, "--input-only")
    assert "[INFO] Manning time conversion" in out and "[FAIL] Manning time conversion" not in out, out[-1500:]
    assert "[FAIL] ZDG/CDB unit conversion" not in out, out[-1500:]
    L = physics_lines(ws)
    assert has(L, "INFO", "range", "DFW TIME_CONVERSION") and not has(L, "FAIL", "range-manning"), L
    import mf6_units as MU
    assert MU.dfw_time_units(ws) == "DAYS", MU.dfw_time_units(ws)
    dfw = next(ws.glob("*.dfw"))
    _replace(dfw, "TIME_CONVERSION", "#TIME_CONVERSION")
    tdis.write_text(s)                                                   # DAYS label, no factor: the real P1 catch
    rc, out = script("chf-builder/scripts/check_chf.py", ws, "--input-only")
    assert "[FAIL] Manning time conversion" in out, out[-1500:]
    # XORIGIN / YORIGIN: two GWF models joined by an exchange; model 2 has no origin (it lies on top of model 1)
    ws = tmp("exg")
    sim = flopy.mf6.MFSimulation(sim_name="x", sim_ws=str(ws), exe_name=exe())
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    ims = flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    ms = []
    for name, xo, h in (("west", 0.0, 10.0), ("east", 0.0, 5.0)):
        g = flopy.mf6.ModflowGwf(sim, modelname=name, save_flows=True)
        flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=2, ncol=5, delr=100.0, delc=100.0, top=10.0, botm=0.0, xorigin=xo)
        flopy.mf6.ModflowGwfnpf(g, k=5.0)
        flopy.mf6.ModflowGwfic(g, strt=h)
        col = 0 if name == "west" else 4
        flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, i, col), h] for i in range(2)])
        flopy.mf6.ModflowGwfoc(g, head_filerecord=f"{name}.hds", budget_filerecord=f"{name}.cbc",
                               saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
        ms.append(g)
    sim.register_ims_package(ims, ["west", "east"])
    rows = [[(0, i, 4), (0, i, 0), 1, 50.0, 50.0, 100.0] for i in range(2)]
    flopy.mf6.ModflowGwfgwf(sim, exgmnamea="west", exgmnameb="east", exchangedata=rows, nexg=2, filename="x.gwfgwf")
    sim.write_simulation(silent=True)
    run(ws)
    rc, out = script("exchange-builder/scripts/check_exchange.py", ws)
    assert "XORIGIN / YORIGIN" in out and "[INFO]" in out and "[FAIL] GWF6-GWF6" not in out \
        and "[FAIL] no active cells" not in out, out[-2500:]
    s = (ws / "x.gwfgwf").read_text()
    (ws / "x.gwfgwf").write_text(s.replace("  1 2 5  1 2 1", "  1 1 3  1 2 4"))   # a row no placement fits
    rc, out = script("exchange-builder/scripts/check_exchange.py", ws)
    assert "[FAIL] GWF6-GWF6" in out, out[-2500:]


# ------------------------------------------------------------------------------------------------ 6. lake footprint
def _lake_model(ws: Path, lake: bool):
    sim = flopy.mf6.MFSimulation(sim_name="l", sim_ws=str(ws), exe_name=exe())
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    flopy.mf6.ModflowIms(sim, complexity="COMPLEX", outer_dvclose=1e-6, outer_maximum=500, inner_maximum=300)
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    idm = np.ones((2, 7, 7), int)
    idm[0, 2:5, 2:5] = 0
    flopy.mf6.ModflowGwfdis(g, nlay=2, nrow=7, ncol=7, delr=100.0, delc=100.0, top=20.0, botm=[10.0, 0.0], idomain=idm)
    flopy.mf6.ModflowGwfnpf(g, k=5.0)
    flopy.mf6.ModflowGwfic(g, strt=15.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(k, i, j), 15.0] for k in range(2) for i in range(7)
                                                    for j in (0, 6)])
    flopy.mf6.ModflowGwfrcha(g, recharge=1e-3, pname="RCHA-1")
    if lake:
        conn = [(0, n, (1, i, j), "VERTICAL", 0.1, 0.0, 0.0, 0.0, 0.0)
                for n, (i, j) in enumerate((i, j) for i in range(2, 5) for j in range(2, 5))]
        flopy.mf6.ModflowGwflak(g, nlakes=1, noutlets=0, packagedata=[(0, 15.0, len(conn))], connectiondata=conn,
                                perioddata={0: [(0, "RAINFALL", 1e-3)]}, pname="LAK-1")
    flopy.mf6.ModflowGwfoc(g, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")],
                           printrecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    run(ws)


def test_lake():
    ws = tmp("lake")
    _lake_model(ws, True)
    L = physics_lines(ws, ("balance",))
    assert has(L, "INFO", "balance-applied", "applied / specified") and not has(L, "WARN", "balance-applied"), L
    ws = tmp("nolake")
    _lake_model(ws, False)                                               # the same removed cells, no lake: P6
    L = physics_lines(ws, ("balance",))
    assert has(L, "WARN", "balance-applied"), L


# ------------------------------------------------------------------------------------------------ 7. API runs
def test_api():
    T = load(HERE / "test_physics.py", "_t_physics")
    ws = tmp("api")
    T.build_gwe(ws)                                     # west inflow at 30 C, IC 10 C
    _replace(ws / "gwf.chd", "3.00000000E+01", "1.50000000E+01")   # the input now says 15 C (as a rule set at run time)
    L = physics_lines(ws, ("direction",))
    assert has(L, "FAIL", "temp-bounds"), L             # run by mf6: a source not accounted for
    (ws / "mfsim.stdout").write_text("run through libmf6\n")        # as recent as mfsim.lst: an API run
    L = physics_lines(ws, ("direction",))
    assert has(L, "INFO", "temp-bounds", "driven through the MF6 API") and not has(L, "FAIL", "temp-bounds"), L


def test_api_request():
    """The request check on an API run: a number the driver script holds (300 gpm set at run time) is a WARN; a raw
    number in a model input file (K = 10 m/s entered as 10 in NPF) keeps its blocking flag (haiku bare HHT02)."""
    import finish_gate as FG
    ws = tmp("apireq")
    sim = flopy.mf6.MFSimulation(sim_name="a", sim_ws=str(ws), exe_name=exe())
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    flopy.mf6.ModflowIms(sim)
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=5, ncol=5, delr=100.0, delc=100.0, top=10.0, botm=0.0,
                            length_units="METERS")
    flopy.mf6.ModflowGwfnpf(g, k=10.0)
    flopy.mf6.ModflowGwfic(g, strt=5.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, i, 0), 5.0] for i in range(5)])
    flopy.mf6.ModflowGwfwel(g, stress_period_data=[[(0, 2, 4), 0.0]])
    flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    run(ws)
    (ws / "drive.py").write_text("GPM = 300\nQ = -GPM * 5.451        # m3/d, set each day through the API\n")
    (ws / ".request.md").write_text("A sand with hydraulic conductivity K = 10 m/s. A well pumps 300 US gal/min.\n")
    (ws / "answer.json").write_text('{"h": 1.0}')
    clock = FG.Clock(300.0)
    r = FG.request_check(ws, ws / ".request.md", 4, clock, {}, [ws])
    assert any("UNCONVERTED" in f and "10 m/s" in f for f in r["fails"]), r
    (ws / "mfsim.stdout").write_text("libmf6\n")                 # an API run
    r = FG.request_check(ws, ws / ".request.md", 4, clock, {}, [ws])
    assert any("UNCONVERTED" in f and "10 m/s" in f for f in r["fails"]), r      # in NPF: still blocks
    assert not any("300 US gal/min" in f for f in r["fails"]) and any("MF6 API" in w and "300 US gal/min" in w
                                                                       for w in r["warns"]), r


# ------------------------------------------------------------------------------------------------ 8. MWE bounds
def test_mwe():
    A = load(SKILLS / "gwe-adv-builder/scripts/check_gwe_adv.py", "_t_gweadv")
    ws = tmp("mwe")
    p = ws / "gwe.mwe"
    p.write_text("BEGIN options\n  FLOW_PACKAGE_NAME maw-1\nEND options\n\nBEGIN packagedata\n  1  11.0  0.5  0.1\n"
                 "END packagedata\n\nBEGIN period  1\n  1  RATE  18.0\nEND period  1\n\nBEGIN period  2\n"
                 "  1  RATE  11.0\nEND period  2\n")
    f = A.Feature(ws, "MWE6", p, "MWE-1", [])
    vals = [float(v) for n, k, v in f.all_settings if k == "RATE"]
    assert vals == [18.0, 11.0] and f.settings[(1, "RATE")] == "11.0", (vals, f.settings)


# ------------------------------------------------------------------------------------------------ 9. estimates
def test_estimate():
    import estimate_check as E
    ws = tmp("est")
    (ws / "answer.json").write_text(json.dumps({"h_m": 31.5, "q_m3_per_d": 167400.0, "s_m": 0.5, "c_m": 2.0}))
    (ws / "estimate.json").write_text(json.dumps({
        "h_m": {"value": 30.0, "method": "Dupuit between two fixed heads", "inputs": {"K": "4 m/d"}},
        "q_m3_per_d": {"estimate": 167400.0, "method": "analytic daily balance of one linear store",
                       "inputs": {"S": "5e-4"}},
        "s_m": {"estimate": 0.4, "method": "Theis at r = 50 m"},
        "c_m": {"estimate": 2.0, "method": "the model's value", "inputs": {"x": "1"}}}))
    res = E.check(ws)
    it = {x.get("key"): x for x in res["items"] if x.get("key")}
    assert it["q_m3_per_d"]["tag"] == "INFO" and res["keys"]["h_m"]["ok"], res["text"]
    assert it["s_m"]["tag"] == "WARN" and '"inputs": {"<name>": "<value unit>"}' in it["s_m"]["message"], res["text"]
    assert it["c_m"]["tag"] == "WARN" and "equals the model" in it["c_m"]["message"], res["text"]


# ------------------------------------------------------------------------------------------------ 10. placement
def test_placement():
    import placement_statement as PS
    ws = tmp("plc")
    sim = flopy.mf6.MFSimulation(sim_name="p", sim_ws=str(ws), exe_name=exe())
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    flopy.mf6.ModflowIms(sim)
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    delr = [2.0] + [10.0] * 9                                            # a narrow boundary column (half-cells)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=10, ncol=10, delr=delr, delc=10.0, top=10.0, botm=0.0,
                            length_units="METERS")
    flopy.mf6.ModflowGwfnpf(g, k=5.0)
    flopy.mf6.ModflowGwfic(g, strt=5.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, i, 0), 5.0] for i in range(10)], pname="CHD-1")
    flopy.mf6.ModflowGwfrcha(g, recharge=0.254 / 365.0, pname="RCHA-1")
    flopy.mf6.ModflowGwfoc(g, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    run(ws)
    (ws / ".request.md").write_text("Fixed heads on the west shore line. Recharge 10 inches per year (use 365 days "
                                    "per year).\n")
    line = [[0.4 + (2.6 if i % 2 else 0.0), 100.0 - 5.0 * i] for i in range(21)]     # wiggles into column 2
    feats = {"features": [
        {"name": "shore", "request": "fixed heads on the west shore", "location": {"line": line},
         "package": "CHD-1", "values": {"head": 5.0}},
        {"name": "recharge", "request": "10 in/yr", "location": {"polygon": [[0, 0], [92, 0], [92, 100], [0, 100]]},
         "package": "RCHA-1", "values": {"recharge": "10 in/yr"}}]}
    (ws / "placement.json").write_text(json.dumps(feats))
    res = PS.check(ws)
    assert not [x for x in res["items"] if x["tag"] in ("WARN", "FAIL")], res["text"]
    assert "on the domain boundary" in res["text"], res["text"]
    flopy_chd = ws / "gwf.chd"
    s = flopy_chd.read_text()
    flopy_chd.write_text(s.replace("  1 5 1", "  1 5 6"))                # one CHD cell moved off the line
    res = PS.check(ws)
    assert [x for x in res["items"] if x["tag"] == "WARN"], res["text"]
    import statement_util as SU
    from shapely.geometry import LineString
    g = SU.grid_of(ws, "gwf")
    assert g.boundary_line_cells(LineString([(0.0, 52.0), (92.0, 52.0)])) is None, \
        "a line across the domain whose two ends lie on the outline is no boundary line (haiku HHT04 river)"
    assert g.boundary_line_cells(LineString([(0.0, 100.0), (0.0, 0.0)])), "the west edge is"
    # DISU vertices printed with 4 decimals
    D = load(SKILLS / "disu-builder/scripts/check_disu.py", "_t_disu")
    polys = [np.array([[0, 0], [666.6667, 0], [666.6667, 1066.6667], [0, 1066.6667]], float)]
    r = D._vertex_rounding(polys)
    assert abs(r - 5e-5) < 1e-12, r


# ------------------------------------------------------------------------------------------------ 11. head-type text
def test_zdisplace():
    import answer as A
    import provenance as P
    ws = tmp("zdis")
    sim = flopy.mf6.MFSimulation(sim_name="z", sim_ws=str(ws), exe_name=exe())
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="DAYS")
    flopy.mf6.ModflowIms(sim)
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=3, ncol=3, delr=10.0, delc=10.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(g, k=5.0)
    flopy.mf6.ModflowGwfic(g, strt=5.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, 0), 5.0]])
    flopy.mf6.ModflowGwfoc(g, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    run(ws)
    vals = np.arange(9, dtype=float) * 0.01
    with open(ws / "gwf.csub.zdis", "wb") as fh:                         # a head-type record, text CSUB-ZDISPLACE
        np.array([1, 1], np.int32).tofile(fh)
        np.array([1.0, 1.0], np.float64).tofile(fh)
        fh.write(b"  CSUB-ZDISPLACE")
        np.array([3, 3, 1], np.int32).tofile(fh)
        vals.tofile(fh)
    A.note_provenance(ws, "z_m", [dict(file="gwf.csub.zdis", variable="CSUB-ZDISPLACE", cell=[1, 2, 2], time=1.0)])
    A.write_answer(ws, {"z_m": float(vals[4])})        # v2.7: note_provenance first
    res = P.check(ws)
    assert res["keys"]["z_m"]["status"] == "ok", res["text"]


CASES = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]


def main(argv=None) -> int:
    global KEEP
    args = list(sys.argv[1:] if argv is None else argv)
    KEEP = "--keep" in args
    sel = args[args.index("-k") + 1] if "-k" in args else None
    bad = 0
    for f in CASES:
        if sel and sel not in f.__name__:
            continue
        try:
            f()
            print(f"PASS {f.__name__}")
        except AssertionError as e:
            bad += 1
            print(f"FAIL {f.__name__}: {str(e)[:2000]}")
        except Exception as e:  # noqa: BLE001
            bad += 1
            import traceback
            print(f"ERROR {f.__name__}: {type(e).__name__}: {e}\n{traceback.format_exc()[-1500:]}")
    if not KEEP:
        for d in _TMP:
            shutil.rmtree(d, ignore_errors=True)
    print(f"test_v263_fixes: {len(CASES) if not sel else 'selected'} cases, {bad} failed")
    return 1 if bad else 0


def teardown_module(module):  # pytest
    if not KEEP:
        for d in _TMP:
            shutil.rmtree(d, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())

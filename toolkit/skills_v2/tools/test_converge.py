"""Tests of tools/converge.py on small models built with flopy in a temp folder (MF6 6.8.1, flopy 3.11; ~20 s).

  units     dt_max and the nested refinement (2 x NSTP, sqrt(TSMULT): every baseline time exists in the finer run),
            OC rewriting (FIRST / FREQUENCY / STEPS), IMS tightening (values present, absent, no block at all)
  flow      a pumping test (steady period + transient period, heads saved every step, an OBS file, arrays in
            OPEN/CLOSE files): 200 steps pass; 2 steps are flagged (WARN or FAIL, exit code 1 on FAIL) with the cell,
            the time and the fix in the message; the solver's folder is byte-identical afterwards and the scratch
            folder is gone
  times     judged times: 12 one-step periods (the first 4 transient steps are not judged), a 3-step run (judged
            at its end), --cell (only that cell is judged)
  steady    a steady-state model: the time-step test is [SKIP]ped, the solver test runs
  solver    the same steady model stopped by a closure of 5 m after one sweep: the tighter closure is flagged
  extend    a transient run read far from steady state is flagged with --extend; a long one passes; a run whose
            last period is steady is skipped
  transport GWF + GWT in one simulation, SAVE ... FREQUENCY: concentrations and heads compared at the saved times
  ats       ATS active: the time-step test is skipped with the reason
  budget    variants that do not fit the time budget are [SKIP]ped with what to do; a run slower than the budget
            is not tested at all
  workspace two simulations of one kind under WS: the last one run is tested (as finish_gate); --all-sims: both
  newton    the triggered formulation check: HPK01 in small (a layer-1 cell above a MAW well dries) WARNs with the
            MAW head under both formulations and asks for a reasoned choice; a full cell with the well-bore head
            below its top triggers too; a Newton model, a confined model and a small WEL do not trigger (no rerun);
            a dry cell above a WEL triggers; the IMS rewrite for Newton

Run:  PYTHONNOUSERSITE=1 python skills_v2/tools/test_converge.py [--exe .bin/mf6] [--keep DIR] [--only flow,steady]
      PYTHONNOUSERSITE=1 python -m pytest skills_v2/tools/test_converge.py   (same tests; mf6: $MF6_EXE or the default)
Exit code 1 if any check fails.
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import json
import math
import os
import shutil
import sys
import tempfile
import time
import traceback
from pathlib import Path

sys.dont_write_bytecode = True

import flopy  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import converge as C  # noqa: E402

EXE = None
FAILS, CHECKS = [], [0]


def check(ok, what: str):
    CHECKS[0] += 1
    if not ok:
        FAILS.append(what)
        print(f"    FAILED: {what}")


def digest(d: Path) -> str:
    h = hashlib.sha1()
    for p in sorted(d.rglob("*")):
        if p.is_file():
            h.update(str(p.relative_to(d)).encode())
            h.update(p.read_bytes())
    return h.hexdigest()


def run(sim) -> bool:
    ok, _ = sim.run_simulation(silent=True)
    return ok


# ------------------------------------------------------------------------------------------------ models
def flow_model(ws: Path, nstp: int = 200, tsmult: float = 1.0, perlen: float = 0.02, steady_only: bool = False,
               external: bool = False, loose: bool = False, last_steady: bool = False, ats: bool = False,
               write_only: bool = False, close: tuple = (1e-9, 1e-9, 1e-7), periods: list | None = None):
    """21 x 21 confined cells of 50 m (T 500 m2/d, S 1e-4), fixed head 10 m on the west and east columns, a well
    of -2000 m3/d in the centre. Period 1 steady without pumping, period 2 transient with pumping (the drawdown
    is near steady state after about 0.1 d)."""
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=EXE)
    per = [(1.0, 1, 1.0)] if steady_only else [(1.0, 1, 1.0), (perlen, nstp, tsmult)]
    if periods:                                              # a steady period, then these transient periods
        per = [(1.0, 1, 1.0)] + list(periods)
    if last_steady:
        per.append((1.0, 1, 1.0))
    kw = {}
    if ats:
        kw = {"ats_perioddata": [(1, perlen / nstp, 1e-6, perlen, 2.0, 5.0)]}
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(per), perioddata=per, **kw)
    if loose:
        flopy.mf6.ModflowIms(sim, outer_dvclose=5.0, outer_maximum=1, inner_dvclose=5.0, rcloserecord=[1e9, "strict"],
                             inner_maximum=1, linear_acceleration="CG")
    else:
        flopy.mf6.ModflowIms(sim, outer_dvclose=close[0], inner_dvclose=close[1], rcloserecord=[close[2], "strict"],
                             outer_maximum=50, inner_maximum=200)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=21, ncol=21, delr=50.0, delc=50.0, top=0.0, botm=-25.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=20.0, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    if not steady_only:
        flopy.mf6.ModflowGwfsto(gwf, ss=4e-6, sy=0.1, iconvert=0,
                                steady_state={0: True, **({2: True} if last_steady else {})}, transient={1: True})
    chd = [((0, i, 0), 10.0) for i in range(21)] + [((0, i, 20), 8.0 if steady_only else 10.0) for i in range(21)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    if not steady_only:
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [], 1: [((0, 10, 10), -2000.0)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    flopy.mf6.ModflowUtlobs(gwf, continuous={"gwf.obs.csv": [("h_near", "HEAD", (0, 10, 12)),
                                                              ("dd_far", "DRAWDOWN", (0, 10, 16)),
                                                              ("q_well", "FLOW-JA-FACE", (0, 10, 10), (0, 10, 11))]})
    if external:
        sim.set_all_data_external()
    sim.write_simulation(silent=True)
    if not write_only:
        assert run(sim), f"{ws} did not run"
    return sim


def well_model(ws: Path, q: float = -8000.0, newton: bool = False, icelltype: int = 1, well: str = "maw"):
    """Two layers (32 - 22 m, K 8 m/d; 22 to -18 m, K 20 m/d), 21 x 21 cells of 50 m, fixed heads of 27 m on the
    edges, steady; a well screened in layer 2 under the centre (MAW THIEM, radius 0.254 m, or WEL). At Q = -8000
    m3/d and convertible layers the layer-1 cell above the well dries under the standard formulation and the MAW
    well-bore head is 14.12 m (standard) vs 14.78 m (Newton) (HPK01 in small)."""
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=EXE)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=[1e-6, "strict"],
                         outer_maximum=200, inner_maximum=300, linear_acceleration="BICGSTAB" if newton else "CG")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="UNDER_RELAXATION" if newton else None)
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=21, ncol=21, delr=50.0, delc=50.0, top=32.0, botm=[22.0, -18.0])
    flopy.mf6.ModflowGwfnpf(gwf, k=[8.0, 20.0], icelltype=icelltype)
    flopy.mf6.ModflowGwfic(gwf, strt=27.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((k, i, j), 27.0) for k in (0, 1) for i in range(21)
                                                     for j in range(21) if i in (0, 20) or j in (0, 20)])
    if well == "maw":
        flopy.mf6.ModflowGwfmaw(gwf, head_filerecord="gwf.maw.hds", packagedata=[(0, 0.254, -18.0, 27.0, "THIEM", 1)],
                                connectiondata=[(0, 0, (1, 10, 10), 22.0, -18.0, 0.0, 0.0)],
                                perioddata={0: [(0, "rate", q)]})
    else:
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data={0: [((1, 10, 10), q)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    assert run(sim), f"{ws} did not run"
    return sim


def transport_model(ws: Path, nstp: int):
    """A 1-D column (60 cells of 1 m, v = 0.5 m/d, alpha_L 1 m), C = 1 at the inlet, 60 d: GWF + GWT in one
    simulation; concentrations saved every 5th step."""
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=EXE)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(60.0, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-9, inner_dvclose=1e-9,
                               rcloserecord=[1e-8, "strict"])
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=60, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 1.885, 1.0), ((0, 0, 59), 1.0, 0.0)],
                            auxiliary=["CONCENTRATION"], pname="CHD-1")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB", outer_dvclose=1e-9,
                                inner_dvclose=1e-9, rcloserecord=[1e-8, "strict"])
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=60, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtadv(gwt, scheme="UPSTREAM")
    flopy.mf6.ModflowGwtdsp(gwt, alh=1.0, ath1=0.1)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("CHD-1", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn",
                           saverecord=[("CONCENTRATION", "FREQUENCY", 5), ("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    assert run(sim), f"{ws} did not run"
    return sim


def tags(lines, tag, part=""):
    return [l for l in lines if l.startswith(f"[{tag}]") and part in l]


def cli(*argv) -> tuple[int, str]:
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = C.main([str(x) for x in argv] + (["--exe", EXE] if EXE else []))
    return rc, buf.getvalue()


# ------------------------------------------------------------------------------------------------ tests
def test_units(root: Path):
    check(abs(C.dt_max(2.0, 30, 1.2) - 0.33474) < 1e-4, "dt_max(2, 30, 1.2) = 0.3347")
    check(abs(C.dt_max(2.0, 60, math.sqrt(1.2)) / C.dt_max(2.0, 30, 1.2) - 0.523) < 2e-3, "largest step x 0.52")
    check(C.dt_max(5.0, 10, 1.0) == 0.5 and C.dt_max(5.0, 1, 1.5) == 5.0, "dt_max uniform / one step")
    check(abs(C.dt_max(1.0, 5000, 1.2) - (0.2 / 1.2)) < 1e-9, "dt_max without overflow")

    def grid(L, n, m):
        d = L / n if m == 1 else L * (m - 1) / (m ** n - 1)
        t, out = 0.0, []
        for _ in range(n):
            t += d
            out.append(t)
            d *= m
        return np.array(out)
    for m in (1.0, 1.2, 0.9):
        a, b = grid(2.0, 30, m), grid(2.0, 60, math.sqrt(m))
        check(np.allclose(a, b[1::2], rtol=1e-12), f"nested time grid at TSMULT {m}")
    oc = ["BEGIN options", "  HEAD FILEOUT a.hds", "END options", "", "BEGIN period 1", "  SAVE HEAD FIRST",
          "  SAVE HEAD FREQUENCY 5", "  PRINT BUDGET LAST", "END period 1", "BEGIN period 3", "  SAVE HEAD STEPS 2 7",
          "END period 3"]
    new = C.refine_oc(oc, 4, [1, 2, 2, 1])
    txt = " ".join(" ".join(l.split()) for l in new)
    check("BEGIN period 1 SAVE HEAD FIRST SAVE HEAD FREQUENCY 5 PRINT BUDGET LAST END period 1" in txt, "OC period 1")
    check("BEGIN period 2 SAVE HEAD STEPS 2 SAVE HEAD FREQUENCY 10 PRINT BUDGET LAST END period 2" in txt,
          "OC period 2 (refined, settings carried over)")
    check("BEGIN period 3 SAVE HEAD STEPS 4 14 END period 3" in txt, "OC period 3 STEPS doubled")
    check("BEGIN period 4 SAVE HEAD STEPS 2 7 END period 4" in txt, "OC period 4 back to the base steps")
    check(C.refine_oc(["BEGIN period 1", "  SAVE HEAD ALL", "  SAVE BUDGET LAST", "END period 1"], 2, [2, 2]) is None,
          "OC with ALL / LAST only is left alone")
    ims = ["BEGIN options", "  COMPLEXITY moderate", "END options", "BEGIN nonlinear", "  OUTER_DVCLOSE 1e-5",
           "END nonlinear", "BEGIN linear", "  inner_rclose 1e-4 strict", "END linear"]
    new, chg = C.tighten_ims(ims, 100.0, 50.0)
    txt = " ".join(" ".join(l.split()) for l in new).upper()
    want = {"OUTER_DVCLOSE": (1e-5, 1e-7), "INNER_DVCLOSE": (1e-2, 1e-4), "INNER_RCLOSE": (1e-4, 1e-6),
            "OUTER_MAXIMUM": (50, 100), "INNER_MAXIMUM": (100, 300)}
    check(all(np.allclose(chg[k], v, rtol=1e-12) for k, v in want.items()), f"IMS values {chg}")
    check("BEGIN NONLINEAR OUTER_DVCLOSE 1.00000000E-07 OUTER_MAXIMUM 100 END NONLINEAR" in txt and
          "BEGIN LINEAR INNER_RCLOSE 1.00000000E-06 STRICT INNER_DVCLOSE 1.00000000E-04 INNER_MAXIMUM 300 END LINEAR"
          in txt, f"IMS lines rewritten: {txt}")
    new, chg = C.tighten_ims(["BEGIN options", "END options"], 100.0, 1000.0)
    check(np.allclose(chg["OUTER_DVCLOSE"], (1e-3, 1e-5)) and sum("BEGIN" in l for l in new) == 3,
          "IMS without blocks")
    _, chg = C.tighten_ims(["BEGIN nonlinear", "  OUTER_DVCLOSE 1e-9", "END nonlinear"], 100.0, 1000.0)
    check(chg["OUTER_DVCLOSE"] == (1e-9, 1e-9), "DVCLOSE not pushed below 1e-11 x the largest value")
    obs = ["BEGIN continuous FILEOUT o.csv", "  h1 HEAD 1 2 3", "  q1 chd 1 2 3", "END continuous",
           "BEGIN continuous FILEOUT o.bin BINARY", "  h2 head 1 1 1", "END continuous"]
    check(C.read_obs(obs) == [("o.csv", False, {"H1": "HEAD", "Q1": "CHD"}), ("o.bin", True, {"H2": "HEAD"})],
          "OBS blocks")


def test_flow(root: Path):
    fine = root / "flow_fine"
    flow_model(fine, nstp=200, external=True)
    before = digest(fine)
    tmp0 = set(os.listdir(tempfile.gettempdir()))
    R = C.test_sim(fine, exe=EXE)
    check(digest(fine) == before, "the solver's folder is unchanged")
    check(not [x for x in set(os.listdir(tempfile.gettempdir())) - tmp0 if x.startswith("converge_")],
          "the scratch folder is removed")
    check(R["status"] == "tested" and R["variants"]["time"]["status"] == "done"
          and R["variants"]["solver"]["status"] == "at_limit", f"fine model tested ({R.get('why')})")
    check(R["base"].get("reference_seconds") is not None and not R["info"]
          and all(i["ref"] == "start" for i in R["variants"]["time"]["items"]),
          "changes are measured from the state at the start of the transient period")
    L = C.read_layout(fine)
    check(len(L.dv) == 1 and len(L.obs) == 1 and any(f.endswith(".txt") for f in L.inputs),
          f"layout: head file, OBS csv, OPEN/CLOSE files ({len(L.inputs)} inputs)")
    lines = C.verdict(R)
    rel_fine = C.variant_worst(R["variants"]["time"])[0]
    check(not tags(lines, "FAIL") and not tags(lines, "WARN") and rel_fine < 0.01, f"200 steps pass ({rel_fine:.3%})")
    items = {i["var"]: i for i in R["variants"]["time"]["items"]}
    check(set(items) == {"head", "obs"} and items["head"]["n_times"] == 150 and items["obs"]["n_times"] == 201,
          "heads (150 of 201 saved times) and the OBS csv (201 rows) compared")
    ok = tags(lines, "INFO", "solver closure: ok, not tested")
    check(len(ok) == 1 and "already at the limit" in ok[0],
          "closure 1e-9 for heads of 10 m: nothing to tighten, reported as [INFO]")
    check(L.obs[0]["types"] == {"H_NEAR": "HEAD", "DD_FAR": "DRAWDOWN", "Q_WELL": "FLOW-JA-FACE"},
          f"OBS types read through OPEN/CLOSE: {L.obs[0]['types']}")

    coarse = root / "flow_coarse"
    flow_model(coarse, nstp=2)
    Rc = C.test_sim(coarse, exe=EXE)
    lc = C.verdict(Rc)
    rel = C.variant_worst(Rc["variants"]["time"])[0]
    flagged = tags(lc, "FAIL", "time steps") + tags(lc, "WARN", "time steps")
    check(rel > 0.03 and rel > 10 * rel_fine and len(flagged) == 1,
          f"2 steps are flagged ({rel:.2%} vs {rel_fine:.3%})")
    msg = flagged[0] if flagged else ""
    check("2 -> 5 steps" not in msg and "3 -> 5 steps" in msg and "cell (1, " in msg and "t = 1.02 days" in msg
          and "refine the time steps" in msg and "% of" in msg, f"message names steps, cell, time, fix: {msg[:160]}")
    rc, out = cli(coarse, "--fail", 0.03, "--only", "time")
    check(rc == 1 and "[FAIL]" in out and "-> FAIL" in out, "exit code 1 on FAIL")
    rc, out = cli(coarse, "--warn", 0.9, "--fail", 0.95)
    check(rc == 0 and "-> PASS" in out, "exit code 0 without FAIL")
    j = root / "coarse.json"
    rc, out = cli(coarse, "--warn", 0.001, "--fail", 0.9, "--json", j)
    check(rc == 0 and "[WARN]" in out and "-> FLAGGED" in out and json.loads(j.read_text())["results"], "WARN, --json")


def test_times(root: Path):
    """Judged times: period ends, without the first 4 transient steps unless the run ends there; --cell."""
    ws = root / "one_step_periods"
    flow_model(ws, periods=[(0.002, 1, 1.0)] * 12)           # 12 periods of one coarse step each
    R = C.test_sim(ws, exe=EXE, only=("time",), series=True)
    it = next(i for i in R["variants"]["time"]["items"] if i["var"] == "head")
    w, ser = it["worst"]["ends"]["0.1"], it["series"]
    first, fifth = ser[1][4], ser[5][4]                      # rel at the 1st and the 5th transient step
    check(len(ser) == 13 and w["kper"] >= 6 and first > 2 * w["rel"] and abs(fifth - w["rel"]) < 1e-3 * fifth,
          f"first 4 transient steps are not judged (step 1: {first:.1%}, judged: {w['rel']:.1%} in period {w['kper']})")
    ws = root / "three_steps"
    flow_model(ws, nstp=3, perlen=0.006)
    R3 = C.test_sim(ws, exe=EXE, only=("time",))
    w3 = next(i for i in R3["variants"]["time"]["items"] if i["var"] == "head")["worst"]["ends"]["0.1"]
    check((w3["kper"], w3["kstp"]) == (2, 3) and w3["rel"] > 0.03, "a run that ends within those steps is judged there")
    far = C.test_sim(ws, exe=EXE, only=("time",), cells=[(1, 11, 2)])
    near = C.test_sim(ws, exe=EXE, only=("time",), cells=[(1, 11, 11)])
    wf = C.variant_worst(far["variants"]["time"], cells=True)[1]
    wn = C.variant_worst(near["variants"]["time"], cells=True)[1]
    check(wf["where"] == "cell (1, 11, 2)" and wn["where"] == "cell (1, 11, 11)" and wn["kind"] == "local"
          and wn["floor"] == C.FLOOR_CELL and wn["d"] > 5 * wf["d"]
          and [i["var"] for i in near["variants"]["time"]["items"]] == ["head"],
          f"--cell judges that cell only, by its own change ({wn['d']:.3g} vs {wf['d']:.3g}); OBS files are left out")
    rc, out = cli(ws, "--only", "time", "--cell", "1,11,11", "--fail", 0.9, "--warn", 0.9)
    check(rc == 0 and "cell (1, 11, 11)" in out, "--cell on the command line")
    try:
        with contextlib.redirect_stderr(io.StringIO()):
            cli(ws, "--cell", "0,1")
        check(False, "--cell 0,1 is refused")
    except SystemExit:
        check(True, "--cell 0,1 is refused")


def test_steady(root: Path):
    ws = root / "steady"
    flow_model(ws, steady_only=True, close=(1e-5, 1e-6, 1e-3))
    R = C.test_sim(ws, exe=EXE, extend=True, keep=True, scratch=root)
    nam = Path(R["scratch"], "solver", *C.NEST, "steady", "mfsim.nam").read_text()
    ims = Path(R["scratch"], "solver", *C.NEST, "steady", "sim.ims").read_text()
    check("CONTINUE" in nam and "CONTINUE" not in (ws / "mfsim.nam").read_text() and "1.00000000E-07" in ims,
          "solver variant: CONTINUE and the tighter criteria are written in the copy only")
    check(not Path(R["scratch"], "start").exists(), "steady: no reference run")
    shutil.rmtree(R["scratch"])
    lines = C.verdict(R)
    check(len(tags(lines, "SKIP", "time steps: no transient stress period")) == 1, "steady: time-step test skipped")
    check(len(tags(lines, "SKIP", "longer run: the last stress period is steady state")) == 1, "steady: extend skipped")
    check(len(tags(lines, "INFO", "solver closure: ok")) == 1 and not tags(lines, "FAIL") and not tags(lines, "WARN"),
          "steady: solver test passes")
    w = next(i for i in R["variants"]["solver"]["items"] if i["var"] == "head")["worst"]["ends"]["0.1"]
    check(w["kind"] == "range" and abs(w["scale"] - 2.0) < 1e-6, "steady: scale is the head range (2 m)")


def test_solver(root: Path):
    ws = root / "loose"
    flow_model(ws, steady_only=True, loose=True)
    R = C.test_sim(ws, exe=EXE)
    lines = C.verdict(R)
    rel = C.variant_worst(R["variants"]["solver"])[0]
    hit = tags(lines, "FAIL", "solver closure")
    check(rel is not None and rel > 0.05 and len(hit) == 1 and "tighten the IMS closure" in hit[0]
          and "OUTER_DVCLOSE 5 -> 0.05" in hit[0], f"loose closure flagged ({rel})")


def test_extend(root: Path):
    short = root / "ext_short"
    flow_model(short, nstp=100, perlen=0.005)
    R = C.test_sim(short, exe=EXE, extend=True, only=("extend",))
    lines = C.verdict(R)
    rel = C.variant_worst(R["variants"]["extend"])[0]
    hit = tags(lines, "FAIL", "longer run")
    check(rel > 0.05 and len(hit) == 1 and "not a steady state" in hit[0] and "1.005 -> 1.01" in hit[0]
          and "100 more steps" in hit[0] and "at the end of the run (t = 1.005 -> 1.01 days)" in hit[0],
          f"unsteady final state flagged ({rel:.1%})")
    long = root / "ext_long"
    flow_model(long, nstp=100, perlen=5.0, tsmult=1.1)
    R = C.test_sim(long, exe=EXE, extend=True, only=("extend",))
    rel = C.variant_worst(R["variants"]["extend"])[0]
    check(rel < 1e-3 and tags(C.verdict(R), "INFO", "longer run: ok"), f"steady final state passes ({rel:.2g})")
    check("11 more steps" in R["variants"]["extend"]["detail"],
          "a geometric last period is continued in steps of its largest step: " + R["variants"]["extend"]["detail"])
    last = root / "ext_last_steady"
    flow_model(last, nstp=5, last_steady=True)
    R = C.test_sim(last, exe=EXE, extend=True)
    check(R["variants"]["extend"]["status"] == "skipped" and R["variants"]["time"]["status"] == "done"
          and R["tdis"]["transient_periods"] == 1, "last period steady: extend skipped, time test made")


def test_transport(root: Path):
    ws = root / "gwt"
    transport_model(ws, nstp=20)
    R = C.test_sim(ws, exe=EXE)
    V = R["variants"]["time"]
    items = {i["var"]: i for i in V.get("items", [])}
    check(V["status"] == "done" and set(items) == {"head", "concentration"}, f"heads and concentrations compared {V}")
    check(items["concentration"]["n_times"] == 4 and items["head"]["n_times"] == 1,
          "FREQUENCY 5 of 20 steps -> the same 4 times in the 40-step run")
    rel, w0, it0 = C.variant_worst(V)
    w = C.variant_worst(V, scope="all")[1]
    check(0.002 < rel < 0.5 and w["time"] in (15.0, 30.0, 45.0, 60.0), f"transport change {rel:.2%} at t = {w['time']}")
    loc = C.variant_worst(V, floor=C.FLOOR)                  # every item at the floor of the heads
    check(it0["var"] == "concentration" and w0["floor"] == C.FLOOR_TRANSPORT == 1.0 and w0["kind"] in ("floor", "local")
          and abs(w0["scale"] - it0["change_max"]) < 1e-12 and C.item_floor(items["head"]) == C.FLOOR == 0.1
          and loc[0] >= rel and loc[1]["scale"] <= w0["scale"],
          f"concentrations are scaled by the largest change of the run ({rel:.2%}; by the cell's own: {loc[0]:.2%})")
    check(C.variant_worst(R["variants"]["solver"])[0] < 1e-4, "transport solver test passes")
    lt = C.verdict(R, warn_other=rel / 2, fail_other=rel * 0.9)
    lh = C.verdict(R, warn=1e-9, fail=1e-8)
    check(tags(lt, "FAIL", "time steps: twice the time steps") and "concentration" in tags(lt, "FAIL")[0]
          and not tags(lh, "FAIL", "concentration") and not tags(C.verdict(R, warn_other=rel * 1.1), "WARN"),
          "concentrations are judged by their own thresholds (--warn-other / --fail-other)")


def test_ats(root: Path):
    ws = root / "ats"
    flow_model(ws, nstp=20, ats=True, close=(1e-5, 1e-6, 1e-3))
    R = C.test_sim(ws, exe=EXE)
    lines = C.verdict(R)
    check(R["tdis"]["ats"] and len(tags(lines, "SKIP", "time steps: ATS")) == 1, f"ATS: time test skipped {lines[:1]}")
    check(R["variants"]["solver"]["status"] == "done", "ATS: solver test still made")


def test_budget(root: Path):
    ws = root / "budget"
    flow_model(ws, nstp=400, write_only=True)            # never run: no run time known beforehand
    R = C.test_sim(ws, exe=EXE, budget_s=0.02)
    lines = C.verdict(R)
    check(len(tags(lines, "SKIP", "time budget")) == 2
          and all("raise --budget-s" in l for l in lines if "formulation" not in l),
          f"variants that do not fit are skipped: {lines}")
    lst = ws / "mfsim.lst"
    lst.write_text(" Elapsed run time:  1 Hours, 2 Minutes, 3.500 Seconds\n Normal termination of simulation.\n")
    check(C.prev_seconds(ws) == 3723.5, "run time read from mfsim.lst")
    R = C.test_sim(ws, exe=EXE, budget_s=300)
    check(R["status"] == "skipped" and "3724 s" in R["why"] and tags(C.verdict(R), "SKIP", "not tested"),
          f"a run slower than the budget is not tested: {R['why']}")


def test_workspace(root: Path):
    ws = root / "ws"
    flow_model(ws / "a", nstp=2)
    time.sleep(1.1)
    flow_model(ws / "b", nstp=200)
    (ws / "answer.json").write_text('{"x": 1.0}')
    rc, out = cli(ws, "--only", "time", "--fail", 0.03)
    check(rc == 0 and "  b: gwf gwf" in out and "  a: gwf gwf" not in out and "testing 1" in out,
          "workspace: the last simulation run is tested")
    rc, out = cli(ws, "--only", "time", "--fail", 0.03, "--all-sims")
    check(rc == 1 and "[FAIL] a: time steps" in out and "2 simulation(s)" in out, "--all-sims tests both")
    rc, out = cli(ws, "--sim", "a", "--only", "time", "--fail", 0.03)
    check(rc == 1 and "1 simulation(s)" in out, "--sim DIR")
    rc, out = cli(root / "nowhere_dir_without_sims_xyz")
    check(rc == 0 and "[SKIP] no simulation" in out, "no simulation: SKIP, exit 0")


def test_newton(root: Path):
    """The triggered formulation check (newton_check.py): HPK01 in small."""
    ims = ["BEGIN options", "  COMPLEXITY simple", "END options", "BEGIN nonlinear", "  UNDER_RELAXATION NONE",
           "END nonlinear", "BEGIN linear", "  LINEAR_ACCELERATION cg", "END linear"]
    new, ur, bt = C._ims_newton(C.tighten_ims(ims, 1.0, None, None)[0])
    txt = " ".join(" ".join(l.split()) for l in new).upper()
    check("LINEAR_ACCELERATION BICGSTAB" in txt and "CG" not in txt.split() and "UNDER_RELAXATION DBD" in txt
          and "UNDER_RELAXATION NONE" not in txt and "BACKTRACKING_NUMBER 20" in txt and "OUTER_DVCLOSE 1.00000000E-03"
          in txt and not ur and not bt, f"IMS for Newton: BICGSTAB, DBD, backtracking, criteria kept: {txt}")
    new, ur, bt = C._ims_newton(["BEGIN nonlinear", "  UNDER_RELAXATION SIMPLE", "  BACKTRACKING_NUMBER 5",
                                 "END nonlinear", "BEGIN linear", "END linear"])
    check(ur and bt and sum("UNDER_RELAXATION" in l for l in new) == 1, "an under-relaxation already set is kept")

    ws = root / "nt_maw"
    well_model(ws)
    before = digest(ws)
    R = C.test_sim(ws, exe=EXE, only=("newton",))
    lines = C.verdict(R)
    w = tags(lines, "WARN", "formulation")
    V = R["variants"]["newton"]
    rel, rec, it = C.variant_worst(V)
    check(digest(ws) == before and V["status"] == "done" and len(w) == 1 and it["pkg"] == "MAW"
          and abs(rec["base"] - 14.12) < 0.02 and abs(rec["new"] - 14.78) < 0.02,
          f"standard formulation, a cell above the well dries: WARN with the MAW head 14.12 -> 14.78 m ({rel:.2%})")
    msg = w[0] if w else ""
    check("started wet end dry ((1, 11, 11) in the column of a pumping well)" in msg and "MAW" in msg
          and "1 cell(s) dry in this run are active under Newton" in msg, "the triggers and the dry cell are named")
    check("for a physical reason tied to the request" in msg and "state the choice and the reason" in msg
          and "Do not choose a starting head" in msg and "use newton" not in msg.lower()
          and "switch to newton" not in msg.lower(), "the message asks for a reasoned choice, not for Newton")
    rc, out = cli(ws, "--only", "newton")
    check(rc == 0 and "[WARN]" in out and "-> FLAGGED" in out, "a formulation WARN never makes the exit code 1")

    ws6 = root / "nt_maw_full"
    well_model(ws6, q=-6000.0)                           # no cell dries; the well-bore head is below the cell top
    R6 = C.test_sim(ws6, exe=EXE, only=("newton",))
    w6 = tags(C.verdict(R6), "WARN", "formulation")
    check(len(w6) == 1 and "well-bore head 17.74" in w6[0] and "dry" not in w6[0].split("The Newton")[0],
          "a full convertible MAW cell with the well-bore head below its top triggers (17.74 -> 18.00 m)")

    for name, kw, part in (("nt_newton", {"newton": True}, "use NEWTON"),
                           ("nt_confined", {"icelltype": 0}, "no convertible cell"),
                           ("nt_small", {"q": -500.0, "well": "wel"}, "no convertible cell that started wet")):
        wsx = root / name
        well_model(wsx, **kw)
        Rx = C.test_sim(wsx, exe=EXE)
        lx = C.verdict(Rx)
        check(Rx["variants"]["newton"]["status"] == "not_needed" and len(tags(lx, "INFO", part)) == 1
              and not tags(lx, "WARN") and not (root / name / "newton").exists(),
              f"{name}: no trigger, no rerun ({[l for l in lx if 'formulation' in l]})")
    wsw = root / "nt_wel"
    well_model(wsw, well="wel")                          # WEL: the dry cell above the well triggers the rerun
    Rw = C.test_sim(wsw, exe=EXE, only=("newton",))
    lw = [l for l in C.verdict(Rw) if "formulation" in l]
    check(Rw["variants"]["newton"]["status"] == "done" and "started wet end dry" in lw[0]
          and lw[0].startswith(("[WARN]", "[INFO]")), f"a dry cell above a WEL triggers the rerun: {lw[0][:120]}")


TESTS = {"units": test_units, "flow": test_flow, "times": test_times, "steady": test_steady, "solver": test_solver,
         "extend": test_extend,
         "transport": test_transport, "ats": test_ats, "budget": test_budget, "workspace": test_workspace,
         "newton": test_newton}


try:                                                     # under pytest: the same tests, one temp folder per module
    import pytest
except ImportError:                                      # pragma: no cover
    pytest = None

if pytest is not None:
    @pytest.fixture(scope="module")
    def root(tmp_path_factory):
        global EXE
        EXE = C.find_exe(os.environ.get("MF6_EXE"))
        return tmp_path_factory.mktemp("converge")

    @pytest.fixture(autouse=True)
    def _checks_pass():
        n = len(FAILS)
        yield
        assert len(FAILS) == n, "; ".join(FAILS[n:])


def main() -> int:
    global EXE
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--exe", default=None)
    ap.add_argument("--keep", type=Path, help="build the models here and keep them")
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    EXE = C.find_exe(a.exe)
    root = a.keep.resolve() if a.keep else Path(tempfile.mkdtemp(prefix="test_converge_"))
    root.mkdir(parents=True, exist_ok=True)
    only = [x for x in a.only.split(",") if x]
    t0 = time.time()
    try:
        for name, fn in TESTS.items():
            if only and name not in only:
                continue
            n0, f0, t1 = CHECKS[0], len(FAILS), time.time()
            try:
                fn(root)
            except Exception:  # noqa: BLE001
                FAILS.append(f"{name}: crashed\n{traceback.format_exc()}")
                print(traceback.format_exc())
            print(f"  {name:10s} {CHECKS[0] - n0:3d} checks, {len(FAILS) - f0} failed ({time.time() - t1:.1f} s)")
    finally:
        if not a.keep:
            shutil.rmtree(root, ignore_errors=True)
    print(f"test_converge: {CHECKS[0]} checks, {len(FAILS)} failed ({time.time() - t0:.0f} s) -> "
          f"{'FAIL' if FAILS else 'PASS'}")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())

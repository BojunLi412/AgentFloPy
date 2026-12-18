"""Self-test of the recipes: every recipe, its own cross-checks, check_all.py, check_recipes.py, and negative
controls built from realistic composition mistakes. Exit code 1 if anything does not behave as expected.

For each recipe in reference/:
  1. runs `python recipe_<name>.py --ws WS --exe MF6` as a user would (its cross-checks must all PASS,
     exit code 0, answer.json written),
  2. runs `python skills_v2/tools/check_all.py WS[/sub]` with the recipe's CHECK_ALL_ARGS: 0 FAIL, exit 0,
  3. runs scripts/check_recipes.py WS: 0 FAIL.
Negative controls (each must be caught where stated; details.md gives the numbers):
  N1 stream depletion, GWT without SFT (P1)            -> check_all [FAIL] stream leakage carries solute; check_recipes
  N2 lake network, rain on the lake as RCH (P3)         -> check_all [FAIL] recharge applied (check_props); check_recipes
  N3 lake network, INFLOW left on the main stem (P4)    -> recipe cross-check gauge flow FAILs; check_recipes WARN
  N4 vadose to stream, GWT porosity thts != sy (P6)     -> recipe solute balance FAILs; check_recipes [WARN] (also via check_all)
  N5 plume capture, PRT without the stop zone (P8)      -> check_all [FAIL] no particle passes through; check_recipes
  N6 ATES, injection T only in period 1 (P9)            -> check_all [FAIL] every inflow has a temperature; energy balance
  N7 coastal pumping, cold start from C = 0 (P11)       -> recipe salt mass balance FAILs
  N8 subsidence, no WEL block in winter (P12)           -> recipe schedule check FAILs (check_all passes: a miss)
  N9 two SFR packages, SFT block copied (P2)            -> check_all [FAIL] no SFT names FLOW_PACKAGE_NAME SFR-2; check_recipes
  N10 UZF + GWT without UZT, no MVR (P1)                -> check_all [FAIL] UZF recharge carries solute; check_recipes

Usage:
  python selftest.py [--exe PATH_TO_MF6] [--keep DIR] [--only NAME ...] [--jobs 2] [--no-negative]
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
REF = HERE.parent / "reference"
SKILLS = HERE.parents[1]
REPO = SKILLS.parent
CHECK_ALL = SKILLS / "tools" / "check_all.py"
CHECK_REC = HERE / "check_recipes.py"
RECIPES = ["stream_depletion_maw_gwt", "lake_stream_network", "vadose_to_stream", "plume_capture_prt",
           "ates_doublet", "coastal_pumping", "subsidence_pumping"]
ENV = None
RESULTS: list[tuple[str, bool, str]] = []


def env():
    import os
    return dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1")


def load(name):
    spec = importlib.util.spec_from_file_location(f"_recipe_{name}", REF / f"recipe_{name}.py")
    m = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = m
    spec.loader.exec_module(m)
    return m


def sh(cmd, timeout=3600):
    p = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, env=env(), timeout=timeout)
    return p.returncode, p.stdout + p.stderr


def lines(out, tag):
    return [l for l in out.splitlines() if l.startswith(f"[{tag}]")]


def record(name, ok, info):
    RESULTS.append((name, ok, info))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}  {info}", flush=True)


def check_all_calls(mod, ws):
    a = mod.CHECK_ALL_ARGS
    return [(ws, a)] if isinstance(a, list) else [(ws / sub, args) for sub, args in a.items()]


def run_check_all(ws, args, jobs):
    return sh([sys.executable, CHECK_ALL, ws, "--jobs", str(jobs), *args])


def valid(name, root, exe, jobs):
    mod = load(name)
    ws = root / name
    shutil.rmtree(ws, ignore_errors=True)
    t0 = time.time()
    rc, out = sh([sys.executable, REF / f"recipe_{name}.py", "--ws", ws, "--exe", exe])
    dt = time.time() - t0
    ans = json.loads((ws / "answer.json").read_text()) if (ws / "answer.json").exists() else {}
    cc = ans.get("cross_checks", [])
    record(f"{name}: recipe runs, cross-checks pass", rc == 0 and cc and all(c["pass"] for c in cc),
           f"{dt:.0f} s; " + "; ".join(f"{c['name']}: {c['info']}" for c in cc) if cc else out[-400:])
    for w, args in check_all_calls(mod, ws):
        rc, out = run_check_all(w, args, jobs)
        fails = lines(out, "FAIL")
        summ = next((l for l in out.splitlines() if l.startswith("check_all:")), "no summary")
        record(f"{name}: check_all {w.relative_to(root)} 0 FAIL", rc == 0 and not fails,
               summ + ("" if not fails else f"  {fails[:3]}"))
    rc, out = sh([sys.executable, CHECK_REC, ws])
    record(f"{name}: check_recipes 0 FAIL", rc == 0, next((l for l in out.splitlines()
                                                           if l.startswith("check_recipes:")), out[-300:]))
    return mod, ws


def cross(mod, ws, exe):
    ans = mod.answer(ws)
    try:
        cc = mod.cross_check(ws, ans, exe)
    except TypeError:
        cc = mod.cross_check(ws, ans)
    return ans, {n: (ok, i) for n, ok, i in cc}


def expect_cc_fail(tag, mod, ws, exe, key):
    ans, cc = cross(mod, ws, exe)
    hit = [(n, v) for n, v in cc.items() if key in n]
    ok = bool(hit) and not hit[0][1][0]
    record(tag + f": cross-check '{key}' FAILs", ok, hit[0][1][1] if hit else f"no cross-check {key!r}")
    return ans


def expect_tool(tag, tool, ws, text, jobs, status="FAIL", args=()):
    if tool == "check_all":
        rc, out = run_check_all(ws, list(args), jobs)
    else:
        rc, out = sh([sys.executable, CHECK_REC, ws])
    hit = [l for l in lines(out, status) if text in l]
    record(f"{tag}: {tool} [{status}] '{text}'", bool(hit), hit[0][:160] if hit else
           next((l for l in out.splitlines() if l.startswith(("check_all:", "check_recipes:"))), out[-200:]))


def expect_tool_pass(tag, tool, ws, jobs, args=()):
    """A miss: the tool passes although the model is wrong (documented, not a test failure if it passes)."""
    rc, out = run_check_all(ws, list(args), jobs) if tool == "check_all" else sh([sys.executable, CHECK_REC, ws])
    summ = next((l for l in out.splitlines() if l.startswith(("check_all:", "check_recipes:"))), "")
    record(f"{tag}: {tool} misses it (documented)", rc == 0, summ)


def negatives(root, exe, jobs, done):
    import flopy
    import numpy as np
    neg = root / "negative"
    neg.mkdir(exist_ok=True)

    def fresh(name):
        ws = neg / name
        shutil.rmtree(ws, ignore_errors=True)
        return ws

    if "stream_depletion_maw_gwt" in done:
        R = load("stream_depletion_maw_gwt")
        ws = fresh("N1_no_sft")
        R.run(R.build(ws, exe, sft=False))
        c = R.pumped_concentration(ws, package="MAW-1")
        print(f"  N1: pumped C without SFT {c:.4f} mg/L (with SFT 7.75)")
        expect_tool("N1 no SFT", "check_all", ws, "stream leakage carries solute", jobs)
        expect_tool("N1 no SFT", "check_recipes", ws, "has one SFT", jobs)
    if "lake_stream_network" in done:
        R = load("lake_stream_network")
        ws = fresh("N2_rain_as_rch")
        R.run(R.build(ws, exe, rain_as_rch=True))
        a = R.answer(ws)
        print(f"  N2: outlet wet/dry {a['lake_outlet_flow_m3_d']['wet']}/{a['lake_outlet_flow_m3_d']['dry']} m3/d "
              "(correct 4186.51/345.12)")
        expect_tool("N2 rain as RCH", "check_recipes", ws, "VERTICAL lake connection", jobs)
        expect_tool("N2 rain as RCH", "check_all", ws, "recharge applied", jobs, args=R.CHECK_ALL_ARGS)
        ws = fresh("N3_inflow_main")
        R.run(R.build(ws, exe, inflow_main=5000.0))
        expect_cc_fail("N3 INFLOW on the main stem", R, ws, exe, "gauge flow")
        expect_tool("N3 INFLOW on the main stem", "check_recipes", ws, "fed by MVR", jobs, status="WARN")
    if "vadose_to_stream" in done:
        R = load("vadose_to_stream")
        ws = fresh("N4_porosity_thts")
        R.run(R.build(ws, exe, porosity=R.THTS))
        expect_cc_fail("N4 porosity thts != sy", R, ws, exe, "solute mass balance")
        # a WARN since 2026-10-02: porosity and sy are both physical inputs a problem may state (bench HPK08)
        expect_tool("N4 porosity thts != sy", "check_recipes", ws, "porosity = STO sy", jobs, status="WARN")
        expect_tool("N4 porosity thts != sy", "check_all", ws, "porosity = STO sy", jobs, status="WARN")
    if "plume_capture_prt" in done:
        R = load("plume_capture_prt")
        ws = fresh("N5_no_stop_zone")
        shutil.copytree(root / "plume_capture_prt" / "gwf", ws / "gwf")
        mg = flopy.mf6.utils.MfGrdFile(str(ws / "gwf" / "gwf.dis.grb")).modelgrid
        R.run(R.build_prt(ws / "prt", exe, mg, stop_zone=False))
        a = R.answer(ws)
        print(f"  N5: particles ending in the well without the stop zone: {a['particles_in_well']} (with: 700)")
        expect_tool("N5 no stop zone", "check_all", ws, "no particle passes through the well cell", jobs,
                    args=R.CHECK_ALL_ARGS)
        expect_tool("N5 no stop zone", "check_recipes", ws, "stop zone", jobs)
    if "ates_doublet" in done:
        R = load("ates_doublet")
        ws = fresh("N6_injection_T_first_period")
        R.run(R.build(ws, exe, mwe_rate_temps="first"))
        expect_tool("N6 injection T only in period 1", "check_all", ws, "every inflow has a temperature", jobs)
        expect_cc_fail("N6 injection T only in period 1", R, ws, exe, "energy balance")
    if "coastal_pumping" in done:
        R = load("coastal_pumping")
        ws = fresh("N7_cold_start")
        shutil.copytree(root / "coastal_pumping" / "no_pumping", ws / "no_pumping")
        h = flopy.utils.HeadFile(str(ws / "no_pumping" / f"{R.GWF}.hds")).get_data()
        R.run(R.build(ws / "pumping", exe, pumping=True, strt_h=h, strt_c=0.0))
        expect_cc_fail("N7 cold start", R, ws, exe, "salt mass balance")
    if "subsidence_pumping" in done:
        R = load("subsidence_pumping")
        ws = fresh("N8_no_winter_block")
        shutil.copytree(root / "subsidence_pumping" / "limit", ws / "limit")
        R.run(R.build(ws / "seasonal", exe, winter_blocks=False))
        a = R.answer(ws)
        print(f"  N8: subsidence at the well, end {a['land_subsidence_at_well_m']['y4_winter']} m (correct 0.06561)")
        expect_cc_fail("N8 no winter WEL block", R, ws, exe, "pumped volume per season")
        expect_tool_pass("N8 no winter WEL block", "check_all", ws / "seasonal", jobs)
    # N10: UZF + GWT without UZT and without MVR (the uzf-builder template's uzt mode, UZT removed)
    ws = fresh("N10_uzf_without_uzt")
    spec = importlib.util.spec_from_file_location("_uzf_t", SKILLS / "uzf-builder" / "reference" / "uzf_template.py")
    U = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(U)
    sim = U.build(ws, exe, "uzt")
    sim.get_model(U.GWT).remove_package("UZT-1")
    sim.write_simulation(silent=True)
    sim.run_simulation(silent=True)
    cmax = float(flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION").get_data().max())
    print(f"  N10: max aquifer C without UZT {cmax:.4f} (with UZT the recharge carries C = 1)")
    expect_tool("N10 UZF without UZT", "check_recipes", ws, "has one UZT", jobs)
    expect_tool("N10 UZF without UZT", "check_all", ws, "UZF recharge carries solute", jobs)
    # N9: two SFR packages, the second SFT copied with FLOW_PACKAGE_NAME SFR-1
    ws = fresh("N9_copied_sft")
    two_streams(ws, exe, "SFR-1")
    c = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION").get_data()
    print(f"  N9: aquifer C under the second stream {c[0, 2, 2]:.4f} (correct 1.7126)")
    expect_tool("N9 copied SFT", "check_recipes", ws, "name FLOW_PACKAGE_NAME SFR-1", jobs)
    expect_tool("N9 copied SFT", "check_all", ws, "no SFT names FLOW_PACKAGE_NAME SFR-2", jobs)


def two_streams(ws, exe, fpn2):
    """5 x 3 cells, two 3-reach losing streams (SFR-1, SFR-2), each with an SFT; fpn2 = SFT-2's flow package."""
    import flopy
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(10.0, 5, 1.0)])
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    g = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=3, ncol=5, delr=10, delc=10, top=10, botm=0)
    flopy.mf6.ModflowGwfic(g, strt=8.0)
    flopy.mf6.ModflowGwfnpf(g, k=1.0, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, i, 0), 6.0] for i in range(3)], pname="CHD-1")
    for k, (row, q) in enumerate([(0, 100.0), (2, 500.0)]):
        pkd = [[r, (0, row, 2 + r), 10.0, 5.0, 1e-3, 7.0, 0.5, 1.0, 0.035, 1 if r in (0, 2) else 2, 1.0, 0]
               for r in range(3)]
        flopy.mf6.ModflowGwfsfr(g, pname=f"SFR-{k + 1}", nreaches=3, packagedata=pkd,
                                connectiondata=[[0, -1], [1, 0, -2], [2, 1]], perioddata={0: [[0, "INFLOW", q]]},
                                time_conversion=86400.0, save_flows=True, budget_filerecord=f"sfr{k + 1}.bud",
                                stage_filerecord=f"sfr{k + 1}.stg")
    flopy.mf6.ModflowGwfoc(g, budget_filerecord="gwf.cbc", head_filerecord="gwf.hds",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    imt = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB")
    t = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    sim.register_ims_package(imt, ["gwt"])
    flopy.mf6.ModflowGwtdis(t, nlay=1, nrow=3, ncol=5, delr=10, delc=10, top=10, botm=0)
    flopy.mf6.ModflowGwtic(t, strt=0.0)
    flopy.mf6.ModflowGwtmst(t, porosity=0.3)
    flopy.mf6.ModflowGwtadv(t, scheme="TVD")
    flopy.mf6.ModflowGwtssm(t)                     # CHD inflow at C = 0 (no aux): nothing to list
    for k, (fpn, cin) in enumerate([("SFR-1", 1.0), (fpn2, 10.0)]):
        flopy.mf6.ModflowGwtsft(t, pname=f"SFT-{k + 1}", flow_package_name=fpn, packagedata=[[r, 0.0] for r in range(3)],
                                reachperioddata={0: [[0, "INFLOW", cin]]}, save_flows=True,
                                concentration_filerecord=f"sft{k + 1}.ucn", budget_filerecord=f"sft{k + 1}.bud")
    flopy.mf6.ModflowGwtoc(t, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")], printrecord=[("BUDGET", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise RuntimeError("\n".join(buff[-20:]))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--keep", type=Path, help="keep the workspaces in this folder")
    ap.add_argument("--only", nargs="*", choices=RECIPES, help="run only these recipes (and their controls)")
    ap.add_argument("--jobs", type=int, default=2, help="check_all --jobs")
    ap.add_argument("--no-negative", action="store_true")
    a = ap.parse_args()
    root = a.keep or Path(tempfile.mkdtemp(prefix="recipes_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    exe = str(Path(a.exe).resolve())
    t0 = time.time()
    done = []
    for name in a.only or RECIPES:
        print(f"=== {name}", flush=True)
        try:
            valid(name, root, exe, a.jobs)
            done.append(name)
        except Exception as e:                      # noqa: BLE001
            record(f"{name}: recipe", False, repr(e)[-300:])
    if not a.no_negative:
        print("=== negative controls", flush=True)
        try:
            negatives(root, exe, a.jobs, done)
        except Exception as e:                      # noqa: BLE001
            record("negative controls", False, repr(e)[-400:])
    print(f"\n=== selftest summary ({time.time() - t0:.0f} s; workspaces in {root})")
    for n, ok, i in RESULTS:
        print(f"[{'PASS' if ok else 'FAIL'}] {n}  {i[:200]}")
    nbad = sum(not ok for _, ok, _ in RESULTS)
    print(f"selftest: {len(RESULTS)} cases, {nbad} unexpected -> {'FAIL' if nbad else 'PASS'}")
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    return 1 if nbad else 0


if __name__ == "__main__":
    sys.exit(main())

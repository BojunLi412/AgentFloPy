"""Tests of the v2.6 checks of tools/finish_gate.py: the request check, the convergence check, the silent-option
notes, WS/trace.json, the convergence cache and the time budget (small flopy models in a temp folder; MF6 6.8.1;
about 2 min: most of it is check_all in the 20 gate calls).

  request   "60 ft/d" entered as 60 in NPF: [FAIL] request: UNCONVERTED with the key to copy, the hook blocks
            (exit 2); a NOT FOUND quantity is a WARN only; a trace.json line for "60 ft/d" lets the gate pass;
            silent-option notes are printed as [INFO] and never block
  converge  a pumping test in 8 time steps: the time-step WARN blocks (exit 1, hook exit 2) with the key
            "converge:time:." and the advice that "the request prescribes these time steps" is a valid answer;
            the second call takes the result from the cache (no rerun, same key); the answer lets it pass; a
            changed model is tested again; an invalid trace.json is reported
  newton    a MAW well under a cell that dries (HPK01 in small): the formulation WARN blocks with the key
            "converge:newton:."; "use Newton" is not an answer; the formulation with a physical reason is
  cache     in process: converge.test_sim runs once for two gate calls on an unchanged model (also when a file
            is rewritten with the same content), again when an input file changes
  budget    with the gate's budget used up the convergence test is skipped with an [INFO] (not blocking), the
            result is not reused once more time is available; Clock.cap
  notes     silent_check gives [INFO] lines only, at most MAX_NOTES (+1 count line)
  The cases above test checks 1-6 and call the gate with --statements optional; the cases below test 7-11:
  physics   K of 1e6 m/d (physics.py range-k WARN): blocks with the key "physics:range-k:.", the hook blocks, a
            trace.json line releases it; K of 1e9 m/d (range-k FAIL): fixed only (a trace.json line does not
            release it) unless --physics-fails warn, which lists its key and lets the line release it
  placement reversed SFR connections (placement.py sfr-direction FAIL): fixed only, --physics-fails warn makes it
            answerable; the east boundary given the west value under pumping (inflow WARN, after the worker's
            no-pumping rerun): blocks with "placement-auto:inflow:.", released by trace.json
  statements  (v2.7) a model read with answer.py (provenance recorded): write_answer writes a placement.json
            template naming the request's "well"; left unfilled it blocks under "statement:placement" (the hook too,
            with a short message and the full report in WS/.finish_gate_report.txt); filled: PASS; no estimate.json
            is asked for. The independent estimator from a cache the test writes (never a model call): within x3
            passes, 19 x off blocks with "estimate:h" (its value and method shown) until answered, a null estimate
            and an estimate of no change are notes, no estimate at all is INFO; answer.json changed by hand:
            provenance FAIL, fixed only; no provenance: "provenance:missing:h" until answered; no placement.json
            names the request's features; "the request places no features" answers the placement statement;
            --statements optional: missing statements do not block
  ppcache   in process: physics and placement run once for two calls on an unchanged model; again after an
            input change and after a rerun of the model (new output)
  ppbudget  no time left: 7-8 not run, reported as not checked, nothing blocks; a worker stopped at its time
            budget: not checked, nothing cached, nothing blocks
  The cases below test v2.6.1 (the pilot's six fixes):
  subfolder (fix 1) answer.json in the task folder, the model, its provenance, placement.json and trace.json in
            model/: the hook passes and its report says where it found them; a differing copy in WS is not used
            (and said so); trace.json lines from both places count (an estimate:h item answered in model/); a manual call on model/ reads the task
            folder's .request.md and .finish_gate_keys, and points to the task folder's answer.json
  hookstdin (fix 2) --hook run by hand (stdin a pipe that never gets data, /dev/null, a terminal): a manual call
            within seconds, no block counted, one line saying to drop --hook; a real hook call (session_id) still
            blocks and counts
  provsource (fix 4) the provenance names run a/; the later run b/ crashed: a side run (WARN), the gate passes;
            without the provenance b/ is still a side run (v2.6.3: a crashed run is not the source when a run of
            the same kind ended normally; before, b/ was the source and blocked); a provenance copy whose paths
            name no simulation (a moved folder) loses to the one next to the answer's simulation
  prescribed (fix 6) the request prescribes the time steps and the model uses them: the time-step WARN is an INFO
            line with the change, the gate passes; steps not followed: WARN as before; a FAIL with prescribed
            steps is a WARN answerable under converge:time:<sim>
  toolerror (fix 3) placement_statement.py raising: the statement is NOT CHECKED, a non-blocking WARN line names
            the error; nothing blocks
  The case below tests v2.6.2:
  estorder  estimate.json written before the answer was read with answer.py: "before", unchanged (estimate_order
            in --json; v2.7: no line, the solver no longer writes estimate.json); its estimate edited after:
            changed; estimate.json written after the reading (also when the model is in a subfolder): "after";
            readings recorded without estimate_seen: "not determined"; the verdict and exit code are the same in
            every case (never blocking)

Run:  PYTHONNOUSERSITE=1 python skills_v2/tools/test_finish_gate_v26.py [--exe .bin/mf6] [--keep DIR] [--only a,b]
      PYTHONNOUSERSITE=1 python -m pytest skills_v2/tools/test_finish_gate_v26.py  (mf6: $MF6_EXE or the default)
Exit code 1 if any check fails.
"""
from __future__ import annotations

import argparse
import json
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

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import converge as C  # noqa: E402
import finish_gate as FG  # noqa: E402

EXE = None
FAILS, CHECKS = [], [0]


def check(ok, what: str):
    CHECKS[0] += 1
    if not ok:
        FAILS.append(what)
        print(f"    FAILED: {what}")


def gate(ws: Path, *args, hook: bool = False, statements: str = "optional", estimator: str = "off") -> tuple[int, str]:
    """finish_gate.py on ws (CLI, or --hook with the hook's stdin JSON): (exit code, stdout + stderr). The cases of
    checks 1-6 run with --statements optional (missing statements of 9-11 do not block there). The independent
    estimator (v2.7) never calls a model in the tests: off, or "cache" (estimates the test wrote, see est_cache)."""
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", MF6_EXE=EXE,
               FINISH_GATE_ESTIMATOR=estimator)
    cmd = [sys.executable, str(HERE / "finish_gate.py")]
    args = (*args, "--statements", statements)
    if hook:
        stdin = json.dumps({"session_id": f"t{time.time()}", "cwd": str(ws), "hook_event_name": "Stop",
                            "stop_hook_active": False})
        p = subprocess.run(cmd + ["--hook", *args], capture_output=True, text=True, env=env, input=stdin)
    else:
        p = subprocess.run(cmd + [str(ws), *args], capture_output=True, text=True, env=env)
    return p.returncode, p.stdout + p.stderr


def fails(out: str, start: str = "[FAIL]") -> list:
    return [l for l in out.splitlines() if l.startswith(start)]


# ------------------------------------------------------------------------------------------------ models
def pumping_model(ws: Path, k: float = 20.0, nstp: int | None = None, q: float = -2000.0, rclose: float = 1e-7):
    """21 x 21 confined cells of 50 m, 25 m thick, fixed heads of 10 m on the west and east columns, a well of q
    m3/d in the centre. nstp None: one steady period; else a steady period and a transient period of 0.02 d in nstp
    steps (8 steps: the time-step test WARNs, 0.75 - 15 %). rclose: IMS residual closure (1.0 for K >= 1e6 m/d)."""
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=EXE)
    per = [(1.0, 1, 1.0)] + ([(0.02, nstp, 1.0)] if nstp else [])
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=len(per), perioddata=per)
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-9, rcloserecord=[rclose, "strict"],
                         outer_maximum=50, inner_maximum=200)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=21, ncol=21, delr=50.0, delc=50.0, top=0.0, botm=-25.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=k, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    if nstp:
        flopy.mf6.ModflowGwfsto(gwf, ss=4e-6, iconvert=0, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, i, j), 10.0) for i in range(21) for j in (0, 20)])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={len(per) - 1: [((0, 10, 10), q)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"{ws} did not run"
    (ws / "answer.json").write_text('{"h": 9.5}')
    return sim


def maw_model(ws: Path):
    """HPK01 in small (as test_converge.well_model): two convertible layers, a MAW well of -8000 m3/d screened in
    layer 2; the layer-1 cell above it dries under the standard formulation (MAW head 14.12 m, Newton 14.78 m)."""
    ws.mkdir(parents=True, exist_ok=True)
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=EXE)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-8, inner_dvclose=1e-9, rcloserecord=[1e-6, "strict"],
                         outer_maximum=200, inner_maximum=300, linear_acceleration="CG")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=21, ncol=21, delr=50.0, delc=50.0, top=32.0, botm=[22.0, -18.0])
    flopy.mf6.ModflowGwfnpf(gwf, k=[8.0, 20.0], icelltype=1)
    flopy.mf6.ModflowGwfic(gwf, strt=27.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((k, i, j), 27.0) for k in (0, 1) for i in range(21)
                                                     for j in range(21) if i in (0, 20) or j in (0, 20)])
    flopy.mf6.ModflowGwfmaw(gwf, head_filerecord="gwf.maw.hds", packagedata=[(0, 0.254, -18.0, 27.0, "THIEM", 1)],
                            connectiondata=[(0, 0, (1, 10, 10), 22.0, -18.0, 0.0, 0.0)],
                            perioddata={0: [(0, "rate", -8000.0)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, f"{ws} did not run"
    (ws / "answer.json").write_text('{"h_maw": 14.1}')
    return sim


REQUEST = ("A confined sandy aquifer, 25 m thick, has a hydraulic conductivity of 60 ft/d. A well in its centre "
           "pumps 2000 m3/d. The sand has a porosity of 0.31.\n\n---\nWrite answer.json with exactly these keys: "
           "`h`\n")


# ------------------------------------------------------------------------------------------------ tests
def test_request(root):
    ws = root / "request"
    pumping_model(ws, k=60.0)
    (ws / ".request.md").write_text(REQUEST)
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0")
    f = fails(o)
    check(rc == 1 and any(l.startswith('[FAIL] request: UNCONVERTED "60 ft/d"') for l in f),
          f"request: 60 ft/d entered as 60 is a FAIL (exit {rc}): {f}")
    check(any('"60 ft/d": ' in l and "blocks until fixed or answered" in l for l in o.splitlines())
          and "trace.json" in o, "request: the key to copy into trace.json is printed")
    check(any(l.startswith("[WARN] request: NOT FOUND") for l in o.splitlines())
          and not any("NOT FOUND" in l for l in f), "request: a NOT FOUND quantity is a WARN, not a FAIL")
    rh, oh = gate(ws, "--keys", "h", "--converge-budget-s", "0", hook=True)
    check(rh == 2 and "UNCONVERTED" in oh and "trace.json" in oh, f"request: the hook blocks (exit {rh})")
    (ws / "trace.json").write_text(json.dumps({"60 ft/d": "the model is in feet and days (TDIS, DIS units)"}))
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0")
    check(rc == 0 and "1 answered in trace.json" in o and "finish_gate: PASS" in o,
          f"request: answered in trace.json -> PASS (exit {rc}): {fails(o)}")
    info = [l.strip() for l in o.splitlines() if l.strip().startswith("[INFO] silent option")]
    tagged = [l for l in o.splitlines() if l.startswith(("[FAIL]", "[WARN]")) and "silent" in l]
    check(rc == 0 and 0 < len(info) <= FG.MAX_NOTES and not tagged,
          f"notes: silent-option [INFO] lines printed, the gate still passes ({len(info)} lines, {tagged})")
    (ws / ".request.md").unlink()
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0")
    check(rc == 0 and "request: not checked" in o, "request: no .request.md -> not checked, no FAIL")
    req = root / "req.md"
    req.write_text(REQUEST)
    (ws / "trace.json").unlink()
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", "--request", str(req))
    check(rc == 1 and "UNCONVERTED" in o, "request: --request FILE is read")


def test_converge(root):
    ws = root / "conv"
    pumping_model(ws, nstp=8)
    rc, o = gate(ws, "--keys", "h")
    f = fails(o, "[FAIL] convergence")
    check(rc == 1 and len(f) == 1 and "time steps" in f[0] and "WARN not answered" in f[0]
          and '"converge:time:."' in f[0] and "the request prescribes these time steps" in f[0],
          f"converge: the time-step WARN blocks with its key and the prescribed-steps answer (exit {rc}): {f}")
    check("finish_gate: convergence test of ." in o and (ws / FG.CACHE_FILE).exists(),
          "converge: the first call runs the test and writes the cache")
    t0 = time.time()
    rc2, o2 = gate(ws, "--keys", "h")
    f2 = fails(o2, "[FAIL] convergence")
    check(rc2 == 1 and "cached: inputs unchanged" in o2 and "finish_gate: convergence test" not in o2,
          f"converge: the second call takes the cached result ({time.time() - t0:.1f} s)")
    check(f2 == f, "converge: same FAIL and the same key in the second call")
    rh, oh = gate(ws, "--keys", "h", hook=True)
    check(rh == 2 and "converge:time:." in oh, f"converge: the hook blocks (exit {rh})")
    (ws / "trace.json").write_text("{not json")
    rc, o = gate(ws, "--keys", "h")
    check(rc == 1 and "trace.json is not valid JSON" in o, "converge: an invalid trace.json is reported")
    (ws / "trace.json").write_text(json.dumps({"converge:time:.": "the request prescribes these time steps"}))
    rc, o = gate(ws, "--keys", "h")
    check(rc == 0 and "WARN, answered in trace.json" in o and "finish_gate: PASS" in o,
          f"converge: the answer lets the gate pass (exit {rc}): {fails(o)}")
    rh, oh = gate(ws, "--keys", "h", hook=True)
    check(rh == 0, f"converge: the hook lets it stop once answered (exit {rh})")
    pumping_model(ws, nstp=8, q=-1500.0)                    # a changed model: tested again
    rc, o = gate(ws, "--keys", "h")
    check("finish_gate: convergence test of ." in o and "cached: inputs unchanged" not in o,
          "converge: a changed model is tested again")


def test_newton(root):
    ws = root / "newton"
    maw_model(ws)
    rc, o = gate(ws, "--keys", "h_maw")
    f = [l for l in fails(o, "[FAIL] convergence") if "formulation" in l]
    check(rc == 1 and len(f) == 1 and '"converge:newton:."' in f[0] and "Newton or standard" in f[0]
          and "physical reason" in f[0], f"newton: the formulation WARN blocks with its key (exit {rc}): {f}")
    (ws / "trace.json").write_text(json.dumps({"converge:newton:.": "use Newton"}))
    rc, o = gate(ws, "--keys", "h_maw")
    f = [l for l in fails(o, "[FAIL] convergence") if "formulation" in l]
    check(f and "must name the formulation chosen" in f[0], "newton: 'use Newton' alone is not an answer")
    (ws / "trace.json").write_text(json.dumps({"converge:newton:.": "Newton: the water table falls below the "
                                               "layer-1 bottom near the well and that layer must keep conducting"}))
    rc, o = gate(ws, "--keys", "h_maw")
    f = [l for l in fails(o, "[FAIL] convergence") if "formulation" in l]
    check(not f and "formulation WARN, answered in trace.json" in o,
          f"newton: the formulation and its reason answer it: {f}")
    check(FG.answer_problem("newton", "standard formulation: dried cells must drop out of the flow system") == ""
          and FG.answer_problem("time", "prescribed") == "" and FG.answer_problem("time", "ok") != "",
          "newton: answer_problem rules")


def test_cache(root):
    ws = root / "cache"
    pumping_model(ws, nstp=8)
    calls, orig = [], C.test_sim

    def counting(*a, **k):
        calls.append(a[0])
        return orig(*a, **k)
    C.test_sim = counting
    try:
        r1 = FG.converge_check(ws, [ws], 300.0, FG.Clock(840.0), {})
        r2 = FG.converge_check(ws, [ws], 300.0, FG.Clock(840.0), {})
        check(len(calls) == 1 and r2["cached"] == 1 and r1["keys"] == r2["keys"] and r1["fails"] == r2["fails"],
              f"cache: one test for two calls on an unchanged model ({len(calls)} runs), same keys")
        (ws / "gwf.npf").write_text((ws / "gwf.npf").read_text())   # rewritten, same content
        FG.converge_check(ws, [ws], 300.0, FG.Clock(840.0), {})
        check(len(calls) == 1, "cache: a file rewritten with the same content keeps the cached result")
        (ws / "gwf.ic").write_text((ws / "gwf.ic").read_text().replace("10.0", "10.5").replace("1.00000000E+01",
                                                                                              "1.05000000E+01"))
        FG.converge_check(ws, [ws], 300.0, FG.Clock(840.0), {})
        check(len(calls) == 2, "cache: a changed input file is tested again")
    finally:
        C.test_sim = orig


def test_budget(root):
    ws = root / "budget"
    pumping_model(ws, nstp=8)
    rc, o = gate(ws, "--keys", "h", "--gate-budget-s", "1")
    line = [l for l in o.splitlines() if l.startswith("  convergence")]
    check(rc == 0 and line and "[INFO]" in line[0] and "time budget is used up" in line[0]
          and not fails(o, "[FAIL] convergence") and "finish_gate: PASS" in o,
          f"budget: used up -> convergence skipped with an [INFO], no FAIL (exit {rc}): {line}")
    calls, orig = [], C.test_sim

    def counting(*a, **k):
        calls.append(a[0])
        return orig(*a, **k)
    C.test_sim = counting
    try:
        r = FG.converge_check(ws, [ws], 300.0, FG.Clock(0.0), {})
        check(not calls and not r["fails"] and "[INFO]" in r["lines"][0], "budget: Clock(0): not run, [INFO]")
        r = FG.converge_check(ws, [ws], 300.0, FG.Clock(840.0), {})
        check(len(calls) == 1 and r["fails"], "budget: with time available the test runs (WARN unanswered -> FAIL)")
    finally:
        C.test_sim = orig
    c = FG.Clock(5.0)
    check(c.cap(600.0) == FG.MIN_CHECK_S and FG.Clock(900.0).cap(600.0) == 600.0, "budget: Clock.cap")


def test_notes(root):
    ws = root / "notes"
    pumping_model(ws)
    lines = FG.silent_check(ws, [ws])
    check(lines and all(l.startswith("[INFO]") for l in lines) and len(lines) <= FG.MAX_NOTES + 1,
          f"notes: silent_check gives [INFO] lines only ({len(lines)})")


# ------------------------------------------------------------------------------------------------ checks 7-11
def fails_with(out: str, text: str) -> list:
    return [l for l in fails(out) if text in l]


def trace(ws: Path, d: dict):
    (ws / "trace.json").write_text(json.dumps(d))


def test_physics(root):
    ws = root / "physics_warn"
    pumping_model(ws, k=1.0e6, rclose=1.0)                              # outside Freeze & Cherry's range, within 100 x: WARN
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0")
    f = fails_with(o, "physics .: [WARN] range-k")
    check(rc == 1 and len(f) == 1 and '"physics:range-k:."' in f[0] and "WARN not answered" in f[0],
          f"physics: a range-k WARN blocks with its key (exit {rc}): {fails(o)}")
    check(any('"physics:range-k:.": ' in l and "blocks until fixed or answered" in l for l in o.splitlines()),
          "physics: the key is in the trace.json list")
    rh, oh = gate(ws, "--keys", "h", "--converge-budget-s", "0", hook=True)
    check(rh == 2 and "physics:range-k:." in oh, f"physics: the hook blocks (exit {rh})")
    trace(ws, {"physics:range-k:.": "a karst conduit zone: K of 1e6 m/d is what the request states"})
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0")
    check(rc == 0 and "physics:range-k:. answered in trace.json" in o and "physics .: 0 FAIL, 1 WARN (cached" in o,
          f"physics: answered in trace.json -> PASS, result from the cache (exit {rc}): {fails(o)}")
    ws = root / "physics_fail"
    pumping_model(ws, k=1.0e9, rclose=1.0)                              # beyond 100 x the range: FAIL
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0")
    f = fails_with(o, "physics .: [FAIL] range-k")
    check(rc == 1 and len(f) == 1 and f[0].endswith("-> FAIL: fix it") and '"physics:range-k:."' not in o,
          f"physics: a range-k FAIL blocks, fixed only, no key (exit {rc}): {fails(o)}")
    trace(ws, {"physics:range-k:.": "the request states this conductivity for the gravel"})
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0")
    check(rc == 1 and fails_with(o, "[FAIL] range-k"), f"physics: a trace.json line does not release a FAIL (exit {rc})")
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", "--physics-fails", "warn")
    check(rc == 0 and "physics:range-k:. answered in trace.json" in o,
          f"physics: --physics-fails warn: the answered FAIL is released (exit {rc}): {fails(o)}")
    (ws / "trace.json").unlink()
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", "--physics-fails", "warn")
    f = fails_with(o, "physics .: [FAIL] range-k")
    check(rc == 1 and f and "--physics-fails warn" in f[0] and '"physics:range-k:."' in f[0],
          f"physics: --physics-fails warn: unanswered, it blocks with its key (exit {rc}): {fails(o)}")


def test_placement(root):
    import test_placement as TP
    ws = root / "sfr_reversed"
    ws.mkdir(parents=True, exist_ok=True)
    TP.build_sfr(ws, reverse=True)
    (ws / "answer.json").write_text('{"q": 1.0}')
    rc, o = gate(ws, "--keys", "q", "--converge-budget-s", "0")
    f = fails_with(o, "placement (results) .: [FAIL] sfr-direction")
    check(rc == 1 and len(f) == 1 and f[0].endswith("-> FAIL: fix it") and "placement-auto:sfr-direction" not in o,
          f"placement: reversed SFR connections: FAIL, fixed only (exit {rc}): {fails(o)}")
    rc, o = gate(ws, "--keys", "q", "--converge-budget-s", "0", "--physics-fails", "warn")
    f = fails_with(o, "placement (results) .: [FAIL] sfr-direction")
    check(rc == 1 and f and '"placement-auto:sfr-direction:."' in f[0],
          f"placement: --physics-fails warn: the FAIL gets its key (exit {rc}): {fails(o)}")
    ws = root / "east_inflow"
    ws.mkdir(parents=True, exist_ok=True)
    TP.build_wellfield(ws, q=-600.0, cw=3.0, ce=3.0)        # HTR07 in small: the east CHD gets the west value
    (ws / "answer.json").write_text('{"c": 1.0}')
    rc, o = gate(ws, "--keys", "c", "--converge-budget-s", "0")
    f = fails_with(o, "placement (results) .: [WARN] inflow")
    check(rc == 1 and len(f) == 1 and "only under pumping" in f[0] and '"placement-auto:inflow:."' in f[0],
          f"placement: the pumping-only inflow WARN blocks with its key (exit {rc}): {fails(o)}")
    # (physics.py's plume-direction check also WARNs here: the two plumes entering at 42 and 39 m form one excess
    # whose mass-weighted head rises as the western one grows; answered alike)
    trace(ws, {"placement-auto:inflow:.": "the request gives 3.0 mg/L for the water beyond the east boundary",
               "physics:plume-direction:.": "two plumes, from the west and the east boundary, move to the well"})
    rc, o = gate(ws, "--keys", "c", "--converge-budget-s", "0")
    check(rc == 0 and "placement-auto:inflow:. answered" in o, f"placement: answered -> PASS (exit {rc}): {fails(o)}")


PLACEMENT = {"features": [
    {"name": "well", "request": "a well in its centre pumps 2000 m3/d", "location": {"point": [525.0, 525.0],
     "layer": 1}, "package": "WEL", "values": {"q": -2000.0}},
    {"name": "west and east sides", "request": "fixed heads of 10 m on the west and east columns",
     "location": {"cells": [[1, i, j] for i in range(1, 22) for j in (1, 21)]}, "package": "CHD",
     "values": {"head": 10.0}}]}
ESTIMATE = {"h": {"estimate": 8.0, "method": "Thiem from the well to the fixed heads 500 m away", "inputs": {
    "Q": "2000 m3/d", "T": "500 m2/d", "re": "10 m", "R": "500 m"}}}


def est_cache(ws: Path, est: dict, keys=("h",)):
    """The independent estimator's answer for WS's request and keys, written to WS/.finish_gate_estimates.json as
    estimator.get() caches a call (the tests never call the model; FINISH_GATE_ESTIMATOR=cache reads it)."""
    import estimator as ES
    req = (ws / ".request.md").read_text()
    h = ES.cache_hash(req, list(keys), ES.DEFAULT_MODEL)
    (ws / ES.CACHE_FILE).write_text(json.dumps({h: {"estimates": est, "cost_usd": 0.01, "seconds": 5.0,
                                                    "model": ES.DEFAULT_MODEL, "keys": list(keys)}}))


def test_statements(root):
    sys.path.insert(0, str(HERE))
    import answer as A
    ws = root / "statements"
    pumping_model(ws)                                       # answer.json {"h": 9.5} by hand, replaced below
    (ws / ".request.md").write_text(REQUEST.replace("60 ft/d", "20 m/d"))
    (ws / "answer.json").unlink()
    with A._quiet():
        h = A.head_at(ws, 525.0, 525.0)
        A.write_answer(ws, {"h": h})
    tpl = json.loads((ws / "placement.json").read_text()) if (ws / "placement.json").is_file() else {}
    check([f.get("name") for f in tpl.get("features", [])] == ["well"] and tpl["features"][0]["location"] == ""
          and "pumps 2000" in tpl["features"][0]["request"],
          f"statements: write_answer writes a placement.json template with the request's features (v2.7): {tpl}")
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require")
    check(rc == 1 and fails_with(o, "statement: placement.json has 1 unfilled template entry (well)")
          and "statement:estimate" not in o and "estimate.json" not in o and "provenance:missing" not in o
          and "1 re-read equal" in o and "estimate: off" in o,
          f"statements: an unfilled template blocks under statement:placement, no estimate.json asked (exit {rc}): "
          f"{fails(o)}")
    check('"statement:placement": ' in o, "statements: its key is in the trace.json list")
    rh, oh = gate(ws, "--keys", "h", "--converge-budget-s", "0", hook=True, statements="require")
    check(rh == 2 and "statement:placement" in oh and "[INFO]" not in oh and "silent option" not in oh
          and FG.REPORT_FILE in oh and (ws / FG.REPORT_FILE).is_file()
          and "silent option" in (ws / FG.REPORT_FILE).read_text(),
          f"statements: the hook blocks with a short message, the full report in {FG.REPORT_FILE} (exit {rh})")
    (ws / "placement.json").write_text(json.dumps(PLACEMENT))
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require")
    check(rc == 0 and "placement.json: 2 feature(s), 0 flagged" in o,
          f"statements: placement filled -> PASS (exit {rc}): {fails(o)}")
    est_cache(ws, ESTIMATE)
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require", estimator="cache")
    check(rc == 0 and "1 key(s) compared: 1 within the band, 0 outside" in o and "independent estimator" in o,
          f"statements: an independent estimate within x3 passes (exit {rc}): {fails(o)}")
    est_cache(ws, {"h": dict(ESTIMATE["h"], estimate=0.5)})
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require", estimator="cache")
    f = fails_with(o, "estimate: h: model")
    check(rc == 1 and f and '"estimate:h"' in f[0] and "independent estimate 0.5" in f[0] and "Thiem" in f[0],
          f"statements: an independent estimate 19 x off blocks with its key, value and method: {fails(o)}")
    trace(ws, {"estimate:h": "the estimate took the drawdown for the head; the model is right"})
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require", estimator="cache")
    check(rc == 0, f"statements: the answered estimate passes (exit {rc}): {fails(o)}")
    (ws / "trace.json").unlink()
    est_cache(ws, {"h": {"estimate": None, "why": "depends on the well loss"}})
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require", estimator="cache")
    check(rc == 0 and "no independent estimate" in o, f"statements: a null estimate is a note (exit {rc}): {fails(o)}")
    est_cache(ws, {"h": {"estimate": 10.0, "relative_to": 10.0, "method": "no change expected"}})
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require", estimator="cache")
    check(rc == 0 and "the independent estimate is no change" in o,
          f"statements: an estimate of no change is not compared (exit {rc}): {fails(o)}")
    (ws / ".finish_gate_estimates.json").unlink()
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require", estimator="cache")
    check(rc == 0 and "estimate: not available" in o and "(INFO, never blocking)" in o,
          f"statements: no estimate (a failed call, here not in the cache) is INFO only (exit {rc}): {fails(o)}")
    good = (ws / "answer.json").read_text()
    (ws / "answer.json").write_text('{"h": 9.5}')
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require")
    f = fails_with(o, "provenance: ")
    check(rc == 1 and f and f[0].endswith("-> FAIL: fix it") and "provenance:reread" not in o,
          f"statements: answer.json changed by hand: provenance FAIL, fixed only (exit {rc}): {fails(o)}")
    (ws / "answer.json").write_text(good)
    (ws / "answer_provenance.json").unlink()
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require")
    check(rc == 1 and fails_with(o, "statement: no provenance for h") and '"provenance:missing:h": ' in o,
          f"statements: no provenance blocks with provenance:missing:h (exit {rc}): {fails(o)}")
    (ws / "placement.json").unlink()
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require")
    check(rc == 1 and fails_with(o, "statement: no WS/placement.json") and "(the request names: well)" in o,
          f"statements: no placement.json blocks and names the request's features (exit {rc}): {fails(o)}")
    trace(ws, {"provenance:missing:h": "read with flopy in a notebook that is gone; the head file is in WS",
               "statement:placement": "the request places no features"})
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require")
    check(rc == 0 and "placement.json: none; answered" in o,
          f"statements: missing provenance and placement answered -> PASS (exit {rc}): {fails(o)}")
    (ws / "trace.json").unlink()
    rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="optional")
    check(rc == 0 and "not required: --statements optional" in o,
          f"statements: --statements optional: missing statements do not block (exit {rc}): {fails(o)}")
    its, _, _ = FG._tool_items("provenance", {"items": [{
        "tag": "WARN", "aspect": "layer", "key": "k", "trace_key": "provenance:layer:k",
        "message": "k: reads layer 17 -> one layer too deep or too shallow -> fix the reading, or answer in trace.json: "
                   "\"provenance:layer:k\": \"<one-line reason>\""}]}, {})
    check(len(its) == 1 and "one layer too deep" in its[0]["text"] and its[0]["text"].count("trace.json") == 1
          and its[0]["keys"][0][0] == "provenance:layer:k",
          f"statements: a tool's WARN keeps its own hint, its trace.json advice is replaced once: {its}")


def test_ppcache(root):
    ws = root / "ppcache"
    pumping_model(ws, k=1.0e6, rclose=1.0)
    r1 = FG.pp_check(ws, [ws], FG.Clock(840.0), {})
    r2 = FG.pp_check(ws, [ws], FG.Clock(840.0), {})
    check(r1["tested"] == 2 and r1["cached"] == 0 and r2["tested"] == 0 and r2["cached"] == 2
          and [i["text"] for i in r1["items"]] == [i["text"] for i in r2["items"]] and len(r1["items"]) == 1,
          f"ppcache: physics + placement run once for two calls ({r1['tested']}/{r2['cached']}), same items")
    (ws / "gwf.npf").write_text((ws / "gwf.npf").read_text())         # rewritten, same content
    r3 = FG.pp_check(ws, [ws], FG.Clock(840.0), {})
    check(r3["cached"] == 2, "ppcache: a file rewritten with the same content keeps the cached result")
    pumping_model(ws, k=2.0e6, rclose=1.0)                                         # changed input and rerun
    r4 = FG.pp_check(ws, [ws], FG.Clock(840.0), {})
    check(r4["tested"] == 2, "ppcache: a changed model is checked again")
    time.sleep(0.05)
    subprocess.run([EXE], cwd=str(ws), capture_output=True)            # same input, new output
    r5 = FG.pp_check(ws, [ws], FG.Clock(840.0), {})
    check(r5["tested"] == 2, "ppcache: a rerun of the model (new output) is checked again")


def test_ppbudget(root):
    ws = root / "ppbudget"
    pumping_model(ws, k=1.0e6, rclose=1.0)
    r = FG.pp_check(ws, [ws], FG.Clock(0.0), {})
    check(not r["items"] and any("not checked (time budget)" in l for l in r["lines"])
          and any("time budget is used up" in n for n in r["notes"]),
          f"ppbudget: no time left: not run, not checked, nothing blocks: {r['lines']} {r['notes']}")
    old = FG.PP_MAX_S, FG.MIN_PP_S
    FG.PP_MAX_S, FG.MIN_PP_S = 0.3, 0.1                                # the worker cannot finish in 0.3 s
    try:
        r = FG.pp_check(ws, [ws], FG.Clock(840.0), {})
    finally:
        FG.PP_MAX_S, FG.MIN_PP_S = old
    cache = json.loads((ws / FG.CACHE_FILE).read_text()) if (ws / FG.CACHE_FILE).exists() else {}
    check(not r["items"] and sum("not checked (time budget)" in l for l in r["lines"]) == 2
          and not cache.get("physics"), f"ppbudget: a worker stopped at its budget: not checked, not cached, nothing "
          f"blocks: {r['lines']}")
    rc, o = gate(ws, "--keys", "h", "--gate-budget-s", "1")
    check(rc == 0 and "physics .: not checked (time budget)" in o,
          f"ppbudget: gate budget used up -> physics not checked, PASS (exit {rc}): {fails(o)}")


# ------------------------------------------------------------------------------------------------ v2.6.1
def _answer_with_provenance(ws: Path, out: Path | None = None):
    """head_at read with answer.py from model ws; answer.json (and its provenance) written in out (default ws)."""
    sys.path.insert(0, str(HERE))
    import answer as A
    with A._quiet():
        h = A.head_at(ws, 525.0, 525.0)
        A.write_answer(out or ws, {"h": h})


def test_subfolder(root):
    top = root / "subfolder"
    ws = top / "model"
    pumping_model(ws)
    _answer_with_provenance(ws)                            # provenance in model/, as answer.py writes it there
    shutil.copy2(ws / "answer.json", top / "answer.json")
    (top / ".request.md").write_text(REQUEST.replace("60 ft/d", "20 m/d"))
    (top / FG.KEYS_FILE).write_text("h\n")
    (ws / "placement.json").write_text(json.dumps(PLACEMENT))
    rh, oh = gate(top, "--converge-budget-s", "0", hook=True, statements="require")
    rpt = (top / FG.REPORT_FILE).read_text() if (top / FG.REPORT_FILE).is_file() else ""
    check(rh == 0 and "answer sources from answer_provenance.json in model" in rpt
          and "placement.json (in model, next to the answer's simulation)" in rpt and "1 re-read equal" in rpt
          and FG.REPORT_FILE in oh,
          f"subfolder: statements next to the model are accepted by the hook, and the report says where (exit {rh}): "
          f"{fails(oh)}")
    pl2 = json.loads(json.dumps(PLACEMENT))
    pl2["features"][0]["package"] = "CHD"
    (top / "placement.json").write_text(json.dumps(pl2))
    rh, oh = gate(top, "--converge-budget-s", "0", hook=True, statements="require")
    rpt = (top / FG.REPORT_FILE).read_text() if (top / FG.REPORT_FILE).is_file() else ""
    check(rh == 0 and "placement.json differs (not used)" in rpt,
          f"subfolder: a differing WS copy is not used, and said so (exit {rh}): {fails(oh)}")
    (top / "placement.json").unlink()
    est_cache(top, {"h": dict(ESTIMATE["h"], estimate=0.5)})
    rc, o = gate(top, "--keys", "h", "--converge-budget-s", "0", statements="require", estimator="cache")
    check(rc == 1 and fails_with(o, '"estimate:h"'), f"subfolder: the independent estimate is checked (19 x off) "
          f"(exit {rc}): {fails(o)}")
    trace(ws, {"estimate:h": "the estimate took the drawdown for the head; the model is right"})
    trace(top, {"60 ft/d": "not in this request (the test request says 20 m/d)"})
    rc, o = gate(top, "--keys", "h", "--converge-budget-s", "0", statements="require", estimator="cache")
    check(rc == 0 and "trace.json: WS and model/trace.json" in o,
          f"subfolder: trace.json lines next to the model count with WS's (exit {rc}): {fails(o)}")
    (ws / "answer.json").unlink()
    rc, o = gate(ws, "--converge-budget-s", "0", statements="require")
    check(rc == 1 and f"{FG.REQUEST_FILE} found in {top}" in o and "request (.request.md)" in o
          and f"answer.json missing in {ws}" in o and f"run finish_gate.py {top}" in o and "keys: h" not in o,
          f"subfolder: a manual call on model/ reads the task folder's request and keys and points to its "
          f"answer.json (exit {rc}): {fails(o)}")
    check(FG.find_up(ws, FG.KEYS_FILE) == top / FG.KEYS_FILE and FG.find_up(ws, "nothing.here") is None
          and FG.statement_dirs(top, {ws}) == [ws, top], "subfolder: find_up and statement_dirs")


def _hook_cmd(ws: Path) -> list:
    return [sys.executable, str(HERE / "finish_gate.py"), "--hook", "--ws", str(ws), "--keys", "h",
            "--converge-budget-s", "0", "--statements", "optional"]


def test_hookstdin(root):
    import pty
    ws = root / "hookstdin"
    pumping_model(ws, k=60.0)
    (ws / ".request.md").write_text(REQUEST)                 # 60 ft/d entered as 60: the gate FAILs
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", MF6_EXE=EXE)
    state = ws / ".finish_gate_state.json"
    t0 = time.time()
    p = subprocess.Popen(_hook_cmd(ws), stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         text=True, env=env)                 # a pipe that is never written to, and kept open
    try:
        rc = p.wait(timeout=600)
        o = p.stdout.read()
    finally:
        p.stdin.close()
    check(rc == 1 and "drop --hook" in o and "no data within" in o and "UNCONVERTED" in o and not state.exists()
          and time.time() - t0 < 300, f"hookstdin: an open stdin without data: a manual call, no block counted "
          f"(exit {rc}, {time.time() - t0:.0f} s): {o.splitlines()[:2]}")
    p = subprocess.run(_hook_cmd(ws), stdin=subprocess.DEVNULL, capture_output=True, text=True, env=env)
    check(p.returncode == 1 and "drop --hook" in p.stdout and not state.exists(),
          f"hookstdin: an empty stdin: a manual call (exit {p.returncode})")
    master, slave = pty.openpty()
    try:
        p = subprocess.run(_hook_cmd(ws), stdin=slave, capture_output=True, text=True, env=env, timeout=600)
    finally:
        os.close(slave)
        os.close(master)
    check(p.returncode == 1 and "stdin is a terminal" in p.stdout and not state.exists(),
          f"hookstdin: a terminal: a manual call (exit {p.returncode}): {p.stdout.splitlines()[:1]}")
    rh, oh = gate(ws, "--keys", "h", "--converge-budget-s", "0", hook=True)
    st = json.loads(state.read_text()) if state.exists() else {}
    check(rh == 2 and "block 1 of 2" in oh and list(st.values()) == [1] and "drop --hook" not in oh,
          f"hookstdin: a real hook call (session_id) blocks and counts (exit {rh}, state {st})")
    p = subprocess.run(_hook_cmd(ws), stdin=subprocess.DEVNULL, capture_output=True, text=True, env=env)
    st2 = json.loads(state.read_text()) if state.exists() else {}
    check(p.returncode == 1 and st2 == st, f"hookstdin: a manual --hook call does not use up the hook's blocks ({st2})")


def _crash(sim: Path):
    """Rerun sim with a closure it cannot reach in one outer iteration: MF6 stops without Normal termination."""
    ims = next(sim.glob("*.ims"))
    t = ims.read_text()
    t = __import__("re").sub(r"(?i)outer_maximum\s+\d+", "outer_maximum 1", t)
    t = __import__("re").sub(r"(?i)outer_dvclose\s+\S+", "outer_dvclose 1.0e-30", t)
    ims.write_text(t)
    subprocess.run([EXE], cwd=str(sim), capture_output=True)


def test_provsource(root):
    top = root / "provsrc"
    a, b = top / "a", top / "b"
    pumping_model(a)
    _answer_with_provenance(a, top)                          # WS/answer_provenance.json names a/
    (top / "a" / "answer.json").unlink()
    time.sleep(1.1)
    pumping_model(b)
    _crash(b)                                                # the solver's later closure test: crashed
    check("Normal termination" not in (b / "mfsim.lst").read_text(errors="replace"), "provsource: b/ crashed")
    rc, o = gate(top, "--keys", "h", "--converge-budget-s", "0")
    check(rc == 0 and "sim a (answer source)" in o and "sim b (side run" in o and "answers were read from a" in o
          and any(l.startswith("[WARN] side run b:") for l in o.splitlines()),
          f"provsource: the provenance's run is the answer source, the crashed later run a side run (exit {rc}): "
          f"{fails(o)}")
    pv = (top / "answer_provenance.json").read_text()
    (top / "answer_provenance.json").unlink()
    rc, o = gate(top, "--keys", "h", "--converge-budget-s", "0")
    check(rc == 0 and "sim a (answer source)" in o and "sim b (side run" in o,
          f"provsource: no provenance: the crashed later run b/ is a side run, the normal run a/ of the same kind the "
          f"answer source (v2.6.3; before: b/ was the source and blocked) (exit {rc}): {fails(o)}")
    _answer_with_provenance(a, a)                             # the copy answer.py wrote next to the model,
    shutil.copy2(a / "answer.json", top / "answer.json")      # and one copied up to WS, its paths unchanged:
    shutil.copy2(a / "answer_provenance.json", top / "answer_provenance.json")   # they name no simulation there
    pr = FG.answer_provenance(top, FG.find_sims(top), ["h"])
    check(pr["file"] == a / "answer_provenance.json" and pr["sources"] == [a] and pr["complete"],
          f"provsource: the copy next to the answer's simulation is chosen over one naming no simulation: {pr}")
    rc, o = gate(top, "--keys", "h", "--converge-budget-s", "0")
    check(rc == 0 and "sim a (answer source)" in o and "1 re-read equal" in o,
          f"provsource: ... and the answers are re-read with it (exit {rc}): {fails(o)}")


PRESCRIBED_REQUEST = ("A confined sandy aquifer, 25 m thick, K = 20 m/d. A well in its centre pumps 2000 m3/d. After a "
                      "1-day steady period, simulate 0.02 d of pumping with time steps of 0.0025 d.\n\n---\nWrite "
                      "answer.json with exactly these keys: `h`\n")


def test_prescribed(root):
    ws = root / "prescribed"
    pumping_model(ws, nstp=8)                                # 0.02 d in 8 steps of 0.0025 d: the time-step WARN
    (ws / ".request.md").write_text(PRESCRIBED_REQUEST)
    rc, o = gate(ws, "--keys", "h")
    check(rc == 0 and "time steps prescribed by the request" in o and "INFO, not blocking" in o
          and "the request prescribes these time steps, and the model uses them" in o
          and not fails(o, "[FAIL] convergence"),
          f"prescribed: the steps the request prescribes, used exactly: the WARN is an INFO line (exit {rc}): "
          f"{fails(o)}")
    (ws / ".request.md").write_text(PRESCRIBED_REQUEST.replace("0.0025 d", "0.00125 d"))
    rc, o = gate(ws, "--keys", "h")
    f = fails(o, "[FAIL] convergence")
    check(rc == 1 and f and "WARN not answered" in f[0] and '"converge:time:."' in f[0],
          f"prescribed: steps not followed: the WARN blocks as before (exit {rc}): {f}")
    calls, orig_t, orig_i = [], C.test_sim, FG.converge_items

    def fake_test(*a, **k):
        calls.append(a[0])
        return {"status": "tested", "seconds": 1.0}

    def fake_items(C_, R):
        return [["time", "FAIL", "[FAIL] prescribed: time steps: twice the time steps (1 transient stress period, "
                 "9 -> 17 steps) change the head ... = 20.0% of 0.5 (the drawdown ...): refine the time steps"],
                ["solver", "INFO", "[INFO] prescribed: solver closure: ok, a 100 x tighter closure changes ... = "
                 "0.00% of 0.5"]]
    C.test_sim, FG.converge_items = fake_test, fake_items
    try:
        (ws / FG.CACHE_FILE).unlink(missing_ok=True)
        r = FG.converge_check(ws, [ws], 300.0, FG.Clock(840.0), {}, req_text=PRESCRIBED_REQUEST)
        (ws / FG.CACHE_FILE).unlink(missing_ok=True)
        r2 = FG.converge_check(ws, [ws], 300.0, FG.Clock(840.0),
                               {"converge:time:.": "the request prescribes these steps; the error is reported"},
                               req_text=PRESCRIBED_REQUEST)
        (ws / FG.CACHE_FILE).unlink(missing_ok=True)
        r3 = FG.converge_check(ws, [ws], 300.0, FG.Clock(840.0), {}, req_text=None)
    finally:
        C.test_sim, FG.converge_items = orig_t, orig_i
        (ws / FG.CACHE_FILE).unlink(missing_ok=True)
    check(len(r["fails"]) == 1 and "WARN not answered" in r["fails"][0] and "prescribes these time steps" in
          r["fails"][0] and r["keys"] and r["keys"][0][0] == "converge:time:." and r["keys"][0][2],
          f"prescribed: a FAIL with the prescribed steps is a WARN answerable under converge:time:. : {r['fails']}")
    check(not r2["fails"] and "answered in trace.json" in r2["lines"][0], f"prescribed: ... released by its trace.json "
          f"line: {r2['lines']}")
    check(len(r3["fails"]) == 1 and "WARN not answered" not in r3["fails"][0] and not r3["keys"],
          f"prescribed: without a prescription a FAIL stays a FAIL: {r3['fails']}")


def test_toolerror(root):
    ws = root / "toolerror"
    pumping_model(ws)
    _answer_with_provenance(ws)
    (ws / "estimate.json").write_text(json.dumps(ESTIMATE))
    (ws / "placement.json").write_text(json.dumps(PLACEMENT))
    import placement_statement as PS
    orig = PS.check

    def broken(*a, **k):
        raise AttributeError("'str' object has no attribute 'get'")
    PS.check = broken
    try:
        r = FG.statement_check(ws, ["h"], ws / ".request.md", FG.Clock(840.0), {}, "require")
    finally:
        PS.check = orig
    pl = [l for l in r["lines"] if l.startswith("placement.json")]
    check(pl and "NOT CHECKED" in pl[0] and "AttributeError" in pl[0] and "toolkit bug" in pl[0]
          and any("placement statement NOT CHECKED" in w and "not blocking" in w for w in r["warns"])
          and not [i for i in r["items"] if i["check"] == "placement"],
          f"toolerror: a placement_statement.py crash is printed clearly, as a non-blocking WARN: {pl} {r['warns']}")


def test_estorder(root):
    sys.path.insert(0, str(HERE))
    import answer as A

    def call(ws, tag):
        out = ws / f"report_{tag}.json"
        rc, o = gate(ws, "--keys", "h", "--converge-budget-s", "0", "--json", str(out), statements="require")
        rep = json.loads(out.read_text()) if out.is_file() else {}
        eo = rep.get("estimate_order") or {}
        return rc, str(eo.get("line") or ""), eo        # v2.7: --json report only (no estimate.json asked)
    ws = root / "estorder"
    pumping_model(ws)
    (ws / "estimate.json").write_text(json.dumps(ESTIMATE))
    (ws / "placement.json").write_text(json.dumps(PLACEMENT))
    _answer_with_provenance(ws)
    rc0, line, eo = call(ws, "before")
    check(rc0 == 0 and eo.get("status") == "before" and eo.get("changed") is False,
          f"estorder: estimate.json written before the reading: before, unchanged (exit {rc0}): {line} {eo}")
    (ws / "estimate.json").write_text(json.dumps({"h": dict(ESTIMATE["h"], estimate=8.5)}))
    rc, line, eo = call(ws, "changed")
    check(rc == rc0 and eo.get("changed") is True,
          f"estorder: estimate edited after the reading: changed since, same verdict (exit {rc}): {line} {eo}")
    pv = json.loads((ws / FG.PROV_FILE).read_text())
    for e in pv["keys"].values():
        for rd in e.get("readings", {}).values():
            rd.pop("estimate_seen", None)
    (ws / FG.PROV_FILE).write_text(json.dumps(pv))
    rc, line, eo = call(ws, "old")
    check(rc == rc0 and eo.get("status") == "not determined",
          f"estorder: a reading recorded without estimate_seen: not determined (exit {rc}): {line} {eo}")
    top = root / "estorder_after"
    ws2 = top / "model"
    pumping_model(ws2)
    _answer_with_provenance(ws2, top)                       # read from model/, answer.json in the task folder
    (top / "estimate.json").write_text(json.dumps(ESTIMATE))
    (top / "placement.json").write_text(json.dumps(PLACEMENT))
    rc, line, eo = call(top, "after")
    check(rc == rc0 and eo.get("status") == "after",
          f"estorder: estimate.json written after the reading: after, same verdict (exit {rc}): {line} {eo}")
    (top / FG.PROV_FILE).unlink()
    ws3 = root / "estorder_sub"
    (ws3 / "model").mkdir(parents=True, exist_ok=True)
    (ws3 / "estimate.json").write_text(json.dumps(ESTIMATE))
    pumping_model(ws3 / "model")
    with A._quiet():
        A.write_answer(ws3, {"h": A.head_at(ws3 / "model", 525.0, 525.0)})
    eo = FG.estimate_order(ws3, ws3 / "estimate.json", ws3 / FG.PROV_FILE, ["h"])
    check(eo.get("status") == "before" and eo.get("changed") is False,
          f"estorder: a reading in model/ sees WS/estimate.json one folder up: before: {eo}")


TESTS = {"request": test_request, "converge": test_converge, "newton": test_newton, "cache": test_cache,
         "budget": test_budget, "notes": test_notes, "physics": test_physics, "placement": test_placement,
         "statements": test_statements, "ppcache": test_ppcache, "ppbudget": test_ppbudget,
         "subfolder": test_subfolder, "hookstdin": test_hookstdin, "provsource": test_provsource,
         "prescribed": test_prescribed, "toolerror": test_toolerror, "estorder": test_estorder}


try:                                                     # under pytest: the same tests, one temp folder per module
    import pytest
except ImportError:                                      # pragma: no cover
    pytest = None

if pytest is not None:
    @pytest.fixture(scope="module")
    def root(tmp_path_factory):
        global EXE
        EXE = C.find_exe(os.environ.get("MF6_EXE"))
        return tmp_path_factory.mktemp("finish_gate_v26")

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
    root = a.keep.resolve() if a.keep else Path(tempfile.mkdtemp(prefix="test_finish_gate_v26_"))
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
    print(f"test_finish_gate_v26: {CHECKS[0]} checks, {len(FAILS)} failed ({time.time() - t0:.0f} s) -> "
          f"{'FAIL' if FAILS else 'PASS'}")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())

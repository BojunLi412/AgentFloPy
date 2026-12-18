"""Tests of the ablation switches of the v2.7.1 ablation study (Agent-FloPy-bench/docs/ABLATION_PLAN.md):
$FINISH_GATE_ABLATE in finish_gate.py (estimator, statements, physics, convergence, request) and
$AGENT_FLOPY_ABLATE=skilltext in skill.py / pitfalls.py. Each switch removes the block it is meant to remove and
nothing else; with nothing set, the check's exit code, verdict and blocking lines equal those of the frozen v2.7.1
copy (--ref).

    PYTHONNOUSERSITE=1 python skills_v2/tools/test_ablation.py [--exe .bin/mf6] [--ref DIR] [--keep DIR]

--ref: the tools folder of the frozen copy (default: Bojun/bench3_runs/_repos/v2.7.1/skills_v2/tools).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from contextlib import contextmanager
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import finish_gate as FG  # noqa: E402
import test_finish_gate_v26 as T  # noqa: E402

REF = Path("/opt/agentflopy/bench3_runs/_repos/v2.7.1/skills_v2/tools")
check, fails, fails_with = T.check, T.fails, T.fails_with


@contextmanager
def ablate(var: str, value: str):
    old = os.environ.get(var)
    os.environ[var] = value
    try:
        yield
    finally:
        if old is None:
            os.environ.pop(var, None)
        else:
            os.environ[var] = old


def test_parse(root):
    with ablate(FG.ABLATE_ENV, ""):
        check(FG.ablated() == set(), "parse: empty -> nothing removed")
    with ablate(FG.ABLATE_ENV, " estimator, physics ,"):
        check(FG.ablated() == {"estimator", "physics"}, "parse: a comma list with spaces")
    with ablate(FG.ABLATE_ENV, "estimater"):
        try:
            FG.ablated()
            check(False, "parse: an unknown name stops the check")
        except SystemExit as e:
            check("unknown" in str(e), "parse: an unknown name stops the check")


def test_request(root):
    ws = root / "request"
    T.pumping_model(ws, k=60.0)
    (ws / ".request.md").write_text(T.REQUEST)
    rc, o = T.gate(ws, "--keys", "h", "--converge-budget-s", "0")
    check(rc == 1 and any(l.startswith('[FAIL] request: UNCONVERTED "60 ft/d"') for l in fails(o)),
          f"request: without the switch, 60 ft/d entered as 60 blocks (exit {rc})")
    with ablate(FG.ABLATE_ENV, "request"):
        rc, o = T.gate(ws, "--keys", "h", "--converge-budget-s", "0")
    check(rc == 0 and "request: not checked" in o and "UNCONVERTED" not in o,
          f"request: switched off -> not checked, PASS (exit {rc}): {fails(o)}")


def test_physics(root):
    ws = root / "physics"
    T.pumping_model(ws, k=1.0e9, rclose=1.0)
    rc, o = T.gate(ws, "--keys", "h", "--converge-budget-s", "0")
    check(rc == 1 and fails_with(o, "physics .: [FAIL] range-k"), f"physics: without the switch, range-k blocks (exit {rc})")
    with ablate(FG.ABLATE_ENV, "physics"):
        rc, o = T.gate(ws, "--keys", "h", "--converge-budget-s", "0")
    check(rc == 0 and "physics / placement: not checked" in o and "range-k" not in o,
          f"physics: switched off -> not run, PASS (exit {rc}): {fails(o)}")


def test_convergence(root):
    ws = root / "conv"
    T.pumping_model(ws, nstp=8)
    rc, o = T.gate(ws, "--keys", "h")
    check(rc == 1 and fails(o, "[FAIL] convergence"), f"convergence: without the switch, the time-step WARN blocks (exit {rc})")
    with ablate(FG.ABLATE_ENV, "convergence"):
        rc, o = T.gate(ws, "--keys", "h")
    check(rc == 0 and "convergence: off" in o and not fails(o, "[FAIL] convergence"),
          f"convergence: switched off -> off without --converge-budget-s 0, PASS (exit {rc}): {fails(o)}")


def test_statements_estimator(root):
    sys.path.insert(0, str(HERE))
    import answer as A
    ws = root / "statements"
    T.pumping_model(ws)
    (ws / ".request.md").write_text(T.REQUEST.replace("60 ft/d", "20 m/d"))
    (ws / "answer.json").unlink()
    with A._quiet():
        A.write_answer(ws, {"h": A.head_at(ws, 525.0, 525.0)})
    rc, o = T.gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require")
    check(rc == 1 and fails_with(o, "statement: placement.json has 1 unfilled template entry"),
          f"statements: without the switch, the unfilled template blocks (exit {rc})")
    with ablate(FG.ABLATE_ENV, "statements"):
        rc, o = T.gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require")
    check(rc == 0 and "unfilled template entr" in o and "not required: --statements optional" in o
          and not fails_with(o, "statement:"),
          f"statements: switched off -> the template is a note, PASS although --statements require (exit {rc}): {fails(o)}")
    (ws / "placement.json").write_text(json.dumps(T.PLACEMENT))
    T.est_cache(ws, {"h": dict(T.ESTIMATE["h"], estimate=0.5)})
    rc, o = T.gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require", estimator="cache")
    check(rc == 1 and fails_with(o, '"estimate:h"'), f"estimator: without the switch, an estimate 19 x off blocks (exit {rc})")
    with ablate(FG.ABLATE_ENV, "estimator"):
        rc, o = T.gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require", estimator="cache")
    check(rc == 0 and "estimate: off" in o and '"estimate:h"' not in o,
          f"estimator: switched off -> off although FINISH_GATE_ESTIMATOR=cache, PASS (exit {rc}): {fails(o)}")
    with ablate(FG.ABLATE_ENV, "estimator,statements"):
        (ws / "placement.json").unlink()
        rc, o = T.gate(ws, "--keys", "h", "--converge-budget-s", "0", statements="require", estimator="cache")
    check(rc == 0 and "estimate: off" in o, f"two switches together (exit {rc}): {fails(o)}")


def test_skill_text(root):
    env = dict(os.environ, PYTHONNOUSERSITE="1")
    for tool in ("skill.py", "pitfalls.py"):
        full = subprocess.run([sys.executable, str(HERE / tool), "--ws", str(root), "GWF", "WEL"], capture_output=True,
                              text=True, env={k: v for k, v in env.items() if k != "AGENT_FLOPY_ABLATE"})
        off = subprocess.run([sys.executable, str(HERE / tool), "--ws", str(root), "GWF", "WEL"], capture_output=True,
                             text=True, env=dict(env, AGENT_FLOPY_ABLATE="skilltext"))
        check(full.returncode == 0 and re.search(r"\bP\d+\b", full.stdout), f"{tool}: without the switch, pitfalls are printed")
        check(off.returncode == 0 and off.stdout.strip() == "No skill guidance is available in this configuration.",
              f"{tool}: skilltext -> one line, no guidance: {off.stdout[:200]!r} {off.stderr[-200:]!r}")


def _verdict(script: Path, ws: Path, *args, statements="require", estimator="off"):
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", MF6_EXE=T.EXE, FINISH_GATE_ESTIMATOR=estimator)
    env.pop(FG.ABLATE_ENV, None)
    for f in (FG.CACHE_FILE, ".finish_gate_state.json", FG.REPORT_FILE):
        (ws / f).unlink(missing_ok=True)
    p = subprocess.run([sys.executable, str(script), str(ws), *args, "--statements", statements], capture_output=True,
                       text=True, env=env)
    o = p.stdout + p.stderr
    keep = [l for l in o.splitlines() if l.startswith(("[FAIL]", "[WARN]", "finish_gate: PASS", "finish_gate: FAIL"))]
    return p.returncode, [re.sub(r"\d+(\.\d+)? s\b", "<s>", l) for l in keep]


def test_identity(root, ref: Path):
    """With nothing set, the switched copy and the frozen v2.7.1 copy give the same verdicts on the cases above."""
    if not (ref / "finish_gate.py").is_file():
        check(False, f"identity: no frozen copy at {ref}")
        return
    cases = [("request", ("--keys", "h", "--converge-budget-s", "0"), "optional", "off"),
             ("physics", ("--keys", "h", "--converge-budget-s", "0"), "optional", "off"),
             ("conv", ("--keys", "h"), "optional", "off"),
             ("statements", ("--keys", "h", "--converge-budget-s", "0"), "require", "cache")]
    for name, args, st, est in cases:
        ws = root / name
        if not ws.is_dir():
            check(False, f"identity: {name}: workspace missing")
            continue
        new = _verdict(HERE / "finish_gate.py", ws, *args, statements=st, estimator=est)
        old = _verdict(ref / "finish_gate.py", ws, *args, statements=st, estimator=est)
        check(new == old, f"identity: {name}: same exit code and blocking lines as v2.7.1 ({new[0]} / {old[0]}; "
                          f"{set(new[1]) ^ set(old[1])})")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=None)
    ap.add_argument("--ref", type=Path, default=REF)
    ap.add_argument("--keep", type=Path)
    a = ap.parse_args()
    T.EXE = T.C.find_exe(a.exe or os.environ.get("MF6_EXE"))
    os.environ.pop(FG.ABLATE_ENV, None)
    os.environ.pop("AGENT_FLOPY_ABLATE", None)
    root = Path(a.keep) if a.keep else Path(tempfile.mkdtemp(prefix="test_ablation_"))
    root.mkdir(parents=True, exist_ok=True)
    try:
        for t in (test_parse, test_request, test_physics, test_convergence, test_statements_estimator, test_skill_text):
            print(f"  {t.__name__}")
            t(root)
        print("  test_identity")
        test_identity(root, a.ref)
    finally:
        if not a.keep:
            shutil.rmtree(root, ignore_errors=True)
    print(f"test_ablation: {T.CHECKS[0]} checks, {len(T.FAILS)} failed -> {'PASS' if not T.FAILS else 'FAIL'}")
    return 1 if T.FAILS else 0


if __name__ == "__main__":
    sys.exit(main())

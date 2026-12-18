"""Self-test of the api skill: run every template mode, then check_api.py on it, plus negative controls.

For each case this runs reference/api_template.py in a fresh workspace (as a user would), compares the
headline numbers with the verified values (tolerance 1e-6 relative; quoted in details.md), then runs
scripts/check_api.py. Negative controls must FAIL check_api with the expected text:
  cutoff lag            rule decided from the previous step's head (P3)  -> "whenever the well pumps"
  throttle no_writeback API rates not written back (P5)                  -> "input files reproduce the API run"
  plain no_finalize     finalize never called (P6)                        -> "finalize called"
  bucket mm             recharge set in mm/d (P11)                        -> "API-set stresses reach the budget"
  bucket early          set before prepare_time_step (P3)                 -> "API-set stresses reach the budget"
  bucket late           set after the step converged (P3, P9)            -> "budget IN - OUT"
  bucket ts8            write-back with flopy's 8-decimal TS format (P5)  -> "input files reproduce the API run"
Also runs tools_api.py --test (the pitfall numbers that are not template modes; each in a child process).

Usage:
  python selftest.py [--exe PATH_TO_MF6] [--lib PATH_TO_LIBMF6] [--keep DIR] [--jobs 2] [--no-tools]
Default exe: <repo>/.bin/mf6; default lib: next to the exe (<repo>/.bin/_mf6_6_8_1/libmf6.so).
Workspaces go to --keep DIR (kept), else a temp dir (removed). Exit code 1 if any case does not behave as
expected. About 2 min with --jobs 2 on an idle node.
"""
from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEMPLATE = HERE.parent / "reference" / "api_template.py"
CHECK = HERE / "check_api.py"
TOOLS = HERE.parent / "tools_api.py"
REPO = HERE.parents[2]

# folder, template args, check expected to pass?, text a FAIL line must contain, headline numbers
CASES = [
    ("plain", ["--mode", "plain"], True, "", {"h_ctrl_min": 7.601917, "q_total": -43000.0, "replay_max_dh": 0.0}),
    ("cutoff", ["--mode", "cutoff"], True, "", {"h_ctrl_min": 8.721022, "q_total": -13000.0, "n_reduced": 20}),
    ("throttle", ["--mode", "throttle"], True, "", {"h_ctrl_min": 8.0, "q_total": -38087.011, "n_reduced": 20}),
    ("bucket", ["--mode", "bucket"], True, "", {"q_total": -21780.0, "ET": 222.4407, "R": 62.1001, "S_end": 87.4591,
                                                "rch_m3": 18785.291, "replay_max_dh": 0.0}),
    ("highlevel", ["--mode", "highlevel"], True, "", {"q_total": -38087.011, "lowlevel_max_dh": 0.0,
                                                      "lowlevel_max_dq": 0.0}),
    # negative controls: check_api must FAIL with this text
    ("xfail_cutoff_lag", ["--mode", "cutoff", "--variant", "lag"], False, "whenever the well pumps",
     {"h_ctrl_min": 7.739862, "q_total": -28000.0}),
    ("xfail_throttle_no_writeback", ["--mode", "throttle", "--variant", "no_writeback"], False,
     "input files reproduce the API run", {"q_total": -38087.011}),
    ("xfail_plain_no_finalize", ["--mode", "plain", "--variant", "no_finalize"], False, "finalize called", {}),
    ("xfail_bucket_mm", ["--mode", "bucket", "--variant", "mm"], False, "API-set stresses reach the budget", {}),
    ("xfail_bucket_early", ["--mode", "bucket", "--variant", "early"], False, "API-set stresses reach the budget", {}),
    ("xfail_bucket_late", ["--mode", "bucket", "--variant", "late"], False, "budget IN - OUT", {}),
    ("xfail_bucket_ts8", ["--mode", "bucket", "--variant", "ts8"], False, "input files reproduce the API run", {}),
]


def headline(out: str) -> dict:
    line = next((l for l in out.splitlines() if l.startswith("mode=")), "")
    vals = {}
    for k, v in re.findall(r"([A-Za-z_0-9]+)=([-+0-9.eE]+)", line):
        try:
            vals[k] = float(v)
        except ValueError:
            pass
    return vals


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--lib", default=None, help="libmf6.so (default: next to --exe)")
    ap.add_argument("--keep", default=None, help="build the workspaces in DIR and keep them")
    ap.add_argument("--jobs", type=int, default=2, help="cases run at a time (default 2)")
    ap.add_argument("--no-tools", action="store_true", help="skip tools_api.py --test")
    a = ap.parse_args()
    root = Path(a.keep) if a.keep else Path(tempfile.mkdtemp(prefix="api_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    root = root.resolve()
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    py = sys.executable
    exe = str(Path(a.exe).resolve())
    sys.path.insert(0, str(HERE.parent))
    sys.dont_write_bytecode = True
    import tools_api as ta
    lib = ta.find_libmf6(a.lib, exe)
    print(f"exe {exe}\nlib {lib}")
    ok_all = True
    t_all = time.time()
    if not a.no_tools:
        r = subprocess.run([py, str(TOOLS), "--test", "--lib", lib, "--exe", exe, "--work", str(root / "_tools_test")],
                           capture_output=True, text=True, env=env)
        good = r.returncode == 0
        ok_all &= good
        print(r.stdout.strip())
        print(f"[{'PASS' if good else 'FAIL'}] tools_api.py --test -> rc={r.returncode}")
        if not good:
            print(r.stderr[-1500:])
        shutil.rmtree(root / "_tools_test", ignore_errors=True)   # not a template workspace

    def one(case):
        name, targs, expect_pass, must, nums = case
        out, good_all = [], True
        ws = root / name
        if ws.exists():
            shutil.rmtree(ws)
        t0 = time.time()
        r = subprocess.run([py, str(TEMPLATE), *targs, "--ws", str(ws), "--exe", exe, "--lib", lib],
                           capture_output=True, text=True, env=env)
        line = next((l for l in r.stdout.splitlines() if l.startswith("mode=")), "")
        if not (ws / ta.LOG).exists() or r.returncode != 0:
            return False, [f"[FAIL] {name}: template run failed (rc={r.returncode})\n{r.stdout[-1500:]}{r.stderr[-1500:]}"]
        out.append(f"--- {name} ({time.time() - t0:.1f} s): {line or '(no summary line: the process ended early)'}")
        got = headline(r.stdout)
        for lab, want in nums.items():
            v = got.get(lab)
            good = v is not None and abs(v - want) <= 1e-6 * max(abs(want), 1.0)
            good_all &= good
            out.append(f"[{'PASS' if good else 'FAIL'}] {name}: {lab} = {v} (expected {want}, verified run)")
        r = subprocess.run([py, str(CHECK), str(ws), "--exe", exe], capture_output=True, text=True, env=env)
        lines = [l for l in r.stdout.splitlines() if l.startswith("[")]
        out += ["    " + l[:220] for l in lines]
        fails = [l for l in lines if l.startswith("[FAIL]")]
        good = r.returncode == 0 if expect_pass else (r.returncode == 1 and any(must in l for l in fails))
        good_all &= good
        out.append(f"[{'PASS' if good else 'FAIL'}] {name}: check_api.py -> rc={r.returncode} "
                   f"(expected {'0' if expect_pass else '1 with FAIL ' + repr(must) + ' (negative control)'})")
        if r.returncode not in (0, 1):
            out.append(r.stderr[-1500:])
        return good_all, out

    with ThreadPoolExecutor(max_workers=max(1, a.jobs)) as ex:
        for good, out in ex.map(one, CASES):
            ok_all &= good
            print("\n".join(out), flush=True)
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    print(f"SELFTEST {'PASSED' if ok_all else 'FAILED'} ({time.time() - t_all:.0f} s)")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())

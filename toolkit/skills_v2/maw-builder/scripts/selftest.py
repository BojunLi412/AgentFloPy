"""Self-test of the MAW skill: run every template mode, then check_maw.py on it.

For each case this runs reference/maw_template.py in a fresh workspace (as a user would),
runs scripts/check_maw.py with the analytical options that fit the mode, and compares a
few headline numbers with the verified values (tolerance 0.5 %; most are quoted in details.md). Two negative
controls must FAIL: the Thiem check with T off by 10 %, and the head-limited run checked
without --allow-reduction (the shortfall must not pass quietly).

Usage:
  python selftest.py [--exe PATH_TO_MF6] [--root DIR] [--keep]
Default exe: <repo>/.bin/mf6. Workspaces go to --root (default: a temp dir, removed unless --keep).
Exit code 1 if any case does not behave as expected.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEMPLATE = HERE.parent / "reference" / "maw_template.py"
CHECK = HERE / "check_maw.py"
REPO = HERE.parents[2]

# name, template args, check args, check expected to pass?, headline numbers {label: verified value}
CASES = [
    ("thiem", ["--mode", "thiem"], ["--thiem", "100", "50"], True,
     {"well-bore head": 12.0443}),
    ("thiem-cumulative", ["--mode", "thiem", "--condeqn", "CUMULATIVE"],
     ["--thiem", "100", "50", "--skin", "2", "0.5", "10"], True, {"well-bore head": 6.9213}),
    ("multilayer", ["--mode", "multilayer"], [], True,
     {"well-bore head": 34.6815, "L1": 219.61, "L3": 280.39}),
    ("headlimit", ["--mode", "headlimit"], ["--allow-reduction"], True,
     {"RATE": -350.82, "well-bore head": 1.5567}),
    ("transient", ["--mode", "transient"], ["--theis", "100", "1e-4", "20", "--tmin", "0.02"], True,
     {"well-bore head": 12.3513}),
    # negative controls: the check must FAIL
    ("xfail: thiem T off by 10 %", ["--mode", "thiem"], ["--thiem", "90", "50"], False, {}),
    ("xfail: headlimit shortfall not allowed", ["--mode", "headlimit"], [], False, {}),
]


def headline(out: str) -> dict[str, float]:
    """Numbers from the template's summary line."""
    import re
    line = next((l for l in out.splitlines() if l.startswith("mode=")), "")
    vals = {}
    m = re.search(r"well-bore head=([-0-9.]+)", line)
    if m:
        vals["well-bore head"] = float(m.group(1))
    m = re.search(r"RATE=([-0-9.]+)", line)
    if m:
        vals["RATE"] = float(m.group(1))
    for lay, q in re.findall(r"(L\d+): ([-0-9.]+)", line):
        vals[lay] = float(q)
    return vals


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--root", default=None)
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    root = Path(a.root) if a.root else Path(tempfile.mkdtemp(prefix="maw_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    py = sys.executable
    ok_all = True
    built: dict[tuple, Path] = {}
    for name, targs, cargs, expect_pass, nums in CASES:
        key = tuple(targs)
        if key not in built:
            ws = root / ("ws_" + "_".join(t.strip("-") for t in targs))
            if ws.exists():
                shutil.rmtree(ws)
            r = subprocess.run([py, str(TEMPLATE), *targs, "--ws", str(ws), "--exe", a.exe],
                               capture_output=True, text=True, env=env)
            if r.returncode != 0:
                print(f"[FAIL] {name}: template run failed\n{r.stdout[-1500:]}{r.stderr[-1500:]}")
                ok_all = False
                continue
            built[key] = ws
            print(f"--- {name}: {r.stdout.strip().splitlines()[-1]}")
            got = headline(r.stdout)
            for lab, want in nums.items():
                v = got.get(lab)
                good = v is not None and abs(v - want) <= 0.005 * abs(want)
                ok_all &= good
                print(f"[{'PASS' if good else 'FAIL'}] {name}: {lab} = {v} (expected {want}, verified run)")
        ws = built[key]
        r = subprocess.run([py, str(CHECK), str(ws), *cargs], capture_output=True, text=True, env=env)
        lines = [l for l in r.stdout.splitlines() if l.startswith("[")]
        for l in lines:
            print("    " + l)
        good = (r.returncode == 0) == expect_pass
        ok_all &= good
        print(f"[{'PASS' if good else 'FAIL'}] {name}: check_maw.py {' '.join(cargs)} -> rc={r.returncode}"
              f" (expected {'0' if expect_pass else '1 (negative control)'})")
    if not a.keep and not a.root:
        shutil.rmtree(root, ignore_errors=True)
    print("SELFTEST " + ("PASSED" if ok_all else "FAILED"))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())

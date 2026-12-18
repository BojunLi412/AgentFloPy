"""Self-test of the HFB skill: run every template mode, then check_hfb.py on it.

For each case this runs reference/hfb_template.py in a fresh workspace (as a user would), runs
scripts/check_hfb.py with the analytical option that fits the mode (--series for series and disv,
--ref <low-K twin> for partial and multilayer), and compares headline numbers with the verified
values (tolerance 0.5 %; quoted in details.md). Three negative controls must FAIL: K passed as hydchr
(series flux 45 % low), XT3D + HFB on the triangle mesh (skewed faces, flux +4.6 %), and a negative
hydchr of -1.5 (a multiplier that increases the conductance).

Usage:
  python selftest.py [--exe PATH_TO_MF6] [--root DIR] [--keep]
Default exe: <repo>/.bin/mf6. Workspaces go to --root (default: a temp dir, removed unless --keep).
Exit code 1 if any case does not behave as expected.
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEMPLATE = HERE.parent / "reference" / "hfb_template.py"
CHECK = HERE / "check_hfb.py"
REPO = HERE.parents[2]
SERIES = ["--series", "20", "10", "1000", "10", "0.002"]

# name, template args, check args ({ws:ARGS} = the workspace built with those template args),
# check expected to pass?, headline numbers {label: verified value}. check args None: a low-K reference
# model without HFB, used by the next case's --ref (check_all runs only check_gwf on it)
CASES = [
    ("series", ["--mode", "series"], SERIES, True, {"barrier flow": 1.6667, "jump": 8.3500}),
    ("partial-lowk (reference)", ["--mode", "partial-lowk"], None, True, {"CHD inflow": 384.6981}),
    ("partial", ["--mode", "partial"], ["--ref", "{ws:--mode partial-lowk}"], True,
     {"CHD inflow": 384.9434, "barrier flow": 23.7812}),
    ("multilayer-lowk (reference)", ["--mode", "multilayer-lowk"], None, True, {"CHD inflow": 29.0857}),
    ("multilayer", ["--mode", "multilayer"], ["--ref", "{ws:--mode multilayer-lowk}"], True,
     {"CHD inflow": 29.1072, "barrier flow": 0.2368}),
    ("disv", ["--mode", "disv"], SERIES, True, {"barrier flow": 16.7118}),
    # negative controls: the check must FAIL
    ("xfail: K passed as hydchr", ["--mode", "series", "--hydchr", "0.001"], SERIES, False, {"barrier flow": 0.9091}),
    ("xfail: XT3D + HFB on triangles", ["--mode", "disv", "--xt3d"], SERIES, False, {"barrier flow": 17.4394}),
    ("xfail: hydchr -1.5 (multiplier)", ["--mode", "series", "--hydchr", "-1.5"], [], False, {"barrier flow": 10.0334}),
]


def headline(out: str) -> dict[str, float]:
    line = next((l for l in out.splitlines() if l.startswith("mode=")), "")
    vals = {}
    for lab, pat in (("CHD inflow", r"CHD inflow=([-0-9.]+)"), ("barrier flow", r"barrier flow=([-0-9.na]+)"),
                     ("jump", r"jump=([-0-9.]+)")):
        m = re.search(pat, line)
        if m and m.group(1) != "nan":
            vals[lab] = float(m.group(1))
    return vals


def wsname(targs):
    return "ws_" + "_".join((t[2:] if t.startswith("--") else ("m" + t[1:] if t.startswith("-") else t)).replace(".", "p") for t in targs)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--root", default=None)
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    root = Path(a.root) if a.root else Path(tempfile.mkdtemp(prefix="hfb_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    py = sys.executable
    ok_all = True
    for name, targs, cargs, expect_pass, nums in CASES:
        ws = root / wsname(targs)
        if ws.exists():
            shutil.rmtree(ws)
        r = subprocess.run([py, str(TEMPLATE), *targs, "--ws", str(ws), "--exe", a.exe],
                           capture_output=True, text=True, env=env)
        if r.returncode != 0:
            print(f"[FAIL] {name}: template run failed\n{r.stdout[-1500:]}{r.stderr[-1500:]}")
            ok_all = False
            continue
        print(f"--- {name}: {r.stdout.strip().splitlines()[-1]}")
        got = headline(r.stdout)
        for lab, want in nums.items():
            v = got.get(lab)
            good = v is not None and abs(v - want) <= 0.005 * abs(want)
            ok_all &= good
            print(f"[{'PASS' if good else 'FAIL'}] {name}: {lab} = {v} (expected {want}, verified run)")
        if cargs is None:
            continue
        args = [str(root / wsname(c[4:-1].split())) if c.startswith("{ws:") else c for c in cargs]
        r = subprocess.run([py, str(CHECK), str(ws), *args], capture_output=True, text=True, env=env)
        for l in r.stdout.splitlines():
            if l.startswith("["):
                print("    " + l)
        if r.returncode not in (0, 1):
            print(r.stderr[-2000:])
        good = (r.returncode == 0) == expect_pass and r.returncode in (0, 1)
        ok_all &= good
        shown = " ".join(Path(x).name if "/" in x else x for x in args)
        print(f"[{'PASS' if good else 'FAIL'}] {name}: check_hfb.py {shown} -> rc={r.returncode}"
              f" (expected {'0' if expect_pass else '1 (negative control)'})")
    if not a.keep and not a.root:
        shutil.rmtree(root, ignore_errors=True)
    print("SELFTEST " + ("PASSED" if ok_all else "FAILED"))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())

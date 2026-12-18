"""Self-test of the CSUB skill: run every template mode, then check_csub.py on it.

For each case this runs reference/csub_template.py in a fresh workspace (as a user would), runs
scripts/check_csub.py with the analytical options that fit the mode (the coarse mode also runs
gwf-builder's check_gwf.py against Theis with S = (Ske + theta*beta*gammaw) * b), and compares the
headline numbers with the verified values (tolerance 0.5 %; quoted in details.md). Four negative
controls must FAIL: the delay mode with ndelaycells 3, the Terzaghi check given the total clay
thickness (20 m, rnb 1) instead of one 4 m bed, or kv in m/s, and the HEAD_BASED delay mode with
pcs0 = +2 (a no-op: its subsidence equals pcs0 = 0, P1; bench3 MSP02).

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
TEMPLATE = HERE.parent / "reference" / "csub_template.py"
CHECK = HERE / "check_csub.py"
REPO = HERE.parents[2]
CHECK_GWF = REPO / "skills_v2" / "gwf-builder" / "scripts" / "check_gwf.py"

S_COARSE = f"{(2.0e-5 + 0.3 * 4.6512e-10 * 9806.65) * 50.0:.6e}"     # (Ske + theta beta gammaw) b
TERZ = ["--terzaghi", "1e-5", "1e-3", "4", "5", "5"]                  # KV SSV B RNB DH of the delay mode

# name, template args, (check script, check args), check expected to pass?, headline numbers {label: value}
CASES = [
    ("coarse", ["--mode", "coarse"], (CHECK, ["--stress-path"]), True, {"max": 0.004603}),
    ("coarse vs Theis (check_gwf)", ["--mode", "coarse"],
     (CHECK_GWF, ["--theis", "-2000", "500", S_COARSE, "0", "100", "200", "400", "--tmin", "0.5"]), True, {}),
    ("nodelay", ["--mode", "nodelay"], (CHECK, ["--stress-path"]), True, {"max": 0.057720}),
    ("delay", ["--mode", "delay"], (CHECK, TERZ), True, {"max": 0.101417}),
    ("subsidence", ["--mode", "subsidence"], (CHECK, ["--stress-path"]), True,
     {"max": 0.022155, "final": 0.017843}),
    # negative controls: the check must FAIL
    ("xfail: ndelaycells 3 vs Terzaghi", ["--mode", "delay", "--ndelaycells", "3"], (CHECK, TERZ), False, {}),
    ("xfail: Terzaghi with the total thickness as one bed", ["--mode", "delay"],
     (CHECK, ["--terzaghi", "1e-5", "1e-3", "20", "1", "5"]), False, {}),
    ("xfail: Terzaghi with kv in m/s", ["--mode", "delay"],
     (CHECK, ["--terzaghi", "1.157e-10", "1e-3", "4", "5", "5"]), False, {}),
    # HEAD_BASED pcs0 +2: identical to 0 (same headline), so the input check must FAIL it (P1)
    ("xfail: HEAD_BASED pcs0 +2 (a no-op)", ["--mode", "delay", "--pcs0", "2"], (CHECK, []), False,
     {"max": 0.101417}),
]


def headline(out: str) -> dict[str, float]:
    line = next((l for l in out.splitlines() if l.startswith("mode=")), "")
    vals = {}
    for key in ("max", "final"):
        m = re.search(rf"\b{key}=([-0-9.eE]+) m", line)
        if m:
            vals[key] = float(m.group(1))
    return vals


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--root", default=None)
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    root = Path(a.root) if a.root else Path(tempfile.mkdtemp(prefix="csub_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    py = sys.executable
    ok_all = True
    built: dict[tuple, Path] = {}
    for name, targs, (script, cargs), expect_pass, nums in CASES:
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
                print(f"[{'PASS' if good else 'FAIL'}] {name}: land subsidence {lab} = {v} m "
                      f"(expected {want}, verified run)")
        ws = built[key]
        r = subprocess.run([py, str(script), str(ws), *cargs], capture_output=True, text=True, env=env)
        for l in r.stdout.splitlines():
            if l.startswith("[") or "Terzaghi interbed" in l:
                print("    " + l.strip())
        good = (r.returncode == 0) == expect_pass
        ok_all &= good
        print(f"[{'PASS' if good else 'FAIL'}] {name}: {script.name} {' '.join(cargs)} -> rc={r.returncode}"
              f" (expected {'0' if expect_pass else '1 (negative control)'})")
    if not a.keep and not a.root:
        shutil.rmtree(root, ignore_errors=True)
    print("SELFTEST " + ("PASSED" if ok_all else "FAILED"))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())

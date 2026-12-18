"""Self-test of the timeseries skill: run every template mode, then check_timeseries.py on it.

For each case this runs reference/timeseries_template.py in a fresh workspace (as a user would), runs
scripts/check_timeseries.py with the options that fit, and compares headline numbers of the template's
summary line with the verified values (details.md). Negative controls must FAIL the check:
  wel LINEAREND (volume != integral of the series), spc missing-spc-row (well 2 enters at C = 0),
  spc --ats no-percel (Courant 7.3 under ATS), ats coarse-ats vs the fixed-step reference, and an ATS
  report time that is not a saved time.

Usage:
  python selftest.py [--exe PATH_TO_MF6] [--keep DIR]
Default exe: <repo>/.bin/mf6. Workspaces go to DIR/<case> with --keep (kept), else to a temp dir (removed).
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
TEMPLATE = HERE.parent / "reference" / "timeseries_template.py"
CHECK = HERE / "check_timeseries.py"
REPO = HERE.parents[2]

# workspace, template args, check args ({ws} = the workspace), check expected to pass?, headline numbers
CASES = [
    ("wel_STEPWISE", ["--mode", "wel", "--method", "STEPWISE"], [], True,
     {"V[0,30] budget": -10375.0, "V[0,30] err": 0.0, "V[5,20] err": 2.443}),
    ("wel_LINEAR", ["--mode", "wel", "--method", "LINEAR"], [], True,
     {"V[0,30] budget": -10425.0, "V[0,30] err": 0.0, "V[5,20] err": 1.403}),
    ("rch_STEPWISE", ["--mode", "rch", "--method", "STEPWISE"], [], True, {"V_rch": 6048.0, "dh": 0.0}),
    ("rch_LINEAR", ["--mode", "rch", "--method", "LINEAR"], [], True, {"V_rch": 6048.0, "dh": 1.01e-2}),
    ("chd_LINEAREND", ["--mode", "chd"], [], True, {"h4": 11.6, "lag": 0.0}),
    ("ats", ["--mode", "ats"], ["--ref", "{ws}/ref", "--report-times", "1", "10"], True,
     {"steps": 92, "ref steps": 400, "s_ats": 3.5621, "s_ref": 3.5668}),
    ("spc", ["--mode", "spc"], [], True, {"mass": 48.0, "steps": 20}),
    ("spc_ats", ["--mode", "spc", "--ats"], [], True, {"mass": 48.0, "steps": 23, "courant": 1.0}),
    # negative controls: the check must FAIL
    ("xfail_wel_LINEAREND", ["--mode", "wel", "--method", "LINEAREND"], [], False,
     {"V[0,30] err": 0.298, "V[2.4,19.7143] err": -8.637}),
    ("xfail_spc_missing_row", ["--mode", "spc", "--variant", "missing-spc-row"], [], False, {"mass": 36.0}),
    ("xfail_spc_ats_no_percel", ["--mode", "spc", "--ats", "--variant", "no-percel"], [], False,
     {"steps": 8, "courant": 7.30}),
    ("xfail_ats_coarse", ["--mode", "ats", "--variant", "coarse-ats"], ["--ref", "{ws}/ref"], False,
     {"steps": 25, "s_ats": 3.5327}),
    ("ats#report_t2", None, ["--report-times", "2"], False, {}),       # reuses the "ats" workspace
]


def headline(out: str) -> dict:
    line = next((l for l in out.splitlines() if l.startswith("mode=")), "")
    v = {}
    pats = {
        "V[0,30] budget": r"V\[0,30\] budget=([-0-9.]+)", "V[0,30] err": r"V\[0,30\][^%]*err=([-+0-9.]+)%",
        "V[5,20] err": r"V\[5,20\][^%]*err=([-+0-9.]+)%", "V[2.4,19.7143] err": r"V\[2\.4,19\.7143\][^%]*err=([-+0-9.]+)%",
        "V_rch": r"TAS=([-0-9.]+) stress", "dh": r"TAS vs SP=([-0-9.e+]+)", "h4": r"t=4 d: ([-0-9.]+)",
        "lag": r"series\(t_end of step\)\|=([-0-9.]+)", "steps": r"steps(?: ATS)?=([0-9]+)",
        "ref steps": r"ref=([0-9]+)  s", "s_ats": r"10 d\) ATS=([-0-9.]+)", "s_ref": r" ref=([-0-9.]+) Theis",
        "mass": r"budget=([-0-9.]+) \(lst", "courant": r"Courant=([-0-9.]+)",
    }
    for k, p in pats.items():
        m = re.search(p, line)
        if m:
            v[k] = float(m.group(1))
    return v


def close(got, want):
    if got is None:
        return False
    if want == 0:
        return abs(got) <= 1e-3
    return abs(got - want) <= max(0.005 * abs(want), 1e-3)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--keep", default=None, metavar="DIR", help="build the workspaces in DIR and keep them")
    a = ap.parse_args()
    root = Path(a.keep) if a.keep else Path(tempfile.mkdtemp(prefix="ts_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    py = sys.executable
    exe = str(Path(a.exe).resolve())
    ok_all = True
    for name, targs, cargs, expect_pass, nums in CASES:
        wsname = name.split("#")[0]
        ws = root / wsname
        if targs is not None:
            if ws.exists():
                shutil.rmtree(ws)
            r = subprocess.run([py, str(TEMPLATE), *targs, "--ws", str(ws), "--exe", exe],
                               capture_output=True, text=True, env=env)
            if r.returncode != 0:
                print(f"[FAIL] {name}: template run failed\n{r.stdout[-1500:]}{r.stderr[-1500:]}")
                ok_all = False
                continue
            print(f"--- {name}: {r.stdout.strip().splitlines()[-1]}")
            got = headline(r.stdout)
            for lab, want in nums.items():
                g = got.get(lab)
                good = close(g, want)
                ok_all &= good
                print(f"[{'PASS' if good else 'FAIL'}] {name}: {lab} = {g} (expected {want}, verified run)")
        cmd = [py, str(CHECK), str(ws), *[c.format(ws=ws) for c in cargs]]
        r = subprocess.run(cmd, capture_output=True, text=True, env=env)
        for l in r.stdout.splitlines():
            if l.startswith(("[FAIL]", "[WARN]")) or (expect_pass and l.startswith("[PASS]")):
                print("    " + l[:220])
        if r.returncode not in (0, 1):
            print(r.stderr[-2000:])
        good = (r.returncode == 0) == expect_pass and r.returncode in (0, 1)
        ok_all &= good
        print(f"[{'PASS' if good else 'FAIL'}] {name}: check_timeseries.py {' '.join(cargs)} -> rc={r.returncode}"
              f" (expected {'0' if expect_pass else '1 (negative control)'})")
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    print("SELFTEST " + ("PASSED" if ok_all else "FAILED"))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())

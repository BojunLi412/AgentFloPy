"""Self-test of the iterate skill: run every template mode, then check_iterate.py (+ check_all) on it.

For each case this runs reference/iterate_template.py in a fresh workspace (as a user would),
compares the headline numbers with the verified values (tolerance 0.5 %; quoted in details.md),
then runs scripts/check_iterate.py, which also runs skills_v2/tools/check_all.py on the final model.
Negative controls must FAIL check_iterate with the expected text:
  drawdown nocheck   convergence failures ignored (P1)        -> "every run terminated normally"
  drawdown cellcentre constraint read at the cell centre (P7)  -> "recomputed from the final model"
  drawdown nowrite   set_data without .write() (P8)            -> "outputs change when the parameters change"
  plume naive        bisection over a non-monotone range (P4)  -> "constraint active at the answer"
  calib2 nonid       all observations in zone 1 (P9)           -> "parameters identifiable"
  sensitivity loose  FD step below the solver closure (P2)     -> "FD steps change outputs"
Also runs tools_iterate.py --test (bisection, fit, Runner on MF6).

Usage:
  python selftest.py [--exe PATH_TO_MF6] [--keep DIR] [--jobs 2]
Default exe: <repo>/.bin/mf6. Workspaces go to --keep DIR (kept), else a temp dir (removed).
Exit code 1 if any case does not behave as expected. About 1 min with --jobs 2 on an idle node.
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
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEMPLATE = HERE.parent / "reference" / "iterate_template.py"
CHECK = HERE / "check_iterate.py"
TOOLS = HERE.parent / "tools_iterate.py"
REPO = HERE.parents[2]

# folder, template args, check expected to pass?, text a FAIL line must contain, headline numbers
CASES = [
    ("drawdown", ["--mode", "drawdown"], True, "", {"Qmax": 943.36, "Dupuit-Thiem": 947.24, "Qmax_dx20": 941.41}),
    ("drawdown_confined", ["--mode", "drawdown", "--variant", "confined"], True, "",
     {"Qmax": 1449.22, "Thiem": 1457.30, "superposition": 1450.82}),
    # v2.7: XT3D on in the template's DSP (was xt3d_off): Qmax 58.98 -> 66.41, Cmax_scan 0.55326 -> 0.57882
    ("plume", ["--mode", "plume"], True, "", {"Qmax": 66.41, "Cmax_scan": 0.57882}),
    ("stream", ["--mode", "stream"], True, "", {"Qmax": 677.73, "gauge_Q0": 911.003}),
    ("calib1", ["--mode", "calib1"], True, "", {"K": 7.871, "cond": 1.0}),
    ("calib2", ["--mode", "calib2"], True, "", {"K1": 4.93, "K2": 17.28, "cond": 20.75}),
    ("calib2_linear", ["--mode", "calib2", "--variant", "linear"], True, "", {"K1": 4.93, "K2": 17.28}),
    ("sensitivity", ["--mode", "sensitivity"], True, "", {"css_K1": 33.91, "css_K2": 2.04, "css_RCH": 163.74}),
    # negative controls: check_iterate must FAIL with this text
    ("xfail_drawdown_nocheck", ["--mode", "drawdown", "--variant", "nocheck"], False,
     "every run terminated normally", {"Qmax": 974.61}),
    ("xfail_drawdown_cellcentre", ["--mode", "drawdown", "--variant", "cellcentre"], False,
     "recomputed from the final model", {"Qmax": 933.59}),
    ("xfail_drawdown_nowrite", ["--mode", "drawdown", "--variant", "nowrite"], False,
     "outputs change when the parameters change", {}),
    ("xfail_plume_naive", ["--mode", "plume", "--variant", "naive"], False,
     "constraint active at the answer", {"Qmax": 1199.71}),
    ("xfail_calib2_nonid", ["--mode", "calib2", "--variant", "nonid"], False, "parameters identifiable", {}),
    ("xfail_sensitivity_loose", ["--mode", "sensitivity", "--variant", "loose"], False, "FD steps change outputs", {}),
]


def headline(out: str) -> dict[str, float]:
    line = next((l for l in out.splitlines() if l.startswith("mode=")), "")
    vals = {}
    for k, v in re.findall(r"([A-Za-z_0-9-]+)=([-+0-9.eE]+)", line):
        try:
            vals[k] = float(v)
        except ValueError:
            pass
    m = re.search(r"css (.*?) css\(", line)
    if m:
        for k, v in re.findall(r"(\w+)=([-0-9.]+)", m.group(1)):
            vals[f"css_{k}"] = float(v)
    return vals


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--keep", default=None, help="build the workspaces in DIR and keep them")
    ap.add_argument("--jobs", type=int, default=2, help="cases run at a time (default 2)")
    a = ap.parse_args()
    root = Path(a.keep) if a.keep else Path(tempfile.mkdtemp(prefix="iterate_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    py = sys.executable
    exe = str(Path(a.exe).resolve())
    ok_all = True
    t_all = time.time()
    r = subprocess.run([py, str(TOOLS), "--test", "--exe", exe], capture_output=True, text=True, env=env)
    good = r.returncode == 0
    ok_all &= good
    print(f"[{'PASS' if good else 'FAIL'}] tools_iterate.py --test -> rc={r.returncode}")
    if not good:
        print(r.stdout[-1500:] + r.stderr[-1500:])
    def one(case):
        name, targs, expect_pass, must, nums = case
        out, good_all = [], True
        ws = root / name
        if ws.exists():
            shutil.rmtree(ws)
        t0 = time.time()
        r = subprocess.run([py, str(TEMPLATE), *targs, "--ws", str(ws), "--exe", exe],
                           capture_output=True, text=True, env=env)
        line = next((l for l in r.stdout.splitlines() if l.startswith("mode=")), "")
        if not (ws / "iterate_log.json").exists() or (expect_pass and r.returncode != 0):
            return False, [f"[FAIL] {name}: template run failed (rc={r.returncode})\n{r.stdout[-1500:]}{r.stderr[-1500:]}"]
        out.append(f"--- {name} ({time.time() - t0:.1f} s): {line}")
        got = headline(r.stdout)
        for lab, want in nums.items():
            v = got.get(lab)
            good = v is not None and abs(v - want) <= 0.005 * max(abs(want), 1e-12)
            good_all &= good
            out.append(f"[{'PASS' if good else 'FAIL'}] {name}: {lab} = {v} (expected {want}, verified run)")
        # negative controls: check_all on the final model is irrelevant to the expected FAIL -> skip it
        r = subprocess.run([py, str(CHECK), str(ws)] + ([] if expect_pass else ["--no-check-all"]),
                           capture_output=True, text=True, env=env)
        lines = [l for l in r.stdout.splitlines() if l.startswith("[")]
        out += ["    " + l[:200] for l in lines]
        fails = [l for l in lines if l.startswith("[FAIL]")]
        good = r.returncode == 0 if expect_pass else (r.returncode == 1 and any(must in l for l in fails))
        good_all &= good
        out.append(f"[{'PASS' if good else 'FAIL'}] {name}: check_iterate.py -> rc={r.returncode} "
                   f"(expected {'0' if expect_pass else '1 with FAIL ' + repr(must) + ' (negative control)'})")
        return good_all, out

    from concurrent.futures import ThreadPoolExecutor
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

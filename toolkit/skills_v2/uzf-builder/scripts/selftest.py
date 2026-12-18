"""Self-test of the UZF skill: build every template mode, run it, run check_uzf.py on it.

Also runs four negative controls, which check_uzf.py must FAIL on the named line:
  no Newton (stacked column), RCH on top of UZF, wrong eps in --kw; and STO sy != thts - thtr, which
  it must WARN on (exit code 0: a problem may state sy and the water contents separately).
All parameters come from the imported template, so the test follows edits to it.

Usage:
  python selftest.py [--exe PATH_TO_MF6] [--work DIR] [--keep]
Exit code 1 if a positive case FAILs, a negative control passes, or a run fails.
"""

from __future__ import annotations

import argparse
import importlib.util
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.dont_write_bytecode = True

SKILL = Path(__file__).resolve().parents[1]
TEMPLATE = SKILL / "reference" / "uzf_template.py"
CHECK = SKILL / "scripts" / "check_uzf.py"
DEFAULT_EXE = SKILL.parents[1] / ".bin" / "mf6"


def load_template():
    spec = importlib.util.spec_from_file_location("_uzf_template", TEMPLATE)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def run_case(t, ws: Path, exe: str, mode: str, check_args: list[str], edit=None, **build_kw):
    if ws.exists():
        shutil.rmtree(ws)
    sim = t.build(ws, exe, mode, **build_kw)
    if edit:
        edit(sim)
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        return None, "MF6 failed:\n" + "\n".join(buff[-15:])
    p = subprocess.run([sys.executable, str(CHECK), str(ws), *check_args], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(DEFAULT_EXE))
    ap.add_argument("--work", help="parent folder for the workspaces (default: a temp dir)")
    ap.add_argument("--keep", action="store_true", help="keep the workspaces")
    a = ap.parse_args()
    t = load_template()
    work = Path(a.work) if a.work else Path(tempfile.mkdtemp(prefix="uzf_selftest_"))
    work.mkdir(parents=True, exist_ok=True)

    depth = t.TOP_C - t.WT_C
    kw = ["--kw", *(repr(v) for v in (t.FINF_C, t.VKS, t.THTR, t.THTS, t.EPS, depth))]
    kw_bad = ["--kw", *(repr(v) for v in (t.FINF_C, t.VKS, t.THTR, t.THTS, t.EPS + 0.5, depth))]

    def bad_sy(sim):
        sim.get_model(t.GWF).sto.sy.set_data(t.SY - 0.05)

    # (name, mode, check args, expect_fail_line or None ("WARN:" prefix = expect a [WARN] line, rc 0), edit,
    #  build kwargs)
    cases = [
        ("column", "column", kw, None, None, {}),
        ("et", "et", ["--et", repr(t.PET_E)], None, None, {}),
        ("hillslope", "hillslope", ["--expect-seep"], None, None, {}),
        ("uzt", "uzt", kw + ["--gwt", t.GWT, "--cinf", repr(t.C_INF)], None, None, {}),
        ("neg_no_newton", "column", kw, "applied infiltration reached UZF", None, {"newton": False}),
        ("neg_rch_twice", "column", kw, "no RCH package next to UZF", None, {"extra_rch": t.FINF_C}),
        ("neg_sy", "column", kw, "WARN:STO sy == thts - thtr", bad_sy, {}),
        ("neg_eps_in_kw", "column", kw_bad, "wetting-front arrival vs kinematic wave", None, {}),
    ]
    bad = 0
    for name, mode, args, xfail, edit, bkw in cases:
        t0 = time.time()
        rc, out = run_case(t, work / name, a.exe, mode, args, edit, **bkw)
        dt = time.time() - t0
        if rc is None:
            status, bad = "ERROR", bad + 1
        elif xfail is None:
            status = "PASS" if rc == 0 else "FAIL"
        elif xfail.startswith("WARN:"):
            xfail = xfail[5:]
            hit = any(l.startswith("[WARN]") and xfail in l for l in out.splitlines())
            status = "PASS (expected WARN flagged)" if (rc == 0 and hit) else "FAIL (negative control not flagged)"
        else:
            hit = any(l.startswith("[FAIL]") and xfail in l for l in out.splitlines())
            status = "PASS (expected FAIL caught)" if (rc == 1 and hit) else "FAIL (negative control not caught)"
        if not status.startswith("PASS"):
            bad += status != "ERROR"
        print(f"=== {name:15s} mode={mode:9s} {status}  ({dt:.1f} s)")
        keep = [l for l in out.splitlines()
                if (xfail is None and (l.startswith("[") or l.startswith("  ")))
                or (xfail is not None and xfail in l) or l.startswith("[WARN]")]
        for l in keep:
            print("    " + l)
    if not a.keep and not a.work:
        shutil.rmtree(work, ignore_errors=True)
    print(f"\nselftest: {len(cases) - bad}/{len(cases)} cases OK" + (f"  (workspaces in {work})" if a.keep or a.work else ""))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())

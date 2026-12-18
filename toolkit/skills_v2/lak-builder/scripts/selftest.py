"""Self-test of the lak-builder skill: every template mode must PASS check_lak.py, and each
negative control (a SKILL.md pitfall planted in a template mode) must FAIL it; the LKT-without-
concentration-file control must give a WARN with exit code 0 (a missing output, not a model error).

Usage:
  python selftest.py [--exe PATH_TO_MF6] [--keep DIR]
Default exe: <repo>/.bin/mf6. Workspaces go to a temp dir that is deleted, unless --keep.
Exit code 1 if a mode fails its check, a negative control passes, or a run errors.
"""

from __future__ import annotations

import argparse
import importlib.util
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
SKILL = HERE.parent
REPO = SKILL.parents[1]
CHECK = HERE / "check_lak.py"


def template():
    spec = importlib.util.spec_from_file_location("_lak_tmpl", SKILL / "reference" / "lak_template.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def run_sim(sim, edit_files=None) -> None:
    sim.write_simulation(silent=True)
    for fname, old, new in edit_files or []:
        p = Path(sim.sim_path) / fname
        p.write_text(p.read_text().replace(old, new))
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise RuntimeError("MF6 failed:\n" + "\n".join(buff[-20:]))


def check(ws: Path, args: list[str]) -> tuple[int, list[str], str]:
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1")
    p = subprocess.run([sys.executable, str(CHECK), str(ws), *args], capture_output=True, text=True, env=env)
    lines = [l for l in p.stdout.splitlines() if l.startswith("[")]
    return p.returncode, lines, p.stdout + p.stderr


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--keep", type=Path)
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args()
    exe = str(Path(a.exe).resolve())
    base = a.keep.resolve() if a.keep else Path(tempfile.mkdtemp(prefix="lak_selftest_"))
    base.mkdir(parents=True, exist_ok=True)
    T = template()
    import flopy
    ver = subprocess.run([exe, "--version"], capture_output=True, text=True).stdout.strip()
    print(f"python {sys.version.split()[0]}  flopy {flopy.__version__}  {ver}\nworkspaces: {base}\n")

    cases = []   # (name, ws, check args, expect_fail, why)

    # ---- template modes: must PASS
    for mode, args in (("vertical", ["--expect", "steady"]),
                       ("horizontal", ["--expect", "steady"]),
                       ("transient", ["--expect", "transient"]),
                       ("lkt", ["--expect", "transient", "--gwt", T.GWT, "--cmin", "0", "--cmax", str(T.C_LAKE0)])):
        ws = base / mode
        run_sim(T.build(ws, exe, mode))
        cases.append((f"mode {mode}", ws, args, False, ""))

    # ---- negative controls: must FAIL
    # P7: rainfall entered as a volume (m3/d) instead of a rate (m/d)
    ws = base / "xfail_rain_volume"
    sim = T.build(ws, exe, "vertical")
    lak = sim.get_model(T.GWF).get_package(T.LAK_PNAME)
    area = len(T.LAKE_CELLS) * T.DELR * T.DELC
    lak.perioddata.set_data({0: [[0, "rainfall", T.RAIN * area], [0, "evaporation", T.EVAP]]})
    run_sim(sim)
    cases.append(("xfail rainfall as m3/d", ws, ["--expect", "steady"], True, "lake depth"))
    # P5: lake strt given as a depth
    ws = base / "xfail_strt_depth"
    sim = T.build(ws, exe, "transient")
    lak = sim.get_model(T.GWF).get_package(T.LAK_PNAME)
    pdat = lak.packagedata.get_data()
    pdat["strt"] = 1.0
    lak.packagedata.set_data(pdat)
    run_sim(sim)
    cases.append(("xfail strt = depth 1 m", ws, ["--expect", "transient"], True, "strt"))
    # P10: IMPLICIT, perched lake, aquifer starting at land surface -> stage stuck at the bottom
    ws = base / "xfail_implicit_perched"
    sim = T.build(ws, exe, "vertical")
    g = sim.get_model(T.GWF)
    spd = g.chd.stress_period_data.get_data(0)
    spd["head"] = np.where(spd["head"] > 11.0, 8.0, 7.5)
    g.chd.stress_period_data.set_data({0: spd})
    g.ic.strt.set_data(T.TOP)
    g.get_package(T.LAK_PNAME).implicit.set_data(True)
    run_sim(sim, edit_files=[(f"{T.GWF}.ims", "moderate", "simple")])
    cases.append(("xfail implicit perched lake", ws, ["--expect", "steady"], True, "LAK-1 package budget"))
    # same model, default solver: must PASS (the control is the solver, not the setup)
    ws = base / "perched_default"
    sim = T.build(ws, exe, "vertical")
    g = sim.get_model(T.GWF)
    g.chd.stress_period_data.set_data({0: spd})
    g.ic.strt.set_data(T.TOP)
    run_sim(sim)
    cases.append(("perched lake, default solver", ws, ["--expect", "steady"], False, ""))
    # P12: LKT without a concentration file
    ws = base / "xfail_lkt_no_ucn"
    sim = T.build(ws, exe, "lkt")
    sim.get_model(T.GWT).get_package(T.LKT_PNAME).concentration_filerecord.set_data(None)
    run_sim(sim)
    # a missing output file is not a model error: check_lak WARNs (rc 0) that the lake C is not in the .ucn
    cases.append(("xwarn LKT without concentration file", ws, ["--gwt", T.GWT], "warn", "concentration + budget files"))

    nbad = 0
    w = max(len(c[0]) for c in cases)
    print(f"{'case':<{w}}  result  failing checks / key numbers")
    print("-" * (w + 90))
    for name, ws, args, xfail, why in cases:
        rc, lines, out = check(ws, args)
        fails = [l[7:] for l in lines if l.startswith("[FAIL]")]
        warns = [l[7:] for l in lines if l.startswith("[WARN]")]
        errored = rc not in (0, 1) or (rc == 1 and not fails)
        if errored:
            res = "ERROR"
        elif xfail == "warn":
            res = "XWARN" if rc == 0 and any(why in w_ for w_ in warns) else "XPASS!"
        elif xfail:
            res = "XFAIL" if fails and any(why in f for f in fails) else "XPASS!"
        else:
            res = "PASS" if rc == 0 else "FAIL"
        nbad += res in ("FAIL", "ERROR", "XPASS!")
        key = []
        for l in lines:
            for pat in (r"stage \[[^\]]*\]|wet stage \[[^\]]*\]", r"max err [0-9.]+%", r"lake C \[[^\]]*\]",
                        r"\d+ gaining, \d+ losing"):
                m = re.search(pat, l)
                if m and not xfail:
                    key.append(m.group(0))
        shown = warns if xfail == "warn" else fails
        print(f"{name:<{w}}  {res:<6}  " + ("; ".join(shown)[:160] if (shown and xfail) else "; ".join(dict.fromkeys(key))))
        if res in ("FAIL", "ERROR", "XPASS!") or a.verbose:
            print(out)
    print(f"\n{len(cases)} cases, {nbad} unexpected results")
    if not a.keep:
        shutil.rmtree(base, ignore_errors=True)
    return 1 if nbad else 0


if __name__ == "__main__":
    sys.exit(main())

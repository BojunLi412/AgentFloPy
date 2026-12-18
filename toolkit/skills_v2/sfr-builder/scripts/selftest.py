"""Self-test of the SFR/SFT template and check_sfr.py. Exit code 1 on any failure.

Builds every template mode with the template's own build(), runs MF6, runs check_sfr.py with
the options that apply, compares the "single" SFR run with its "riv" twin, and runs two
expected-FAIL controls (the check must catch them):
  - Manning n with no TIME_CONVERSION and a low-conductance bed (runs silently, P1)
  - a losing stream in GWT with the SFT package removed (leakage enters at C = 0, P10)

Usage:
  python selftest.py [--exe PATH_TO_MF6] [--keep DIR]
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

import flopy  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
TEMPLATE = HERE.parent / "reference" / "sfr_template.py"
CHECK = HERE / "check_sfr.py"
REPO = HERE.parents[2]


def load_template():
    spec = importlib.util.spec_from_file_location("_sfr_template", TEMPLATE)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def run(sim) -> None:
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise RuntimeError("MF6 failed:\n" + "\n".join(buff[-20:]))


def check(ws: Path, args: list[str]) -> tuple[int, str]:
    p = subprocess.run([sys.executable, str(CHECK), str(ws), *args], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--keep", type=Path, help="keep workspaces in this folder")
    a = ap.parse_args()
    root = a.keep or Path(tempfile.mkdtemp(prefix="sfr_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    T = load_template()
    results: list[tuple[str, bool, str]] = []

    lam = T.RHK * T.RWID / T.RBTH                   # streambed conductance per stream length, m/d
    trans = T.K * (T.TOP - T.BOTM)
    stor = T.SS * (T.TOP - T.BOTM)
    cases = {
        "single": ["--manning"],
        "riv": None,                                  # compared with "single" below
        "network": ["--manning"],
        "depletion": ["--manning", "--depletion", str(T.Q_WELL), str(T.DIST_WELL), str(trans), str(stor), str(lam)],
        "sft": ["--manning", "--gwt", T.GWT, "--mixing"],
    }
    for mode, args in cases.items():
        ws = root / mode
        shutil.rmtree(ws, ignore_errors=True)
        t0 = time.time()
        try:
            run(T.build(ws, a.exe, mode))
        except Exception as e:                        # noqa: BLE001
            results.append((f"{mode}: run", False, str(e)[-300:]))
            continue
        dt = time.time() - t0
        if args is None:
            results.append((f"{mode}: run", True, f"{dt:.1f} s"))
            continue
        rc, out = check(ws, args)
        print(f"--- {mode} ({dt:.1f} s): check_sfr.py {' '.join(args)}\n{out.rstrip()}")
        results.append((f"{mode}: check_sfr", rc == 0, "all PASS" if rc == 0 else "see FAIL lines above"))

    # single (SFR) vs riv (RIV at the SFR stage): same physics -> same heads and leakage
    try:
        ws_s, ws_r = root / "single", root / "riv"
        hs = flopy.utils.HeadFile(str(ws_s / "gwf.hds")).get_data()
        hr = flopy.utils.HeadFile(str(ws_r / "gwf.hds")).get_data()
        ls = -flopy.utils.CellBudgetFile(str(ws_s / "gwf.sfr.cbc")).get_data(text="GWF")[-1]["q"].sum()
        lr = flopy.utils.CellBudgetFile(str(ws_r / "gwf.cbc")).get_data(text="RIV")[-1]["q"].sum()
        dh = float(np.abs(hs - hr).max())
        rel = abs(ls - lr) / abs(ls)
        results.append(("single SFR vs riv twin", dh < 1e-3 and rel < 5e-3,
                        f"leakage SFR {ls:.4f} vs RIV {lr:.4f} m3/d ({rel:.3%}); max |dh| {dh:.2e} m"))
    except Exception as e:                            # noqa: BLE001
        results.append(("single SFR vs riv twin", False, repr(e)))

    # expected-FAIL controls ------------------------------------------------------------------
    # 1. no Manning time conversion + low-conductance bed: MF6 terminates normally (P1)
    ws = root / "ctrl_no_time_conversion"
    shutil.rmtree(ws, ignore_errors=True)
    rhk0 = T.RHK
    T.RHK = 0.001
    sim = T.build(ws, a.exe, "single")
    T.RHK = rhk0
    sfr = sim.get_model(T.GWF).get_package("SFR-1")
    sfr.time_conversion = None
    sfr.length_conversion = None
    run(sim)
    stg = flopy.utils.HeadFile(str(ws / "gwf.sfr.stg"), text="STAGE").get_data().ravel()[0]
    rc, out = check(ws, ["--manning"])
    caught = rc == 1 and "[FAIL] Manning time conversion" in out
    results.append(("control: no TIME_CONVERSION is caught", caught,
                    f"depth {stg - T.RTP_X:.2f} m (correct {T.manning_depth(T.Q_IN):.3f} m), Normal termination"))

    # 2. losing stream + GWT without SFT: stream water enters the aquifer at C = 0 (P10)
    ws = root / "ctrl_no_sft"
    shutil.rmtree(ws, ignore_errors=True)
    h0, c0 = T.H_SFT, T.C_AQ
    T.H_SFT, T.C_AQ = T.H_SIDE, 0.0
    sim = T.build(ws, a.exe, "sft")
    T.H_SFT, T.C_AQ = h0, c0
    sim.get_model(T.GWT).remove_package("SFT-1")
    run(sim)
    cmax = float(flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION").get_data().max())
    rc, out = check(ws, ["--gwt", T.GWT])
    caught = rc == 1 and "[FAIL] stream leakage carries solute" in out
    results.append(("control: GWT without SFT is caught", caught, f"max aquifer C = {cmax:.3g} (with SFT: 0.0149)"))

    print("\n=== selftest summary (workspaces in " + str(root) + ")")
    for name, ok, info in results:
        print(f"[{'PASS' if ok else 'FAIL'}] {name}  {info}")
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    return 0 if all(ok for _, ok, _ in results) else 1


if __name__ == "__main__":
    sys.exit(main())

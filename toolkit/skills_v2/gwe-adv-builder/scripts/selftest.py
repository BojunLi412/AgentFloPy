"""Self-test of the GWE advanced-package template, check_gwe_adv.py and tools_gwe_adv.py. Exit code 1 on any failure.

Builds every template mode with the template's own build(), runs MF6, runs check_gwe_adv.py with the
analytical option of that mode, runs the reader tests, and runs four expected-FAIL controls (the
check must catch them; each one terminates normally in MF6):
  - streambed ktf in W/m/C (P1)
  - SFE without the INFLOW temperature: the 5000 m3/d inflow enters at 0 C (P2)
  - lake with 3 mm/d evaporation: latent heat and no atmospheric input -> below every source T (P6)
  - UZF column without UZE: recharge reaches the water table at 0 C (P4)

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
TEMPLATE = HERE.parent / "reference" / "gwe_adv_template.py"
CHECK = HERE / "check_gwe_adv.py"
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import tools_gwe_adv  # noqa: E402


def load_template():
    spec = importlib.util.spec_from_file_location("_gwe_adv_template", TEMPLATE)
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


def last_T(ws: Path, f: str) -> np.ndarray:
    return flopy.utils.HeadFile(str(ws / f"gwe.{f}.bin"), text="TEMPERATURE").get_alldata()[-1].ravel()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--keep", type=Path, help="keep workspaces in this folder")
    a = ap.parse_args()
    root = a.keep or Path(tempfile.mkdtemp(prefix="gwe_adv_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    T = load_template()
    results: list[tuple[str, bool, str]] = []

    cases = {
        "sfe": ["--mixing"],
        "mve": ["--mixing"],
        "lke": ["--tank", str(T.T_IN_L)],
        "mwe": ["--pumped"],
        "uze": ["--front", str(T.T0_U), str(T.T_INF_U), "--gwt", T.GWT],
    }
    for mode, args in cases.items():
        ws = root / mode
        shutil.rmtree(ws, ignore_errors=True)
        t0 = time.time()
        try:
            run(T.build(ws, a.exe, mode))
        except Exception as e:                                    # noqa: BLE001
            results.append((f"{mode}: run", False, str(e)[-300:]))
            continue
        rc, out = check(ws, args)
        print(f"--- {mode} ({time.time() - t0:.1f} s): check_gwe_adv.py {' '.join(args)}\n{out.rstrip()}")
        results.append((f"{mode}: check_gwe_adv", rc == 0 and "[FAIL]" not in out,
                        "all PASS" if rc == 0 else "see FAIL lines above"))

    # reader tests (tools_gwe_adv.py) ------------------------------------------------------------------
    for name, ok, info in tools_gwe_adv.run_tests(root):
        results.append((name, ok, info))

    # expected-FAIL controls ------------------------------------------------------------------------------
    ref_sfe = last_T(root / "sfe", "sfe") if (root / "sfe" / "gwe.sfe.bin").exists() else np.full(5, np.nan)
    controls = [
        ("ctrl_ktf_watts", "sfe", dict(ktf_bed=1.5), ["--mixing"], "[FAIL] SFE-1 (SFE on SFR-1): ktf in J/d/m/C",
         lambda ws: f"outlet {last_T(ws, 'sfe')[-1]:.3f} C vs {ref_sfe[-1]:.3f} (rise -"
                    f"{1 - (last_T(ws, 'sfe')[-1] - T.T_IN_S) / (ref_sfe[-1] - T.T_IN_S):.0%})"),
        ("ctrl_no_inflow_temp", "sfe", dict(inflow_temp=False), ["--mixing"], "every inflow has a temperature",
         lambda ws: f"outlet {last_T(ws, 'sfe')[-1]:.3f} C vs {ref_sfe[-1]:.3f}"),
        ("ctrl_lake_evaporation", "lke", dict(evap=0.003), [], "[FAIL] temperatures within",
         lambda ws: f"lake {last_T(ws, 'lke')[0]:.3f} C at 180 d (no evaporation 22.95; sources 10..25 C)"),
        ("ctrl_uzf_without_uze", "uze", dict(feature=False), [], "[FAIL] UZF-1 has its GWE package",
         lambda ws: "water-table-cell T {:.3f} C (with UZE {:.3f})".format(
             flopy.utils.HeadFile(str(ws / "gwe.ucn"), text="TEMPERATURE").get_data().ravel()[8],
             flopy.utils.HeadFile(str(root / "uze" / "gwe.ucn"), text="TEMPERATURE").get_data().ravel()[8])),
    ]
    for name, mode, kw, args, expect, info in controls:
        ws = root / name
        shutil.rmtree(ws, ignore_errors=True)
        try:
            run(T.build(ws, a.exe, mode, **kw))
            rc, out = check(ws, args)
            caught = rc == 1 and expect in out
            msg = info(ws)
        except Exception as e:                                    # noqa: BLE001
            caught, msg, out = False, repr(e)[-300:], ""
        print(f"--- {name}: expected FAIL '{expect}'\n" + "\n".join(l for l in out.splitlines() if "[FAIL]" in l))
        results.append((f"control {name} is caught", caught, msg + ", Normal termination"))

    print("\n=== selftest summary (workspaces in " + str(root) + ")")
    for name, ok, info in results:
        print(f"[{'PASS' if ok else 'FAIL'}] {name}  {info}")
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    return 0 if all(ok for _, ok, _ in results) else 1


if __name__ == "__main__":
    sys.exit(main())

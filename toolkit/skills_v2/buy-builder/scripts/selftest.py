"""Self-test of the buy-builder skill: build every template mode, run MF6, run check_buy.py on it.

Every analytical parameter passed to the checker (Q, K, B, coast position, Ra, reference values) is read from
the imported template module. Three negative controls (broken copies of the Henry model) must make the checker
FAIL (exit 1): no SSM entry for the sea GHB, freshwater-equivalent sea heads, solution-group MXITER = 2.

Usage:  python selftest.py --exe PATH_TO_MF6 [--keep DIR]
Exit code 1 if any run fails, any check FAILs, or a negative control passes.  Runtime ~1.5 min on one core.
"""

from __future__ import annotations

import argparse
import os
import importlib.util
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
TEMPLATE = HERE.parent / "reference" / "buy_template.py"
CHECK = HERE / "check_buy.py"

# Published Henry toe (0.5 isochlor on the base, x from the fresh side) for a = 0.2637, b = 0.1:
# 1.371 / 1.393 / 1.373 / 1.380 (Table 2 of Fernandez-Gutierrez et al. 2022, Front. Appl. Math. Stat.,
# doi 10.3389/fams.2022.976958, collecting Simpson & Clement 2004 and others) -> mean 1.38.
HENRY_REF = 1.38
SH_RA100 = 2.651          # Kimura, Schubert & Straus (1986), Ra = 100, wavenumber pi


def load_template():
    spec = importlib.util.spec_from_file_location("_buy_template", TEMPLATE)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def run_mf6(sim) -> bool:
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        print("\n".join(buff[-15:]))
    return bool(ok)


def check(ws: Path, args: list[str]) -> tuple[int, str]:
    r = subprocess.run([sys.executable, str(CHECK), str(ws), *args], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--keep", type=Path, help="keep workspaces here (default: a temp dir, deleted)")
    a = ap.parse_args()
    a.exe = os.path.abspath(a.exe)            # models run with cwd=ws, so a relative path would break
    root = a.keep or Path(tempfile.mkdtemp(prefix="buy_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    m = load_template()
    W = m.WEDGE
    cases = [
        ("henry", dict(mode="henry"), ["--cmin", "0", "--cmax", str(m.C_SEA), "--henry", str(HENRY_REF)], 0),
        ("wedge", dict(mode="wedge"), ["--cmin", "0", "--cmax", str(m.C_SEA), "--wedge", str(W["q_in"]), str(W["k"]),
                                       str(W["B"]), str(W["L_sea"])], 0),
        ("convect_ra100", dict(mode="convect"), ["--cmin", "0", "--cmax", str(m.C_SEA), "--sherwood", str(SH_RA100)], 0),
        ("convect_ra30", dict(mode="convect", ra=30.0), ["--cmin", "0", "--cmax", str(m.C_SEA),
                                                        "--sherwood", "1", "--sh-tol", "0.01"], 0),
        ("vsc", dict(mode="vsc"), ["--gwe", "heat", "--cmin", str(m.VSC["t_amb"]), "--cmax", str(m.VSC["t_in"]),
                                   "--vsc"], 0),
        ("vsc_off", dict(mode="vsc", use_vsc=False), None, 0),
        # negative controls: the checker must FAIL
        ("NEG_henry_no_sea_ssm", dict(mode="henry", neg="nossm"), ["--cmax", str(m.C_SEA), "--henry", str(HENRY_REF)], 1),
        ("NEG_henry_fw_equiv_heads", dict(mode="henry", neg="fweq"), ["--cmax", str(m.C_SEA), "--henry", str(HENRY_REF)], 1),
        ("NEG_henry_mxiter2", dict(mode="henry", neg="mxiter"), ["--cmax", str(m.C_SEA), "--henry", str(HENRY_REF)], 1),
    ]
    bad = 0
    flows = {}
    for name, kw, args, expect in cases:
        ws = root / name
        t0 = time.time()
        neg = kw.pop("neg", None)
        sim = m.build(ws, a.exe, **kw)
        if neg == "nossm":
            gwt = sim.get_model(m.GWT)
            gwt.remove_package("ssm")
            import flopy
            flopy.mf6.ModflowGwtssm(gwt, sources=[("WEL-1", "AUX", "CONCENTRATION")])
        if neg == "fweq":
            gwf = sim.get_model(m.GWF)
            spd = gwf.ghb.stress_period_data.get_data()[0]
            H = m.HENRY["H"]
            dz = H / m.HENRY["nlay"]
            zc = np.array([H - dz * (c[0] + 0.5) for c in spd["cellid"]])
            delta = m.HENRY["drhodc"] * m.C_SEA / m.DENSEREF
            spd["bhead"] = H + delta * (H - zc)          # SEAWAT-style freshwater-equivalent head
            gwf.ghb.stress_period_data.set_data({0: spd})
        if neg == "mxiter":
            # flopy 3.11 cannot set sim.name_file.mxiter (MFDataException); write it into mfsim.nam
            sim.write_simulation(silent=True)
            nam = (ws / "mfsim.nam").read_text()
            (ws / "mfsim.nam").write_text(re.sub(r"(?i)(BEGIN\s+solutiongroup\s+1)", r"\1\n  MXITER 2", nam))
            ok = subprocess.run([a.exe], cwd=ws, capture_output=True).returncode == 0
        else:
            ok = run_mf6(sim)
        dt = time.time() - t0
        if not ok:
            print(f"[FAIL] {name}: MF6 run failed ({dt:.0f} s)")
            bad += 1
            continue
        if kw.get("mode") == "vsc":
            import flopy
            cbc = flopy.utils.CellBudgetFile(str(ws / f"{m.GWF}.cbc"))
            q = [float(d["q"][d["q"] > 0].sum()) for d in cbc.get_data(text="CHD")]
            flows[name] = (q[0], q[-1])
        if args is None:
            print(f"[PASS] {name}: ran ({dt:.0f} s)")
            continue
        rc, out = check(ws, args)
        good = rc == expect
        bad += not good
        tag = "PASS" if good else "FAIL"
        what = "checker FAILed as it must" if expect else "all checks pass"
        print(f"[{tag}] {name}: {what if good else f'checker exit {rc}, expected {expect}'} ({dt:.0f} s)")
        for line in out.splitlines():
            if expect == 0 or "[FAIL]" in line:
                print("       " + line)
    if "vsc" in flows and "vsc_off" in flows:
        (q0, q1), (r0, r1) = flows["vsc"], flows["vsc_off"]
        eff = q1 / r1
        ok = eff > 1.5 and q0 / r0 < 0.9
        bad += not ok
        print(f"[{'PASS' if ok else 'FAIL'}] VSC effect size: Q_vsc/Q_novsc = {q0 / r0:.3f} at t=1 d (cold aquifer), "
              f"{eff:.3f} at the end (hot column); expected ~0.77 and ~1.84 (Voss mu(20)/mu(10), mu(20)/mu(50))")
    print(f"\nselftest: {'PASS' if bad == 0 else f'{bad} FAILURE(S)'}   workspaces: {root if a.keep else 'deleted'}")
    if not a.keep:
        import shutil
        shutil.rmtree(root, ignore_errors=True)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())

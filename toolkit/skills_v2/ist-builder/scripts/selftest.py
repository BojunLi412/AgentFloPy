"""Self-test of the IST/SRC skill: run every template mode, check_ist.py on it, the readers, and negative controls.

For each case this runs reference/ist_template.py in a fresh workspace (as a user would), runs
scripts/check_ist.py with the options that fit the mode, and compares headline numbers with the
verified values (tolerance 0.5 %; quoted in details.md). Negative controls reproduce a pitfall with
--variant and must FAIL the check (exit code 1). Then the readers of tools_ist.py are compared with
independent numbers (budget, rate x time, raw binary files, mf6_read).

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

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
TEMPLATE = HERE.parent / "reference" / "ist_template.py"
CHECK = HERE / "check_ist.py"
REPO = HERE.parents[2]

MIM = ["--mim", "10", "1"]
PULSE = ["--thm", "0.2", "--thim", "0.1", "--zeta", "0.005", *MIM, "--pulse", "10"]
SORB = ["--rhob", "1600", "--decay-im", "0.02", "0.01", *MIM]
BACK = ["--cim0", "1", "--mim", "10", "0"]
POINT = ["--mdot", "1000", "--point", "30.5", "15.25", "40.5", "15.25", "30.5", "17.25"]

# name, template args, sub-workspaces to check, check args, check expected to pass?, headline numbers
CASES = [
    ("pulse", ["--mode", "pulse"], [""], PULSE, True, {"peak": 0.6036, "tpeak": 25.50, "Cend": 1.498e-4}),
    ("sorbdecay", ["--mode", "sorbdecay"], [""], SORB, True, {"Cend": 0.6534}),
    ("backdiff", ["--mode", "backdiff"], [""], BACK, True, {"Cend": 2.890e-4}),
    ("kinetic", ["--mode", "kinetic"], [""], ["--thm", "0.25", "--thim", "0.16", "--zeta", "0.008", *MIM], True,
     {"Cend": 0.9932}),
    ("src", ["--mode", "src"], [""], POINT, True, {"C10": 279.2750, "C20": 195.1354, "SRC": 100000.0}),
    ("src highest_saturated", ["--mode", "src", "--variant", "highest_saturated"], [""], POINT[:5], True,
     {"C10": 279.2750, "SRC": 100000.0}),
    ("compare", ["--mode", "compare"], ["src", "cnc", "ssm"], [], True,
     {"src in": 100.0, "cnc in": 101.9, "ssm in": 100.0, "ssm C": 9.091}),
    ("compare noflow", ["--mode", "compare", "--variant", "noflow"], ["src", "cnc", "ssm"], [], True,
     {"src in": 100.0, "ssm in": 100.0}),
    # negative controls: the check must FAIL
    ("xfail: bulk porosities typed into MST/IST (P1)", ["--mode", "pulse", "--variant", "bulk_porosity"], [""],
     PULSE, False, {"tpeak": 18.50}),
    ("xfail: zetaim 1/s not converted (P3)", ["--mode", "pulse", "--variant", "zeta_seconds"], [""], PULSE, False,
     {"peak": 0.8866}),
    ("xfail: alpha/theta_im typed as zetaim (P3)", ["--mode", "pulse", "--variant", "zeta_k"], [""], PULSE, False,
     {"tpeak": 32.90}),
    ("xfail: IST decay set to 0 (P4)", ["--mode", "sorbdecay", "--variant", "ist_decay0"], [""], SORB, False,
     {"Cend": 0.7728}),
    ("xfail: bulk density pre-split (P5)", ["--mode", "sorbdecay", "--variant", "rho_split"], [""], SORB, False,
     {"Cend": 0.6780}),
    ("xfail: immobile cim not set (P6)", ["--mode", "backdiff", "--variant", "no_cim"], [""], BACK, False,
     {"Cend": 7.338e-5}),
    ("xfail: 1 kg/d typed as 1 (P9)", ["--mode", "src", "--variant", "kg"], [""], ["--mdot", "1000"], False,
     {"C10": 0.2793}),
    ("xfail: SRC in a dry cell, default options (P14)", ["--mode", "src", "--variant", "dry_src"], [""], [], False,
     {"SRC": 0.0}),
]


def headline(out: str) -> dict[str, float]:
    line = next((l for l in out.splitlines() if l.startswith("mode=")), "")
    vals = {}
    pats = {"peak": r"peak=([-0-9.eE]+)", "tpeak": r"at t=([-0-9.eE]+)", "Cend": r"C\(t_end\)=([-0-9.eE+]+)",
            "C10": r"C\(\+10 m\)=([-0-9.eE]+)", "C20": r"C\(\+20 m\)=([-0-9.eE]+)", "SRC": r"SRC mass in=([-0-9.eE+]+)",
            "src in": r"src: mass in=([-0-9.eE+]+)", "cnc in": r"cnc: mass in=([-0-9.eE+]+)",
            "ssm in": r"ssm: mass in=([-0-9.eE+]+)", "ssm C": r"ssm: mass in=\S+ g C\(x\+10m\)=([-0-9.eE+]+)"}
    for k, pat in pats.items():
        m = re.search(pat, line)
        if m:
            vals[k] = float(m.group(1))
    return vals


def reader_tests(root: Path, built: dict, report) -> None:
    """tools_ist readers vs independent numbers."""
    import flopy
    import numpy as np
    sys.path.insert(0, str(HERE.parent))
    import tools_ist as T
    R = T.R
    ws = built.get(("--mode", "pulse"))
    if ws:
        raw = flopy.utils.HeadFile(str(ws / "trans.cim"), text="CIM").get_alldata()
        ci = T.immobile_concentration(ws)
        report(np.allclose(ci, raw[-1]), "immobile_concentration(ws) = raw CIM record (last time)")
        t, cs = T.immobile_series_at(ws, x=10.05, y=0.5)
        report(np.allclose(cs, raw[:, 0, 0, 100]), "immobile_series_at(10.05, 0.5) = CIM column 100 at every time")
        v = R.value_at(str(ws / "trans.cim"), str(ws / "flow.dis.grb"), 10.05, 0.5, text="CIM", time=50.0)
        tt = flopy.utils.HeadFile(str(ws / "trans.cim"), text="CIM").get_times()
        i = int(np.argmin(np.abs(np.array(tt) - 50.0)))
        report(abs(v - raw[i, 0, 0, 100]) < 1e-12, "mf6_read.value_at(..., text='CIM') reads the immobile file",
               f"{v:.6g}")
        inv = T.mass_inventory(ws, time=10.0)
        wel = R.budget_term(str(ws / "trans.lst"), "WEL", 0, 10.0, package="SSM_WEL-1")
        report(abs(inv["total"] - wel) <= 1e-3 * wel, "mass_inventory(t = 10 d) = WEL mass in (nothing has left yet)",
               f"{inv['total']:.6g} vs {wel:.6g}; immobile share {inv['immobile_share']:.3f}")
    ws = built.get(("--mode", "sorbdecay"))
    if ws:
        import pandas as pd
        dec = T.ist_budget(ws, "DECAY-AQUEOUS") + T.ist_budget(ws, "DECAY-SORBED")
        df = pd.read_csv(ws / "trans.ist.csv")
        dt = np.diff(np.r_[0.0, df["time"].to_numpy()])
        csv = float(np.sum(dt * (df["DECAY-AQUEOUS_IN"] - df["DECAY-AQUEOUS_OUT"] + df["DECAY-SORBED_IN"]
                                 - df["DECAY-SORBED_OUT"])))
        report(dec < 0 and abs(dec - csv) <= 1e-3 * abs(csv), "ist_budget(DECAY-*) (.lst) = IST budget csv integral",
               f"{dec:.6g} vs {csv:.6g} g")
        inv = T.mass_inventory(ws)
        report(inv["mobile_sorbed"] > 0 and inv["immobile_sorbed"] > 0, "mass_inventory has sorbed mass in both domains",
               f"mobile sorbed {inv['mobile_sorbed']:.4g}, immobile sorbed {inv['immobile_sorbed']:.4g}")
    ws = built.get(("--mode", "src"))
    if ws:
        exp = T.src_expected_mass(ws)["SRC-1"]
        got = R.budget_term(str(ws / "trans.lst"), "SRC", 0, 100.0, package="SRC-1")
        report(abs(exp - 1e5) < 1e-6 and abs(got - exp) <= 1e-4 * exp,
               "src_expected_mass = rate x time = mf6_read.budget_term(lst, 'SRC')", f"{exp:.6g} / {got:.6g} g")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--root", default=None)
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    root = Path(a.root) if a.root else Path(tempfile.mkdtemp(prefix="ist_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    py = sys.executable
    ok_all = True

    def report(good, name, info=""):
        nonlocal ok_all
        ok_all &= bool(good)
        print(f"[{'PASS' if good else 'FAIL'}] {name} {info}")

    built: dict[tuple, Path] = {}
    for name, targs, subs, cargs, expect_pass, nums in CASES:
        key = tuple(targs)
        ws = root / ("ws_" + "_".join(t.strip("-") for t in targs))
        if ws.exists():
            shutil.rmtree(ws)
        r = subprocess.run([py, str(TEMPLATE), *targs, "--ws", str(ws), "--exe", a.exe],
                           capture_output=True, text=True, env=env)
        if r.returncode != 0:
            report(False, f"{name}: template run failed", f"\n{r.stdout[-1500:]}{r.stderr[-1500:]}")
            continue
        built[key] = ws
        print(f"--- {name}: {r.stdout.strip().splitlines()[-1]}")
        got = headline(r.stdout)
        for lab, want in nums.items():
            v = got.get(lab)
            good = v is not None and abs(v - want) <= 0.005 * abs(want) + 1e-12
            report(good, f"{name}: {lab} = {v}", f"(expected {want}, verified run)")
        rcs = []
        for sub in subs:
            r = subprocess.run([py, str(CHECK), str(ws / sub), *cargs], capture_output=True, text=True, env=env)
            for l in r.stdout.splitlines():
                if l.startswith("[") and (not l.startswith("[PASS]") or not expect_pass):
                    print("    " + (f"{sub}: " if sub else "") + l)
            rcs.append(r.returncode)
        passed = all(rc == 0 for rc in rcs)
        good = passed == expect_pass and all(rc in (0, 1) for rc in rcs)
        report(good, f"{name}: check_ist.py {' '.join(cargs)} -> rc={rcs}",
               f"(expected {'0' if expect_pass else '1 (negative control)'})")
    reader_tests(root, built, report)
    if not a.keep and not a.root:
        shutil.rmtree(root, ignore_errors=True)
    print("SELFTEST " + ("PASSED" if ok_all else "FAILED"))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())

"""Self-test of the mvr-builder skill: every template mode must PASS check_mvr.py and its exact mover
balance, and each negative control (a SKILL.md pitfall planted in a template mode) must FAIL the check.

Usage:
  python selftest.py [--exe PATH_TO_MF6] [--keep DIR] [-v]
Default exe: <repo>/.bin/mf6. Workspaces go to a temp dir that is deleted, unless --keep.
Exit code 1 if a mode fails its check or its balance, a negative control passes, or a run errors.
"""

from __future__ import annotations

import argparse
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True

import flopy  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
SKILL = HERE.parent
REPO = SKILL.parents[1]
CHECK = HERE / "check_mvr.py"
sys.path.insert(0, str(SKILL))
from tools_mvr import mvr_rates, mvr_total  # noqa: E402


def template():
    spec = importlib.util.spec_from_file_location("_mvr_tmpl", SKILL / "reference" / "mvr_template.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def run_sim(sim) -> None:
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise RuntimeError("MF6 failed:\n" + "\n".join(buff[-20:]))


def check(ws: Path, args: list[str]) -> tuple[int, list[str], str]:
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1")
    p = subprocess.run([sys.executable, str(CHECK), str(ws), *args], capture_output=True, text=True, env=env)
    lines = [l for l in p.stdout.splitlines() if l.startswith("[")]
    return p.returncode, lines, p.stdout + p.stderr


def cbc_sum(path, text, step):
    cb = flopy.utils.CellBudgetFile(str(path), precision="double")
    return float(np.sum(cb.get_data(text=text)[step]["q"]))


def balances(T, mode, ws):
    """[(label, got, expected)] exact mover balances of a template mode (rates at the last step of
    each period: index 4 = period 1, -1 = period 2; times 10 and 20 d)."""
    out = []
    if mode == "well":
        for t, f in ((10.0, T.F_WEL[0]), (20.0, T.F_WEL[1])):
            out.append((f"t={t:g}: WEL -> SFR = FACTOR x 1000", mvr_total(ws, provider="WEL-1", time=t), -T.Q_WEL * f))
        out.append(("MAW -> SFR (FACTOR 1)", mvr_total(ws, provider="MAW-1"), -T.Q_MAW))
        out.append(("GWF 'WEL' holds only the remainder (P7)", cbc_sum(ws / "gwf.cbc", "WEL", -1), T.Q_WEL * (1 - T.F_WEL[1])))
        out.append(("MAW RATE is 0, RATE-TO-MVR -500 (P7)", cbc_sum(ws / "gwf.maw.bud", "RATE", -1), 0.0))
    elif mode == "uzf":
        a = T.DELR * T.DELC
        r = mvr_rates(ws, provider="UZF-1")
        out.append(("each UZF -> SFR = (finf - vks) * A", max(abs(v - (T.FINF - T.VKS) * a) for v in r.values()), 0.0))
        out.append(("UZF rejected total (10 cells)", sum(r.values()), (T.FINF - T.VKS) * a * len(T.UZF_REJ_CELLS)))
        r = mvr_rates(ws, provider="WEL-1")
        out.append(("WEL -> each irrigated UZF cell = FACTOR 0.4 x 200", max(r.values()), -T.Q_IRR * T.F_IRR))
        out.append(("SFR reach 19 -> irrigated UZF cell 1, UPTO 15", mvr_total(ws, provider="SFR-1"), T.UPTO_DIV))
        out.append(("irrigated cells reject nothing (80 + 15 < vks*A = 100)",
                    -sum(cbc_sum(ws / "gwf.uzf.bud", "REJ-INF", k) for k in (4, -1)), 0.0))
    elif mode == "drn":
        cb = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
        for step, qs in ((4, T.QS_DRN[0]), (-1, T.QS_DRN[1])):
            qa = -(cb.get_data(text="DRN")[step]["q"] + cb.get_data(text="DRN-TO-MVR")[step]["q"])   # per drain
            t = 10.0 if step == 4 else 20.0
            r = mvr_rates(ws, provider="DRN-1", time=t)
            out.append((f"t={t:g}: EXCESS {qs:g}: moved = Qa - Qs if Qa > Qs (Qa {qa[0]:.4f})",
                        r[("DRN-1", 1, "SFR-1", 3)], max(qa[0] - qs, 0.0)))
            out.append((f"t={t:g}: THRESHOLD {qs:g}: moved = Qs if Qa >= Qs (Qa {qa[1]:.4f})",
                        r[("DRN-1", 2, "SFR-1", 6)], qs if qa[1] >= qs else 0.0))
    elif mode in ("lak", "mvt", "mve"):
        cb = flopy.utils.CellBudgetFile(str(ws / "gwf.lak.bud"), precision="double")
        for step, t, cap in ((4, 10.0, T.UPTO_LAK[0]), (-1, 20.0, T.UPTO_LAK[1])):
            qa = -(float(cb.get_data(text="EXT-OUTFLOW")[step]["q"].sum()) + float(cb.get_data(text="TO-MVR")[step]["q"].sum()))
            out.append((f"t={t:g}: LAK outlet UPTO {cap:g}: moved = min(Qa {qa:.2f}, Qs)",
                        mvr_total(ws, provider="LAK-1", time=t), min(qa, cap)))
        sb = flopy.utils.CellBudgetFile(str(ws / "gwf.sfr.bud"), precision="double")
        nt = len(T.TRIB_CELLS)
        out.append(("tributary outflow -> lake (FACTOR 1): all of reach 4's outflow",
                    mvr_total(ws, provider="SFR-1"), -float(sb.get_data(text="TO-MVR")[-1]["q"][nt - 1])))
        out.append(("tributary reach 4 EXT-OUTFLOW / its outflow (~0: all moved; SFR leaves ~1e-9)",
                    float(sb.get_data(text="EXT-OUTFLOW")[-1]["q"][nt - 1]) / mvr_total(ws, provider="SFR-1"), 0.0))
        if mode == "mvt":
            q = mvr_total(ws, provider="WEL-1")
            c = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION").get_data()[0][T.WEL_MVT_CELL]
            out.append(("MVT: WEL mass = Q x C of its aquifer cell (P9)", mvr_total(ws, provider="WEL-1", kind="mass"), q * c))
            q = mvr_total(ws, provider="LAK-1")
            c = flopy.utils.HeadFile(str(ws / "gwt.lkt.bin"), text="CONCENTRATION").get_data().ravel()[0]
            out.append(("MVT: lake-outlet mass = Q x C_lake", mvr_total(ws, provider="LAK-1", kind="mass"), q * c))
        if mode == "mve":
            q = mvr_total(ws, provider="LAK-1")
            tl = flopy.utils.HeadFile(str(ws / "gwe.lke.bin"), text="TEMPERATURE").get_data().ravel()[0]
            out.append(("MVE: lake-outlet energy = Q x rho_w c_w T_lake", mvr_total(ws, provider="LAK-1", kind="energy"),
                        q * T.RHO_W * T.C_W * tl))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--keep", type=Path)
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args()
    exe = str(Path(a.exe).resolve())
    base = a.keep.resolve() if a.keep else Path(tempfile.mkdtemp(prefix="mvr_selftest_"))
    base.mkdir(parents=True, exist_ok=True)
    T = template()
    ver = subprocess.run([exe, "--version"], capture_output=True, text=True).stdout.strip()
    print(f"python {sys.version.split()[0]}  flopy {flopy.__version__}  {ver}\nworkspaces: {base}\n")

    cases = []   # (name, ws, check args, expect_fail, substring of the FAIL line)
    targs = {"mvt": ["--gwt", T.GWT], "mve": ["--gwe", T.GWE]}
    nbad = 0
    print("exact mover balances (got vs expected):")
    for mode in ("well", "uzf", "drn", "lak", "mvt", "mve"):
        ws = base / mode
        run_sim(T.build(ws, exe, mode))
        cases.append((f"mode {mode}", ws, targs.get(mode, []), False, ""))
        for label, got, exp in balances(T, mode, ws):
            good = abs(got - exp) <= 1e-6 * max(1.0, abs(exp))
            nbad += not good
            print(f"  [{'PASS' if good else 'FAIL'}] {mode}: {label}: {got:.6g} vs {exp:.6g}")
    print()

    def remvr(sim, pkgs, pdd):
        g = sim.get_model(T.GWF)
        g.remove_package("MVR-1")
        T.mvr_package(g, pkgs, pdd)
        return sim

    # ---- negative controls: must FAIL
    # P1: a RATE (600 m3/d) given as FACTOR -> MF6 silently moves all 1000 m3/d
    ws = base / "xfail_factor_rate"
    run_sim(remvr(T.build(ws, exe, "well"), ["WEL-1", "MAW-1", "SFR-1"],
                  {0: [("WEL-1", 0, "SFR-1", 0, "FACTOR", 600.0)]}))
    cases.append(("xfail FACTOR 600 (a rate)", ws, [], True, "FACTOR values are fractions"))
    # P5: period 2 inserts a well FIRST in the WEL list; the reused mover now moves the new well
    ws = base / "xfail_wel_row"
    sim = T.build(ws, exe, "well")
    g = sim.get_model(T.GWF)
    g.remove_package("WEL-1")
    flopy.mf6.ModflowGwfwel(g, pname="WEL-1", mover=True, save_flows=True, maxbound=2,
                            stress_period_data={0: [[(0, 2, 10), T.Q_WEL]], 1: [[(0, 9, 3), -200.0], [(0, 2, 10), T.Q_WEL]]})
    run_sim(remvr(sim, ["WEL-1", "MAW-1", "SFR-1"], {0: [("WEL-1", 0, "SFR-1", 0, "FACTOR", 0.6)]}))
    cases.append(("xfail WEL list reordered, mover reused", ws, [], True, "same WEL/DRN/RIV/GHB row"))
    # P9: MVT without LKT: the solute the tributary sends into the lake vanishes
    ws = base / "xfail_mvt_no_lkt"
    sim = T.build(ws, exe, "mvt")
    sim.get_model(T.GWT).remove_package("LKT-1")
    run_sim(sim)
    cases.append(("xfail MVT without LKT", ws, ["--gwt", T.GWT], True, "SFT/LKT/MWT/UZT"))
    # P9 for heat: MVE without SFE on the receiving stream
    ws = base / "xfail_mve_no_sfe"
    sim = T.build(ws, exe, "mve")
    sim.get_model(T.GWE).remove_package("SFE-1")
    try:
        run_sim(sim)
        cases.append(("xfail MVE without SFE", ws, ["--gwe", T.GWE], True, "SFE/LKE/MWE/UZE"))
    except RuntimeError as e:
        print("  (MVE without SFE stops MF6: loud, not a negative control)\n   " + str(e).splitlines()[-1])

    w = max(len(c[0]) for c in cases)
    print(f"{'case':<{w}}  result  failing checks")
    print("-" * (w + 100))
    for name, ws, args, xfail, why in cases:
        rc, lines, out = check(ws, args)
        fails = [l[7:] for l in lines if l.startswith("[FAIL]")]
        errored = rc not in (0, 1) or (rc == 1 and not fails)
        if errored:
            res = "ERROR"
        elif xfail:
            res = "XFAIL" if fails and any(why in f for f in fails) else "XPASS!"
        else:
            res = "PASS" if rc == 0 else "FAIL"
        nbad += res in ("FAIL", "ERROR", "XPASS!")
        warns = sum(l.startswith("[WARN]") for l in lines)
        print(f"{name:<{w}}  {res:<6}  " + ("; ".join(fails)[:150] if fails else f"{len(lines)} checks, {warns} WARN"))
        if res in ("FAIL", "ERROR", "XPASS!") or a.verbose:
            print(out)
    print(f"\n{len(cases)} cases, {nbad} unexpected results")
    if not a.keep:
        shutil.rmtree(base, ignore_errors=True)
    return 1 if nbad else 0


if __name__ == "__main__":
    sys.exit(main())

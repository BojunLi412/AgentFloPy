"""Self-test of the props-builder skill: every template mode must match its twin(s) and PASS
check_props.py; the OBS mode must match the mf6_read readers; each negative control (a SKILL.md pitfall
planted in a template mode) must FAIL the check; the demo (P2) must show its head error.

Usage:
  python selftest.py [--exe PATH_TO_MF6] [--keep DIR] [-v]
Default exe: <repo>/.bin/mf6. Workspaces go to a temp dir that is deleted, unless --keep.
Exit code 1 if a mode differs from its twin or fails its check, a negative control passes, or a run errors.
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
CHECK = HERE / "check_props.py"
sys.path.insert(0, str(REPO / "skills_v2" / "tools"))
from mf6_read import budget_term, read_obs, value_at  # noqa: E402

TWIN_TOL = 1e-8          # m (heads) and m3/d (budgets): twins are the same model written another way


def template():
    spec = importlib.util.spec_from_file_location("_props_tmpl", SKILL / "reference" / "props_template.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def check(ws: Path, args: list[str]) -> tuple[int, list[str], str]:
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1")
    p = subprocess.run([sys.executable, str(CHECK), str(ws), *args], capture_output=True, text=True, env=env)
    lines = [l for l in p.stdout.splitlines() if l.startswith("[")]
    return p.returncode, lines, p.stdout + p.stderr


def obs_vs_readers(T, ws: Path) -> list[tuple[str, float, float]]:
    """(label, got, expected) for the obs mode, using the shared mf6_read readers."""
    grb, hds, cbc = ws / "gwf.dis.grb", ws / "gwf.hds", ws / "gwf.cbc"
    n, d = T.OB_N, T.OB_D
    l, r, c = T.OB_WELL
    x, y = (c + 0.5) * d, (n - r - 0.5) * d                    # cell centre, y from the south edge
    o = read_obs(ws / "gwf.obs.csv")
    out = [("head obs = value_at(cell centre), last time", o["H_WELL"][-1], value_at(str(hds), str(grb), x, y)),
           ("head obs is the CELL head: value_at 5 m east differs by", o["H_WELL"][-1] - value_at(str(hds), str(grb), x + 5, y),
            None)]
    strt = 20.0 - 0.8 * ((c + 0.5) * d - d / 2) / ((n - 1) * d)
    out.append(("drawdown obs = strt - h (not relative to period-1 heads)", o["DD_WELL"][-1],
                strt - value_at(str(hds), str(grb), x, y)))
    h1 = flopy.utils.HeadFile(str(hds)).get_data(kstpkper=(0, 0))[l, r, c]
    out.append(("drawdown obs at the end of the steady period = strt - h_ss (not 0)", o["DD_WELL"][0], strt - h1))
    out.append(("flow-ja-face(5,6) = -flow-ja-face(6,5)", o["Q_5_6"][-1], -o["Q_6_5"][-1]))
    out.append(("flow-ja-face(5,6) < 0: west->east flow leaves cell 5 (+ = INTO ID)", float(o["Q_5_6"][-1] < 0), 1.0))
    node = l * n * n + r * n + c + 1
    w = read_obs(ws / "wel.obs.csv")
    out.append(("wel obs = budget_term(cbc, 'WEL', node) (< 0 = pumping)", w["Q_WELL"][-1],
                budget_term(str(cbc), "WEL", package="WEL-1", node=node)))
    rc = T.OB_RIV[0]
    rv = read_obs(ws / "riv.obs.csv")
    out.append(("riv obs = budget_term(cbc, 'RIV', node) (+ = into the aquifer)", rv["Q_RIV"][-1],
                budget_term(str(cbc), "RIV", package="RIV-1", node=rc[0] * n * n + rc[1] * n + rc[2] + 1)))
    ch = read_obs(ws / "chd.obs.csv")
    out.append(("chd obs = budget_term(cbc, 'CHD', node)", ch["CHD_W5"][-1],
                budget_term(str(cbc), "CHD", package="CHD-1", node=5 * n + 1)))
    out.append(("OBS rows every time step (independent of OC)", float(len(o["time"])),
                float(len(flopy.utils.HeadFile(str(hds)).get_times()))))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--keep", type=Path)
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args()
    exe = str(Path(a.exe).resolve())
    base = a.keep.resolve() if a.keep else Path(tempfile.mkdtemp(prefix="props_selftest_"))
    base.mkdir(parents=True, exist_ok=True)
    T = template()
    ver = subprocess.run([exe, "--version"], capture_output=True, text=True).stdout.strip()
    print(f"python {sys.version.split()[0]}  flopy {flopy.__version__}  {ver}\nworkspaces: {base}\n")
    nbad = 0
    cases = []   # (name, ws, check args, expect_fail, substring of the FAIL line)

    print("template modes vs their twins (max |difference|):")
    for mode in T.BUILD:
        ws = base / mode
        if ws.exists():
            shutil.rmtree(ws)
        wss = T.build_all(ws, exe, mode)
        cases.append((f"mode {mode}", ws, [], False, ""))
        for label, dv in T.compare(mode, wss):
            good = dv <= TWIN_TOL
            nbad += not good
            print(f"  [{'PASS' if good else 'FAIL'}] {mode}: {label}: {dv:.3e}")
        for t in T.TWINS[mode]:
            cases.append((f"mode {mode} {t}", wss[t], [], False, ""))
    print("\nobs mode vs the mf6_read readers (got vs expected):")
    for label, got, exp in obs_vs_readers(T, base / "obs"):
        if exp is None:
            print(f"  [INFO] {label} {got:.4f} m")
            continue
        good = abs(got - exp) <= 1e-9 * max(1.0, abs(exp))
        nbad += not good
        print(f"  [{'PASS' if good else 'FAIL'}] {label}: {got:.10g} vs {exp:.10g}")

    # ---- demo: P2, TVK "k" alone leaves k22/k33 at their start values (consistent input: check PASSes)
    print("\npitfall demo (the check cannot know the intent; the twin shows the error):")
    ws = base / "demo_tvk_k_only"
    if ws.exists():
        shutil.rmtree(ws)
    T.build_all(ws, exe, "tvk", plant="k_only", twins=False)
    hz = T.heads(base / "tvk" / "twin_zone")[0]
    dz = float(np.abs(T.heads(ws)[1] - hz).max())
    good = dz > 0.05
    nbad += not good
    print(f"  [{'PASS' if good else 'FAIL'}] P2: TVK k only vs twin_zone (k, k22, k33 lowered): max head error "
          f"{dz:.3f} m (> 0.05 expected)")
    cases.append(("demo TVK k only (P2, consistent input)", ws, [], False, ""))

    # ---- negative controls: must FAIL
    neg = [("xfail_tvs_no_sto_block", "tvs", "no_sto_block", "has no STO PERIOD", "TVS without an STO period-2 block (P3)"),
           ("xfail_tvs_integration", "tvs", "integration", "storage-change integration", "TVS integration on (P4)"),
           ("xfail_rcha_no_irch", "arrays", "no_irch", "recharge applied", "RCHA onto inactive top cells (P6)"),
           ("xfail_evt_negdepth", "arrays", "evt_negdepth", "extinction depth <= 0", "EVTA depth -3 (P10)"),
           ("xfail_chdg_fill0", "grid", "chd_fill0", "no-data", "CHDG no-boundary written as 0 (P11)"),
           ("xfail_rivg_no_stage", "grid", "riv_no_stage", "some arrays at 3.0e30", "RIVG stage 3e30, cond set (P12)"),
           ("xfail_obs_digits4", "obs", "digits4", "differ from the binary output", "OBS DIGITS 4 (P20)"),
           ("xfail_obs_no_boundary", "obs", "obs_no_boundary", "3.0e30 at every time", "riv obs off the river (P21)")]
    for name, mode, plant, why, label in neg:
        ws = base / name
        if ws.exists():
            shutil.rmtree(ws)
        try:
            T.build_all(ws, exe, mode, plant=plant, twins=False)
            cases.append((f"xfail {label}", ws, [], True, why))
        except RuntimeError as e:
            nbad += 1
            print(f"  [FAIL] {name}: MF6 stopped (a negative control must run):\n   " + str(e).splitlines()[-1])

    print()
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

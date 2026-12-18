"""Self-test of the reactive-transport skill: every template mode, check_reactive.py on it, negative controls,
one loud control and the tools_reactive readers / analytical solutions.

For each case this runs reference/reactive_template.py in a fresh workspace (as a user would), runs
scripts/check_reactive.py with the options that fit the mode, and compares the headline numbers with the
verified values (tolerance 0.5 %; quoted in details.md). Negative controls reproduce a pitfall with --variant
and must FAIL the check (exit code 1); the loud control must make MF6 stop. Then the readers and analytical
solutions of tools_reactive.py are compared with MF6 output or independent numbers.

Usage:
  python selftest.py [--exe PATH_TO_MF6] [--keep DIR]
Default exe: <repo>/.bin/mf6. Workspaces go to DIR (kept) or to a temp dir that is removed.
Exit code 1 if any case does not behave as expected.
"""

from __future__ import annotations

import argparse
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
TEMPLATE = HERE.parent / "reference" / "reactive_template.py"
CHECK = HERE / "check_reactive.py"
REPO = HERE.parents[2]

LIN = ["--column", "5", "1", "--rhob", "1987.5", "--kd", "1e-4"]
BOTH = ["--column", "5", "1", "--steady", "1", "--halflife", "20", "20"]
CHAIN = ["--gwt", "daughter", "--chain", "parent", "--yield", "1"]

# name, template args, check args, expectation ("pass" | "fail" | "mf6 fails"), headline numbers
CASES = [
    ("linear", ["--mode", "linear"], LIN, "pass", {"t50": 22.703, "C5": 1.0}),
    ("decay_both", ["--mode", "decay_both"], BOTH, "pass", {"C5": 0.4545}),
    ("decay_aq", ["--mode", "decay_aq"], ["--column", "5", "1", "--steady", "1", "--lam", "0.0346574", "0"], "pass",
     {"t50": 26.126, "C5": 0.6425}),
    ("freundlich", ["--mode", "freundlich"], ["--front", "1", "--sp2", "0.5"], "pass", {"t50": 22.633}),
    ("zero", ["--mode", "zero"], ["--batch"], "pass", {"Z2": [0.9, 0.9443, 0.7228, 1.0223], "Z10": [0.5, 0.7214, 0.0, 1.1114]}),
    ("langmuir", ["--mode", "langmuir"], ["--batch", "--kd", "0.5", "--sp2", "0.01"], "pass", {"C10": 1.8456, "Cend": 82.3842}),
    ("chain", ["--mode", "chain"], CHAIN, "pass", {"Bpeak": 0.73463, "Bend": 0.45321}),
    ("chain_api", ["--mode", "chain_api"], CHAIN, "pass", {"Bpeak": 0.73463, "Bend": 0.45321}),
    # negative controls: MF6 terminates normally, the check must FAIL
    ("xfail: grain density as bulk density (P2)", ["--mode", "linear", "--variant", "particle_density"], LIN, "fail",
     {"t50": 26.047}),
    ("xfail: Kd 0.1 L/kg typed as 0.1 m3/kg (P1)", ["--mode", "linear", "--variant", "kd_lkg"], LIN, "fail", {"C5": 0.0}),
    ("xfail: lambda = 1/t_half (P6)", ["--mode", "decay_both", "--variant", "inv_halflife"], BOTH, "fail", {"C5": 0.3229}),
    ("xfail: both decay keywords -> zero-order (P7)", ["--mode", "decay_aq", "--variant", "both_keywords"], [], "fail",
     {"C5": 0.5538}),
    ("xfail: decay without keyword ignored (P8)", ["--mode", "decay_both", "--variant", "no_keyword"], [], "fail",
     {"C5": 1.0}),
    ("xfail: CENTRAL undershoot not decayed (P10)", ["--mode", "decay_both", "--variant", "central"], [], "fail",
     {"Cmin": -142.2}),
    ("xfail: Freundlich with Courant 8 (P15)", ["--mode", "freundlich", "--variant", "big_dt"], [], "fail", {"t50": 23.228}),
    ("xfail: zero-order decay_sorbed in g/m3/d (P9)", ["--mode", "zero", "--variant", "gs_volumetric"], ["--batch"], "fail",
     {"Z2": [0.9, 0.9443, 0.0679, 1.0223]}),
    ("xfail: Langmuir distcoef/sp2 swapped (P4)", ["--mode", "langmuir", "--variant", "sp2_swap"],
     ["--kd", "0.5", "--sp2", "0.01"], "fail", {"C10": 0.9911, "Cend": 4.0826}),
    ("xfail: Langmuir capacity in mg/kg (P3)", ["--mode", "langmuir", "--variant", "sbar_mgkg"], ["--sp2", "0.01"], "fail",
     {"C10": 0.00099}),
    ("xfail: chain source lags one step (P11)", ["--mode", "chain", "--variant", "lag"], CHAIN, "fail", {"Bpeak": 0.76009}),
    ("xfail: chain source without sorbed decay (P12)", ["--mode", "chain", "--variant", "no_sorbed_source"], CHAIN, "fail",
     {"Bpeak": 0.40926}),
    ("xfail: API rates not written back (P13)", ["--mode", "chain_api", "--variant", "no_writeback"], ["--gwt", "daughter"],
     "fail", {"Bpeak": 0.73463}),
    # loud control: MF6 must stop
    ("loud: Freundlich, 2 outer iterations (P19)", ["--mode", "freundlich", "--variant", "few_outer"], [], "mf6 fails", {}),
]


def headline(out: str) -> dict:
    line = next((l for l in out.splitlines() if l.startswith("mode=")), "")
    vals = {}
    pats = {"t50": r"t50\(x=5.05 m\)=([-0-9.eEna]+)", "C5": r"C\(5.05 m, t_end\)=([-0-9.eE]+)",
            "Cmin": r"Cmin=([-0-9.eE+]+)", "C10": r"C\(10 d\)=([-0-9.eE]+) ", "Cend": r"C\(t_end\)=([-0-9.eE]+) g",
            "Bpeak": r"C_B peak=([-0-9.eE]+)", "Bend": r"C_B\(t_end\)=([-0-9.eE]+)"}
    for k, pat in pats.items():
        m = re.search(pat, line)
        if m:
            vals[k] = float(m.group(1))
    for k, lab in (("Z2", "C(2 d)="), ("Z10", "C(10 d)=")):
        m = re.search(re.escape(lab) + r"((?:\s*[-0-9.eE]+){4})", line)
        if m and line.startswith("mode=zero"):
            vals[k] = [float(x) for x in m.group(1).split()]
    return vals


def close(v, want):
    if isinstance(want, list):
        return v is not None and len(v) == len(want) and all(close(a, b) for a, b in zip(v, want))
    return v is not None and not math.isnan(v) and abs(v - want) <= 0.005 * abs(want) + 1e-4


def reader_tests(built: dict, report) -> None:
    """tools_reactive vs MF6 output and independent numbers."""
    import flopy
    import numpy as np
    sys.path.insert(0, str(HERE.parent))
    import tools_reactive as T
    sys.path.insert(0, str(REPO / "skills_v2" / "gwt-builder" / "scripts"))
    import check_gwt as G
    tpl = {}
    exec(compile(TEMPLATE.read_text(), str(TEMPLATE), "exec"), tpl)       # template constants (no run)
    th, rb = tpl["THETA"], tpl["RHOB"]
    # 1. sorbate file = isotherm(C) for the three isotherms (MF6's own meaning of distcoef and sp2)
    for mode, sorp, kd, sp2 in (("linear", "linear", tpl["KD"], 0.0), ("freundlich", "freundlich", tpl["KF"], tpl["NF"]),
                                ("langmuir", "langmuir", tpl["KL"], tpl["SBAR"])):
        ws = built.get(mode)
        if not ws:
            continue
        c = flopy.utils.HeadFile(str(ws / "trans.ucn"), text="CONCENTRATION").get_alldata()[-1]
        s = T.sorbate(ws)
        iso = T.isotherm(c, sorp, kd, sp2)
        err = float(np.max(np.abs(s - iso)) / max(np.max(np.abs(iso)), 1e-30))
        report(err < 1e-4, f"sorbate({mode}) = isotherm(C) ({sorp}: distcoef {kd:g}, sp2 {sp2:g})", f"max rel diff {err:.1e}")
    # 2. column_breakthrough (Laplace + Talbot) vs the closed-form flux-inlet solution of gwt-builder (R = 1, k = 0),
    #    and with R: same as v/R, D/R
    t = np.linspace(1.0, 60.0, 60)
    a1 = T.column_breakthrough(t, 5.05, 0.1, 0.25, 0.1, 1.0)
    b1 = G.ogata_banks(5.05, t, 0.4, 0.04, 1.0, "flux")
    Rf = T.retardation(th, rb, tpl["KD"])
    a2 = T.column_breakthrough(t, 5.05, 0.1, 0.25, 0.1, 1.0, R=Rf)
    b2 = G.ogata_banks(5.05, t, 0.4 / Rf, 0.04 / Rf, 1.0, "flux")
    e = max(np.max(np.abs(a1 - b1)), np.max(np.abs(a2 - b2)))
    report(e < 1e-4, "column_breakthrough = van Genuchten-Alves flux-inlet closed form (R = 1 and R = 1.795)", f"max diff {e:.1e}")
    # 3. steady_profile = late column_breakthrough with decay
    k = tpl["LAM"] * (th + rb * tpl["KD"])
    e = abs(float(T.column_breakthrough([2000.0], 5.05, 0.1, th, 0.1, 1.0, R=Rf, k=k)[0]) -
            float(T.steady_profile(5.05, 0.1, th, 0.1, 1.0, k)))
    report(e < 1e-5, "steady_profile = column_breakthrough at t -> infinity", f"diff {e:.1e}")
    # 4. Freundlich wave width (closed form) vs numerical integration of alpha dc/dz = beta (c - c^n)
    from scipy.integrate import quad
    u, beta = T.freundlich_wave_params(0.1, th, rb, tpl["KF"], tpl["NF"], 1.0)
    wnum = quad(lambda c: 0.1 / (beta * (c ** tpl["NF"] - c)), 0.1, 0.9)[0]
    wcf = T.freundlich_wave_width(0.1, beta, tpl["NF"])
    report(abs(wnum - wcf) < 1e-6 * wcf, "freundlich_wave_width closed form = quadrature", f"{wcf:.6g} vs {wnum:.6g} m")
    # 5. langmuir_batch: mass balance identity
    m = np.array([0.5, 10.0, 40.0])
    c = T.langmuir_batch(m, th, rb, tpl["KL"], tpl["SBAR"])
    e = float(np.max(np.abs(th * c + rb * T.isotherm(c, "langmuir", tpl["KL"], tpl["SBAR"]) - m)))
    report(e < 1e-9, "langmuir_batch solves theta C + rho_b S(C) = m", f"C {np.round(c, 4).tolist()}")
    # 6. batch_series first-order, no sorption = C0 exp(-lam t); zero order with clip
    tt = np.linspace(0, 40, 41)
    e1 = np.max(np.abs(T.batch_series(tt, 1.0, th, order=1, lam=0.1) - np.exp(-0.1 * tt)))
    e0 = np.max(np.abs(T.batch_series(tt, 1.0, th, order=0, lam=0.05) - np.maximum(0, 1 - 0.05 * tt)))
    report(max(e1, e0) < 1e-6, "batch_series = exp(-lam t) (first order) and max(0, C0 - g t) (zero order)",
           f"{e1:.1e}, {e0:.1e}")
    # 7. chain: MF6 = discrete backward-Euler Bateman (same step), bateman() continuous reference
    for mode in ("chain", "chain_api"):
        ws = built.get(mode)
        if not ws:
            continue
        hf = flopy.utils.HeadFile(str(ws / "daughter.ucn"), text="CONCENTRATION")
        cb = hf.get_alldata()[:, 0, 0, 0]
        ka = T.effective_rate(th, rb, tpl["CH_KD_A"], tpl["CH_LAM_A"], tpl["CH_LAM_A"])
        kb = T.effective_rate(th, rb, tpl["CH_KD_B"], tpl["CH_LAM_B"], tpl["CH_LAM_B"])
        ma0 = (th + rb * tpl["CH_KD_A"]) * tpl["CH_CA0"]
        disc = T.bateman_discrete(len(cb), tpl["CH_DT"], ma0, ka, kb) / (th + rb * tpl["CH_KD_B"])
        e = float(np.max(np.abs(cb - disc)))
        report(e < 1e-6, f"{mode}: MF6 daughter C = bateman_discrete (same-step source)", f"max diff {e:.1e}")
    ws = built.get("chain")
    if ws:
        tt, dt, dec = T.decay_series(ws, "parent")
        tot = float(np.sum(dec * dt))
        lst = T.R.budget_term(str(ws / "parent.lst"), "DECAY-AQUEOUS", 0, tt[-1]) + \
            T.R.budget_term(str(ws / "parent.lst"), "DECAY-SORBED", 0, tt[-1])
        report(abs(tot + lst) <= 1e-4 * abs(lst), "decay_series(parent) integral = -budget_term(DECAY-AQUEOUS + DECAY-SORBED)",
               f"{tot:.6g} vs {-lst:.6g} g")
    # 8. species_mass at t = 0: the sorbed phase starts in equilibrium with strt (P14)
    ws = built.get("zero")
    if ws:
        m0 = T.species_mass(ws, initial=True)
        want = sum(th * 1.0 + rb * c[1] * 1.0 for c in tpl["ZERO_CASES"])
        report(abs(m0["total"] - want) < 1e-9, "species_mass(initial) = sum (theta + rho_b Kd) C0 V",
               f"{m0['total']:.6g} g (aqueous {m0['mobile_aqueous']:.4g}, sorbed {m0['mobile_sorbed']:.4g})")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=str(REPO / ".bin" / "mf6"))
    ap.add_argument("--keep", default=None, metavar="DIR", help="build the workspaces in DIR and keep them")
    a = ap.parse_args()
    root = Path(a.keep) if a.keep else Path(tempfile.mkdtemp(prefix="reactive_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    py = sys.executable
    ok_all = True

    def report(good, name, info=""):
        nonlocal ok_all
        ok_all &= bool(good)
        print(f"[{'PASS' if good else 'FAIL'}] {name} {info}", flush=True)

    built: dict[str, Path] = {}
    for name, targs, cargs, expect, nums in CASES:
        ws = root / ("ws_" + "_".join(t.strip("-") for t in targs))
        if ws.exists():
            shutil.rmtree(ws)
        r = subprocess.run([py, str(TEMPLATE), *targs, "--ws", str(ws), "--exe", a.exe],
                           capture_output=True, text=True, env=env)
        if expect == "mf6 fails":
            msg = (r.stdout + r.stderr)
            report(r.returncode != 0 and "convergence failure" in msg, f"{name}: MF6 stops",
                   f"({'convergence failure' if 'convergence failure' in msg else msg[-300:]})")
            continue
        if r.returncode != 0:
            report(False, f"{name}: template run failed", f"\n{r.stdout[-1500:]}{r.stderr[-1500:]}")
            continue
        if expect == "pass" and "variant" not in targs:
            built[targs[1]] = ws
        print(f"--- {name}: {r.stdout.strip().splitlines()[-1]}")
        got = headline(r.stdout)
        for lab, want in nums.items():
            report(close(got.get(lab), want), f"{name}: {lab} = {got.get(lab)}", f"(expected {want}, verified run)")
        rc = subprocess.run([py, str(CHECK), str(ws), *cargs], capture_output=True, text=True, env=env)
        for l in rc.stdout.splitlines():
            if l.startswith("[") and not l.startswith(("[PASS]", "[NOTE]")):
                print("    " + l)
        passed = rc.returncode == 0
        good = (passed == (expect == "pass")) and rc.returncode in (0, 1)
        report(good, f"{name}: check_reactive.py {' '.join(cargs)} -> rc={rc.returncode}",
               f"(expected {'0' if expect == 'pass' else '1 (negative control)'})" +
               ("" if rc.returncode in (0, 1) else f"\n{rc.stderr[-1500:]}"))
    reader_tests(built, report)
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    print("SELFTEST " + ("PASSED" if ok_all else "FAILED"))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())

"""Numerical regression of the skills_v2 MODFLOW 6 templates against their check scripts.

For every template mode (and both PRT couplings) this builds the model into a temp
workspace with the template's own build() function, runs it, then runs the matching
check_<family>.py with the analytical options that apply to that mode. Every analytical
parameter (K, heads, Q, T, S, porosity, temperatures, well position, zone edges, ...)
is taken from the imported template module or from the flopy objects it built; the
only values chosen here are observation points (radii, x of a breakthrough) and they
follow the examples in each SKILL.md "Run it, then check it" section.

It also compares numbers the SKILL.md files quote as "tested" (old stack: MF6 6.6.2,
flopy 3.9.2) with the same quantities on the current stack, and flags differences > 1 %.

Usage:
  python regress_templates.py --exe PATH_TO_MF6 [--keep DIR] [--only gwf,gwt,gwe,prt]
Exit code 1 if any check line FAILs (or an expected-FAIL case passes) or any run fails.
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
import time
import traceback
from dataclasses import dataclass, field
from pathlib import Path

sys.dont_write_bytecode = True          # do not leave __pycache__ next to the templates

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]          # skills_v2
FAM = {
    "gwf": ("gwf-builder/reference/gwf_template.py", "gwf-builder/scripts/check_gwf.py"),
    "gwt": ("gwt-builder/reference/gwt_template.py", "gwt-builder/scripts/check_gwt.py"),
    "gwe": ("gwe-builder/reference/gwe_template.py", "gwe-builder/scripts/check_gwe.py"),
    "prt": ("prt-builder/reference/prt_template.py", "prt-builder/scripts/check_prt.py"),
}
_MODS: dict = {}


def tmpl(fam: str):
    if fam not in _MODS:
        p = ROOT / FAM[fam][0]
        spec = importlib.util.spec_from_file_location(f"_tmpl_{fam}", p)
        m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m)
        _MODS[fam] = m
    return _MODS[fam]


def run_sim(sim) -> None:
    sim.write_simulation(silent=True)
    ok, buff = sim.run_simulation(silent=True, report=True)
    if not ok:
        raise RuntimeError("MF6 failed:\n" + "\n".join(buff[-30:]))


def fmt(x) -> str:
    return f"{x:.10g}"


# ------------------------------------------------------------------------------ results
@dataclass
class Case:
    name: str
    fam: str
    ws: Path
    args: list[str]
    xfail: bool = False                      # the check is documented to FAIL (negative control)
    note: str = ""
    lines: list[tuple[str, str]] = field(default_factory=list)   # (status, text)
    info: list[str] = field(default_factory=list)
    rc: int | None = None
    refs: list[tuple] = field(default_factory=list)   # (what, tested, regex on check output, source, unit)
    error: str = ""


@dataclass
class Ref:
    what: str
    tested: float
    now: float
    source: str
    unit: str = ""
    tol: float = 0.01                        # relative
    q: float = 0.0                           # resolution of the quoted number (1.0 % -> 0.1)

    @property
    def dev(self) -> float:
        return abs(self.now - self.tested) / max(abs(self.tested), 1e-30)

    @property
    def flagged(self) -> bool:
        # > 1 % AND outside the rounding of the quoted value (e.g. "1.0 %" covers 0.95..1.05)
        return self.dev > self.tol and abs(self.now - self.tested) > 0.5 * self.q + 1e-12


REFS: list[Ref] = []
CASES: list[Case] = []


def run_check(c: Case) -> None:
    cmd = [sys.executable, str(ROOT / FAM[c.fam][1]), str(c.ws), *c.args]
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1")
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    c.rc = p.returncode
    for l in p.stdout.splitlines():
        m = re.match(r"\[(PASS|FAIL|SKIP|INFO)\]\s*(.*)", l)
        if m:
            c.lines.append((m.group(1), m.group(2)))
        elif l.strip():
            c.info.append(l.strip())
    if p.returncode not in (0, 1) or (p.returncode == 1 and not any(s == "FAIL" for s, _ in c.lines)):
        c.error = (p.stderr.strip().splitlines() or ["(no stderr)"])[-1] + "\n" + p.stdout[-800:]
    warn = [l for l in p.stderr.splitlines() if "Warning" in l or "warn" in l.lower()]
    if warn:
        c.info.append("stderr warnings: " + " | ".join(sorted(set(w.strip() for w in warn))[:3]))


def add(name, fam, ws, args, refs=(), **kw) -> Case:
    c = Case(name, fam, ws, [str(a) for a in args], **kw)
    c.refs = list(refs)
    CASES.append(c)
    return c


def refs_from_output(c: Case) -> None:
    """Tested numbers that the check script itself prints (NRMSE, widths, ...)."""
    text = "\n".join([t for _, t in c.lines] + c.info)
    for what, tested, rx, src, unit, *q in c.refs:
        m = re.search(rx, text, re.M)
        now = float(m.group(1)) if m else float("nan")
        REFS.append(Ref(f"{c.name}: {what}", tested, now, src, unit, q=q[0] if q else 0.0))


# ------------------------------------------------------------------------------ GWF
def gwf_cases(base: Path, exe: str) -> None:
    import flopy  # noqa: F401
    T = tmpl("gwf")

    def build(mode, tag=None, **kw):
        ws = base / "gwf" / (tag or mode)
        sim = T.build(ws, exe, mode, **kw)
        run_sim(sim)
        g = sim.get_model(T.GWF)
        top = float(np.asarray(g.dis.top.get_data()).ravel()[0])
        bot = float(np.asarray(g.dis.botm.get_data()).ravel()[0])
        return ws, g, top, bot

    # confined: linear profile between the two CHD heads
    ws, g, top, bot = build("confined")
    add("gwf confined", "gwf", ws, ["--expect", "steady", "--profile", "linear",
                                    "--hl", T.H_LEFT_C, "--hr", T.H_RIGHT_C])
    # recharge: linear + R x(L-x)/(2 K b); b = top - botm of the built model
    ws, g, top, bot = build("recharge")
    add("gwf recharge", "gwf", ws, ["--expect", "steady", "--profile", "linear", "--hl", T.H_LEFT_C,
                                    "--hr", T.H_RIGHT_C, "--rch", T.RCH, "--k", T.K, "--b", top - bot])
    # ghb: series resistance BHEAD COND HR K B
    ws, g, top, bot = build("ghb")
    add("gwf ghb", "gwf", ws, ["--expect", "steady", "--ghb", T.H_LEFT_C, T.GHB_COND, T.H_RIGHT_C, T.K, top - bot])
    # unconfined (Dupuit), with the template default recharge and with --rch 0
    for tag, r in (("unconfined", T.RCH), ("unconfined_rch0", 0.0)):
        ws, g, top, bot = build("unconfined", tag=tag, rch=r)
        add(f"gwf {tag}", "gwf", ws, ["--expect", "steady", "--profile", "dupuit", "--hl", T.H_LEFT_U,
                                      "--hr", T.H_RIGHT_U, "--rch", r, "--k", T.K, "--base", bot])
        h = g.output.head().get_data()[0, 0]
        mid = T.NCOL_1D // 2
        tested = 9.354 if r else 7.906
        REFS.append(Ref(f"unconfined R={r:g}: midpoint head", tested, float(h[mid]),
                        "gwf SKILL.md P1", "m"))
    # well: Thiem head differences; T = K b; radii from SKILL.md example (r1 = 50 m = 5 dx, P7)
    ws, g, top, bot = build("well")
    Tr = T.K * (top - bot)
    cw = add("gwf well", "gwf", ws, ["--expect", "steady", "--thiem", T.Q_WELL, Tr, 50, 100, 200, 400],
             refs=[("Thiem max rel err, r1=50 m", 0.40, r"max rel err=([-0-9.]+)%", "gwf SKILL.md P7", "%"),
                   ("Peaceman r_eq", 1.99, r"r_eq=([-0-9.]+)", "gwf SKILL.md P7", "m")])
    h = g.output.head().get_data()[0]
    c = h.shape[0] // 2
    REFS.append(Ref("well: well-cell drawdown H0 - h_w", 6.348, T.H0 - float(h[c, c]), "gwf SKILL.md P5/P6/P7", "m"))
    cw.note = "r_eq"
    # theis: S = Ss * b
    ws, g, top, bot = build("theis")
    S = T.SS * (top - bot)
    add("gwf theis", "gwf", ws, ["--expect", "transient", "--theis", T.Q_WELL, Tr, S, T.H0, 20, 50, 100,
                                 "--tmin", 0.01],
        refs=[("Theis NRMSE", 0.28, r"NRMSE=([-0-9.]+)%", "check_gwf.py docstring", "%")])
    hobj = g.output.head()
    times = np.array(hobj.get_times())
    it = int(np.argmin(np.abs(times - 0.0094)))
    hh = hobj.get_data(totim=times[it])[0]
    xc = np.asarray(g.modelgrid.xcellcenters)[c]
    j50 = int(np.argmin(np.abs(xc - xc[c] - 50.0)))
    REFS.append(Ref(f"theis: s(50 m, t={times[it]:.4g} d)", 0.858, T.H0 - float(hh[c, j50]),
                    "gwf SKILL.md P3", "m"))
    # negative control quoted in check_gwf.py: T off by 10 % must FAIL the Theis check (4.97 %)
    add("gwf theis T*1.1 (xfail)", "gwf", ws, ["--expect", "transient", "--theis", T.Q_WELL, 1.1 * Tr, S, T.H0,
                                              20, 50, 100, "--tmin", 0.01], xfail=True,
        refs=[("Theis NRMSE with T off 10 %", 4.97, r"NRMSE=([-0-9.]+)%", "check_gwf.py docstring", "%")])


# ------------------------------------------------------------------------------ GWT
def gwt_cases(base: Path, exe: str) -> None:
    T = tmpl("gwt")
    L = (T.NCOL - 1) * T.DELR                          # distance between the CHD cell centres
    v = T.K * (T.H_LEFT - T.H_RIGHT) / L / T.POROSITY  # seepage velocity, m/d
    # Observation point 9.5 m (a cell centre, C/C0 = 0.5 near t = 47 d of 60): the point at which
    # SKILL.md P3's "3.6 % with TVD" is reproduced. check_gwt's Ogata-Banks is the Dirichlet form,
    # so for a CHD+SSM (flux) inlet it is stricter close to the source (x < ~7 m fails the 5 %).
    x_obs = 9.5
    for mode in ("chd_aux", "cnc", "plume", "well"):
        ws = base / "gwt" / mode
        sim = T.build(ws, exe, mode)
        run_sim(sim)
        args = ["--gwf", T.GWF, "--gwt", T.GWT, "--cmin", 0, "--cmax", T.C_SOURCE]
        if mode == "chd_aux":
            args += ["--ogata", fmt(x_obs), fmt(v), T.ALPHA_L, T.C_SOURCE, T.DIFFC, "--x0", 0]
        if mode == "cnc":
            x0 = 0.5 * T.DELR
            args += ["--ogata", fmt(x_obs - x0), fmt(v), T.ALPHA_L, T.C_SOURCE, T.DIFFC, "--x0", x0, "--inlet", "dirichlet"]
        refs = [("flux-inlet NRMSE (TVD)", 1.1, r"NRMSE=([-0-9.]+)%", "gwt SKILL.md P3", "%", 0.1)] \
            if mode == "chd_aux" else []
        c = add(f"gwt {mode}", "gwt", ws, args, refs=refs)
        if mode == "plume":
            # no analytical option in check_gwt: report mass change (outflow only, none should leave in 60 d)
            cc = sim.get_model(T.GWT).output.concentration()
            c0, c1 = cc.get_data(idx=0), cc.get_data()
            m_ic = float(np.asarray(sim.get_model(T.GWT).ic.strt.get_data()).sum())
            c.note = f"mass sum(C) IC={m_ic:.4g} t_end={float(c1.sum()):.4g}"
        # check the hand v against the model's own spdis
        spd = sim.get_model(T.GWF).output.budget().get_data(text="DATA-SPDIS")[-1]
        vm = float(spd["qx"][T.NCOL // 2]) / T.POROSITY
        if mode in ("chd_aux", "cnc"):
            c.note = f"v_hand={v:.5g} v_model(mid)={vm:.5g}"


# ------------------------------------------------------------------------------ GWE
def gwe_cases(base: Path, exe: str) -> None:
    T = tmpl("gwe")
    rng = ["--tmin", T.T_AMB, "--tmax", T.T_SRC]
    names = ["--gwf", T.GWF, "--gwe", T.GWE]
    sims = {}
    for mode in ("chd_aux", "ctp", "ic_zone", "well", "esl", "conduction"):
        ws = base / "gwe" / mode
        sim = T.build(ws, exe, mode)
        run_sim(sim)
        sims[mode] = (ws, sim)

    def temps(mode):
        ws, sim = sims[mode]
        to = sim.get_model(T.GWE).output.temperature()
        return np.array(to.get_times()), to.get_alldata()[:, 0, 0, :], ws, sim

    xc = (np.arange(T.NCOL) + 0.5) * T.DELR
    X = 39.75                                            # SKILL.md P5/P8 observation point

    ws = sims["chd_aux"][0]
    add("gwe chd_aux", "gwe", ws, names + rng + ["--ogata", X, T.T_AMB, T.T_SRC, "--inlet", "flux"],
        refs=[("Ogata-Banks NRMSE, flux inlet", 1.0, r"NRMSE=([-0-9.]+)%", "gwe SKILL.md Workflow", "%", 0.1)])
    add("gwe chd_aux (dirichlet form)", "gwe", ws, names + rng + ["--ogata", X, T.T_AMB, T.T_SRC],
        refs=[("Ogata-Banks NRMSE, dirichlet", 1.7, r"NRMSE=([-0-9.]+)%", "gwe SKILL.md P5/P9", "%", 0.1)])
    t, Ta, *_ = temps("chd_aux")
    j = int(np.argmin(np.abs(xc - X)))
    half = T.T_AMB + 0.5 * (T.T_SRC - T.T_AMB)
    k = int(np.argmax(Ta[:, j] >= half))
    t50 = t[k - 1] + (t[k] - t[k - 1]) * (half - Ta[k - 1, j]) / (Ta[k, j] - Ta[k - 1, j])
    REFS.append(Ref("chd_aux: t50 at x=39.75 m", 39.8, float(t50), "gwe SKILL.md P5/P4/P9", "d"))
    i40 = int(np.argmin(np.abs(t - 40.0)))
    REFS.append(Ref(f"chd_aux: T(39.75 m, {t[i40]:g} d)", 17.66, float(Ta[i40, j]), "gwe SKILL.md P8", "C"))

    ws = sims["ctp"][0]
    x0 = 0.5 * T.DELR
    add("gwe ctp", "gwe", ws, names + rng + ["--ogata", X - x0, T.T_AMB, T.T_SRC, "--x0", x0])

    ws, sim = sims["ic_zone"]
    strt = np.asarray(sim.get_model(T.GWE).ic.strt.get_data())[0, 0]
    hot = np.where(strt > T.T_AMB)[0]
    x1, x2 = hot[0] * T.DELR, (hot[-1] + 1) * T.DELR
    tz = float(strt[hot[0]])
    cz = add("gwe ic_zone", "gwe", ws, names + rng + ["--block", x1, x2, T.T_AMB, tz],
             refs=[("TVD final peak sim", 19.09, r"sim=([-0-9.]+) ana=", "gwe SKILL.md P9", "C"),
                   ("final peak analytical", 19.81, r"ana=([-0-9.]+) err=", "gwe SKILL.md P9", "C"),
                   ("peak error % of rise", 7.0, r"err=([-0-9.]+)% shift", "gwe SKILL.md P9", "%", 1.0)])
    cz.note = f"zone [{x1:g}, {x2:g}] m at {tz:g} C"

    ws = sims["well"][0]
    for xm in (30, 50, 70):
        add(f"gwe well --mix {xm}", "gwe", ws, names + rng + ["--mix", xm])
    add("gwe well --mix 100 (xfail)", "gwe", ws, names + rng + ["--mix", 100], xfail=True)
    t, Tw, *_ = temps("well")
    REFS.append(Ref("well: T(x=50 m, t_end) (interp.)", 14.35, float(np.interp(50.0, xc, Tw[-1])),
                    "gwe SKILL.md P2/P12", "C"))

    ws = sims["esl"][0]
    rate = T.ESL_W * T.SEC_PER_DAY
    add("gwe esl", "gwe", ws, names + rng + ["--esl", rate, T.T_AMB])
    t, Te, *_ = temps("esl")
    REFS.append(Ref("esl: dT_max at t_end", 6.96, float(Te[-1].max() - T.T_AMB), "gwe SKILL.md P1", "C"))
    REFS.append(Ref("esl: energy input rate*t", 8.64e8, rate * float(t[-1]), "gwe SKILL.md P1", "J"))

    ws = sims["conduction"][0]
    add("gwe conduction", "gwe", ws, names + rng + ["--erfc", 2.5, T.T_AMB, T.T_SRC, "--x0", x0])
    t, Tc, *_ = temps("conduction")
    REFS.append(Ref(f"conduction: T(x-x0=2.5 m, {t[-1]:g} d)", 17.18, float(np.interp(2.5 + x0, xc, Tc[-1])),
                    "gwe SKILL.md P6", "C"))


# ------------------------------------------------------------------------------ PRT
def prt_cases(base: Path, exe: str) -> None:
    T = tmpl("prt")
    grad = (T.H_LEFT - T.H_RIGHT) / ((T.NCOL - 1) * T.DELR)      # CHD centres 2000 m apart
    tracks = {}
    for coupling in ("fmi", "exchange"):
        for mode in ("point", "capture", "weaksink", "multilayer"):
            ws = base / "prt" / f"{mode}_{coupling}"
            pws = T.build_and_run(ws, exe, mode, coupling)
            trk = T.read_tracks(pws)
            tracks[(mode, coupling)] = trk
            top, botm, kh = T.layer_setup(mode)
            b = top - botm[0]
            if mode in ("point", "multilayer"):
                vs = [k * grad / T.POROSITY for k in kh]
                c = add(f"prt {mode} ({coupling})", "prt", ws,
                        ["--travel", *[fmt(x) for x in vs], "--porosity", T.POROSITY])
            elif mode == "capture":
                refs = [("captured width", 180.0, r"sim=([-0-9.]+) m ana=[-0-9.]+ m \(asym", "prt SKILL.md P9", "m"),
                        ("analytical width 2*y_div", 185.5, r"ana=([-0-9.]+) m \(asym", "prt SKILL.md P9", "m"),
                        ("stagnation point sim", 34.4, r"sim=([-0-9.]+) m ana=[-0-9.]+ m$", "prt SKILL.md P9", "m"),
                        ("stagnation point Q/(2 pi b q)", 31.8, r"ana=([-0-9.]+) m$", "prt SKILL.md P9", "m")] \
                    if coupling == "fmi" else []
                c = add(f"prt capture ({coupling})", "prt", ws,
                        ["--well", *T.WELL_XY, "--capture", T.Q_STRONG, b, fmt(kh[0] * grad)], refs=refs)
            else:
                c = add(f"prt weaksink ({coupling})", "prt", ws, ["--well", *T.WELL_XY])
            ep = T.endpoints(trk)
            tt = ep["t"] - ep["trelease"]
            st = {int(s): int((ep["istatus"] == s).sum()) for s in np.unique(ep["istatus"])}
            c.note = f"n={len(ep)} tt[min,max]=[{tt.min():.5g}, {tt.max():.5g}] d istatus={st}"
            if coupling != "fmi":
                continue
            if mode == "point":
                REFS.append(Ref("point: travel time to east CHD", 8985.0, float(tt.max()), "prt SKILL.md P6/P11", "d"))
            elif mode == "multilayer":
                order = np.argsort(ep["irpt"])
                for lay, ref in zip((1, 2, 3), (44925.0, 4492.5, 44925.0)):
                    REFS.append(Ref(f"multilayer: travel time, layer {lay}", ref, float(tt[order][lay - 1]),
                                    "prt SKILL.md P4/P5", "d"))
            elif mode == "weaksink":
                REFS.append(Ref("weaksink: particles stopped in stop zone (istatus 6)", 5, st.get(6, 0),
                                "prt SKILL.md P2", ""))
                REFS.append(Ref("weaksink: arrival time at well (max)", 2456.0, float(tt.max()),
                                "prt SKILL.md P1", "d"))
            elif mode == "capture":
                REFS.append(Ref("capture: particles captured (istatus 6) of 80", 36, int((ep["istatus"] == 6).sum()),
                                "prt SKILL.md P1", ""))
    for mode in ("point", "capture", "weaksink", "multilayer"):
        a, b = tracks[(mode, "fmi")], tracks[(mode, "exchange")]
        same = len(a) == len(b) and all(np.allclose(a[k], b[k]) for k in ("t", "x", "y", "z"))
        d = max(float(np.max(np.abs(a[k] - b[k]))) for k in ("t", "x", "y", "z")) if len(a) == len(b) else float("nan")
        REFS.append(Ref(f"{mode}: fmi vs exchange tracks identical (1=yes; max|d|={d:.3g})", 1, int(same),
                        "prt SKILL.md 'One simulation or two?'", ""))


# ------------------------------------------------------------------------------ report
KEYPAT = [r"NRMSE=[-0-9.]+%", r"max rel err=[-0-9.]+%", r"\([-0-9.]+% of range\)", r"err=[-0-9.]+%",
          r"sim=[-0-9.]+ m ana=[-0-9.]+ m", r"sim=[-0-9.]+ mix=[-0-9.]+", r"misclassified=\[[^\]]*\]",
          r"r_eq=[-0-9.]+"]


def keynums(c: Case) -> str:
    out = []
    for s, txt in c.lines:
        if s == "INFO":
            continue
        for p in KEYPAT:
            for m in re.findall(p, txt):
                out.append(m)
    for l in c.info:
        m = re.search(r"r_eq=[-0-9.]+", l)
        if m:
            out.append(m.group(0))
    return "; ".join(dict.fromkeys(out))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True, help="path to mf6")
    ap.add_argument("--keep", type=Path, help="keep workspaces in this directory (default: temp dir, deleted)")
    ap.add_argument("--only", default="gwf,gwt,gwe,prt")
    ap.add_argument("-v", "--verbose", action="store_true", help="print every check line")
    a = ap.parse_args()
    exe = str(Path(a.exe).resolve())
    if a.keep:
        base = a.keep.resolve()
        base.mkdir(parents=True, exist_ok=True)
    else:
        base = Path(tempfile.mkdtemp(prefix="regress_"))
    import flopy
    ver = subprocess.run([exe, "--version"], capture_output=True, text=True).stdout.strip()
    print(f"python {sys.version.split()[0]}  flopy {flopy.__version__}  numpy {np.__version__}  {ver}")
    print(f"workspaces: {base}\n")

    build_err = []
    for fam, fn in (("gwf", gwf_cases), ("gwt", gwt_cases), ("gwe", gwe_cases), ("prt", prt_cases)):
        if fam not in a.only.split(","):
            continue
        t0 = time.time()
        try:
            fn(base, exe)
        except Exception:
            build_err.append((fam, traceback.format_exc()))
        print(f"  built+ran {fam} templates in {time.time() - t0:.0f} s", flush=True)
    for c in CASES:
        run_check(c)
        refs_from_output(c)

    w = max(len(c.name) for c in CASES) if CASES else 10
    print(f"\n{'mode':<{w}}  result  checks (P/F/S per line)  key analytical numbers")
    print("-" * (w + 100))
    nbad = 0
    for c in CASES:
        fails = [t for s, t in c.lines if s == "FAIL"]
        if c.error:
            res = "ERROR"
        elif c.xfail:
            res = "XFAIL" if fails else "XPASS!"
        else:
            res = "PASS" if not fails and c.rc == 0 else "FAIL"
        nbad += res in ("FAIL", "ERROR", "XPASS!")
        pat = "".join(s[0] for s, _ in c.lines if s != "INFO")
        extra = keynums(c)
        print(f"{c.name:<{w}}  {res:<6}  {pat:<22}  {extra}")
        if c.note and c.note != "r_eq":
            print(f"{'':<{w}}          {c.note}")
        if res in ("FAIL", "ERROR", "XPASS!") or a.verbose:
            for s, t in c.lines:
                if s != "PASS" or a.verbose:
                    print(f"{'':<{w}}          [{s}] {t}")
            if a.verbose:
                for l in c.info:
                    print(f"{'':<{w}}          | {l}")
            if c.error:
                print(f"{'':<{w}}          ERROR: {c.error}")
    for fam, tb in build_err:
        nbad += 1
        print(f"\nBUILD/RUN ERROR in {fam}:\n{tb}")

    print("\nSKILL.md tested numbers (old stack MF6 6.6.2 / flopy 3.9.2) vs this stack")
    print("-" * 110)
    nflag = 0
    for r in REFS:
        flag = "  <-- >1 %" if r.flagged else ("  (>1 % but within quoted rounding)" if r.dev > r.tol else "")
        nflag += r.flagged
        print(f"{r.what:<62} tested={r.tested:<10.6g} now={r.now:<12.6g} dev={r.dev:7.2%} {r.unit:<2} "
              f"[{r.source}]{flag}")
    print(f"\n{len(CASES)} check runs, {nbad} failing; {len(REFS)} tested numbers compared, {nflag} differ by > 1 % "
          "beyond the rounding of the quoted value")
    if not a.keep:
        shutil.rmtree(base, ignore_errors=True)
    return 1 if nbad else 0


if __name__ == "__main__":
    sys.exit(main())

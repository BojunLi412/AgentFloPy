"""EXPERIMENTAL self-test of the CHF template, tools_chf.py and check_chf.py. Exit code 1 on any failure.
Verified on MF6 nightly 6.9.0.dev0+67116fb (the default --exe when it exists).

1. Analytical references (pure Python): Manning normal depth (wide / rect), critical depth, Hayami routing.
2. Every template variant is built and run:
     uniform (ZDG), uniform_cdb, uniform_chd, uniform_rect, wave, network, coupled, coupled_losing
   - exe RUNS CHF (tools_chf.chf_supported): Normal termination + check_chf.py with the analytical options
     (--manning, --outlet-depth, --junction, --wave, --exchange, --exchange-ref twin) + the readers vs each other.
   - RELEASE build (6.8.1, refuses CHF): only the input is checked (check_chf --input-only), with a clear
     message; --require-run turns this into a FAIL.
3. Coupled: the GWF-only SFR and RIV twins give the same exchange.
4. Expected-FAIL controls (check_chf must FAIL each; the line also says what MF6 itself did):
   input level (any build): no TIME_CONVERSION, unshared junction vertex, STRT as a depth, 3-column CXS rows,
   CHF in its own IMS solution, exchange to a GWF cell outside the grid;
   run level (CHF-capable build only): ZDG ROUGH = n, CDB width unconverted, ZDG IDCXS != DFW IDCXS, coarse wave
   with upstream weighting, dry channel over a deep water table, no FIXED_CONDUCTANCE with CFACT = w*L.

Usage:
  python selftest.py [--exe PATH_TO_MF6] [--keep DIR] [--require-run]
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
SKILL = HERE.parent
TEMPLATE = SKILL / "reference" / "chf_template.py"
CHECK = HERE / "check_chf.py"
sys.path.insert(0, str(SKILL))
import numpy as np  # noqa: E402
import tools_chf as T  # noqa: E402


def load_template():
    spec = importlib.util.spec_from_file_location("_chf_template", TEMPLATE)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def check(ws: Path, args: list) -> tuple[int, str]:
    p = subprocess.run([sys.executable, str(CHECK), str(ws), *args], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def references(results) -> None:
    q, n, w, s = 86400.0, 0.035, 10.0, 1e-3
    d = T.normal_depth(q, n, w, s)
    back = 86400 / n * w * d ** (5 / 3) * s ** 0.5
    dr = T.normal_depth(q, n, w, s, shape="rect")
    a, p = w * dr, w + 2 * dr
    back_r = 86400 / n * a * (a / p) ** (2 / 3) * s ** 0.5
    ok = abs(back - q) < 1e-6 * q and abs(back_r - q) < 1e-6 * q and dr > d
    results.append(("reference: Manning normal depth", ok, f"wide {d:.7f} m, rect {dr:.7f} m (1 m3/s, w 10, S 0.001, n 0.035)"))
    yc = T.critical_depth(q, w)
    ok = abs((q / 86400) ** 2 - 9.81 * w * w * yc ** 3) < 1e-9
    results.append(("reference: critical depth", ok, f"{yc:.6f} m"))
    qm = 2.5 * 86400
    c, dif = T.celerity(qm, n, w, s), T.diffusivity(qm, w, s)
    dt = 1 / 1440
    t = np.arange(0, 1.0 + 1e-12, dt)
    th = t * 24
    f = np.where(th < 1, th, np.where(th < 2, 2 - th, 0))
    qin = 2 * 86400 + f * 86400
    qo = T.hayami_outflow(t, qin, 1e4, c, dif)
    vr = (qo - qin[0]).sum() / (qin - qin[0]).sum()
    tp, tk = t[np.argmax(qo)] * 24, 1 + 1e4 / c * 24
    ok = abs(vr - 1) < 1e-3 and abs(tp - tk) / tk < 0.05 and qo.max() < qin.max()
    results.append(("reference: Hayami routing", ok, f"volume ratio {vr:.5f}; peak {qo.max() / 86400:.3f} m3/s at "
                    f"{tp:.2f} h (kinematic {tk:.2f} h)"))


def sub(fname, old, new):
    def f(ws):
        p = ws / fname
        t = p.read_text()
        assert old in t, (fname, old)
        p.write_text(t.replace(old, new, 1))
    return f


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=T.default_exe())
    ap.add_argument("--keep", type=Path, help="keep workspaces in this folder")
    ap.add_argument("--require-run", action="store_true", help="FAIL if the exe cannot run CHF (release build)")
    a = ap.parse_args()
    root = a.keep or Path(tempfile.mkdtemp(prefix="chf_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    runs = T.chf_supported(a.exe)
    print(f"MF6 {a.exe}: " + ("runs CHF -> results checked" if runs else
          "RELEASE build, refuses CHF -> input checked only. A develop/nightly MF6 is needed for results, e.g. "
          f"{T.NIGHTLY_EXE} (P10)"))
    M = load_template()
    results: list = []
    if a.require_run:
        results.append(("--require-run: exe runs CHF", runs, a.exe))
    references(results)

    variants = {"uniform": dict(mode="uniform"), "uniform_cdb": dict(mode="uniform", outlet="cdb"),
                "uniform_chd": dict(mode="uniform", outlet="chd"), "uniform_rect": dict(mode="uniform", section="rect"),
                "wave": dict(mode="wave"), "network": dict(mode="network"),
                "coupled": dict(mode="coupled"), "coupled_losing": dict(mode="coupled", regime="losing")}
    for key, kw in variants.items():
        ws = root / key
        shutil.rmtree(ws, ignore_errors=True)
        t0 = time.time()
        try:
            M.build(ws, a.exe, **kw)
            st, msg = M.run(ws, a.exe)
            exp = json.loads((ws / "expected.json").read_text())
        except Exception as e:                                       # noqa: BLE001
            results.append((f"{key}: build/run", False, repr(e)[-300:]))
            continue
        want = "normal" if runs else "release-gate"
        results.append((f"{key}: run status", st == want, f"{st} ({time.time() - t0:.1f} s)" + (f": {msg[:200]}" if st == "error" else "")))
        if runs:
            m = exp["mode"]
            if m == "uniform":
                args = ["--manning", exp["manning"], "--outlet-depth", repr(exp["depth_outlet"])]
            elif m == "wave":
                args = ["--wave", repr(exp["x_obs"]), repr(exp["celerity_m_per_d"]), repr(exp["diffusivity_m2_per_d"])]
            elif m == "network":
                args = ["--junction"]
            else:
                args = ["--exchange", "--exchange-ref", repr(exp["exchange_riv_twin"])]
        else:
            args = ["--input-only"]
        rc, out = check(ws, args)
        print(f"--- {key}: check_chf.py {' '.join(args)}\n{out.rstrip()}")
        results.append((f"{key}: check_chf", rc == 0, "all PASS" if rc == 0 else "see FAIL lines above"))
        if kw["mode"] == "coupled":
            es, er = exp.get("exchange_sfr_twin"), exp.get("exchange_riv_twin")
            ok = es is not None and abs(es - er) <= 1e-4 * abs(es)
            results.append((f"{key}: SFR twin vs RIV twin", ok, f"GWF-side exchange SFR {es:.4f} vs RIV {er:.4f} m3/d"))
        if runs and st == "normal":
            try:
                readers(ws, kw["mode"], exp, results, key)
            except Exception as e:                                   # noqa: BLE001
                results.append((f"{key}: readers", False, repr(e)[-300:]))

    # ---------------------------------------------------------------- expected-FAIL controls
    def control(name, kw, mutate, must, args=("--input-only",), need_run=False):
        if need_run and not runs:
            return
        ws = root / f"ctrl_{name}"
        shutil.rmtree(ws, ignore_errors=True)
        exp = M.build(ws, a.exe, **kw)
        mutate(ws)
        st, msg = M.run(ws, a.exe)
        exp = json.loads((ws / "expected.json").read_text())
        ar = [x if x != "{riv}" else repr(exp.get("exchange_riv_twin", 0)) for x in args]
        rc, out = check(ws, ar)
        hit = rc == 1 and any(l.startswith("[FAIL]") and must in l for l in out.splitlines())
        lines = [l.strip() for l in msg.splitlines() if l.strip() and not l.strip().startswith(("ERROR", "-"))]
        why = ("convergence failure" if "convergence failure" in msg.lower() else
               lines[0][:70] if lines else msg[:70])
        mf6 = {"error": f"MF6 stops ({why})",
               "release-gate": "MF6 loader accepts it (release gate)", "normal": "MF6 Normal termination"}[st]
        fl = [l for l in out.splitlines() if l.startswith("[FAIL]") and must in l]
        results.append((f"control: {name} is caught", hit, f"{mf6}; " + (fl[0][:150] if fl else f"no FAIL '{must}'")))
        if not hit:
            print(out)

    U, N_, C_ = dict(mode="uniform"), dict(mode="network"), dict(mode="coupled")
    control("no_time_conversion", U, sub("chf.dfw", "  TIME_CONVERSION 86400\n", ""), "Manning time conversion")

    def unshared(ws):
        p = ws / "chf.disv1d"
        t = p.read_text()
        nv = int(t.split("NVERT")[1].split()[0])
        xj, yj = [l.split()[1:3] for l in t.split("BEGIN vertices")[1].splitlines() if l.strip().startswith("21 ")][0]
        t = t.replace(f"NVERT {nv}", f"NVERT {nv + 1}").replace("END vertices", f"  {nv + 1} {xj} {yj}\nEND vertices")
        p.write_text(t.replace("  20 0.5 2 20 21\n", f"  20 0.5 2 20 {nv + 1}\n"))
    control("unshared_junction_vertex", N_, unshared, "coincident vertices are shared")

    def strt_depth(ws):
        (ws / "chf.ic").write_text(T.ic_text(json.loads((ws / "expected.json").read_text())["depth_wide"], 50))
    control("strt_as_depth", U, strt_depth, "initial stage >= bottom")

    def cxs3(ws):
        (ws / "chf.cxs").write_text(T.cxs_text([[(0, 1, 1), (0, 0, 1), (1, 0, 1), (1, 1, 1)]]).replace(
            "\n  1 0 ", "\n  0 ").replace("\n  1 1 ", "\n  1 "))
        nam = ws / "chf.nam"
        nam.write_text(nam.read_text().replace("  IC6", "  CXS6 chf.cxs cxs\n  IC6", 1))
    control("cxs_three_columns", U, cxs3, "MF6 input errors")

    def own_solution(ws):
        p = ws / "mfsim.nam"
        p.write_text(p.read_text().replace("sim.ims  gwf  chf", "sim.ims  gwf").replace(
            "END solutiongroup", "  IMS6 sim.ims2 chf\nEND solutiongroup"))
        (ws / "sim.ims2").write_text(T.ims_text())
    control("chf_own_solution", C_, own_solution, "same solution")
    control("exchange_cell_outside", C_, sub("sim.chfgwf", "  20 1 2 20 ", "  20 1 2 21 "), "exchange cells")

    # run-level controls (need a CHF-capable build)
    control("zdg_rough_unconverted", U, sub("chf.zdg", "4.050925926e-07", "0.035"), "ZDG/CDB unit conversion",
            args=("--manning", "wide"), need_run=True)
    control("cdb_width_unconverted", dict(mode="uniform", outlet="cdb"), sub("chf.cdb", " 864000", " 10"),
            "ZDG/CDB unit conversion", args=("--manning", "wide"), need_run=True)
    control("zdg_idcxs_mismatch", dict(mode="uniform", section="rect"), sub("chf.zdg", "  50 1 10 ", "  50 0 10 "),
            "ZDG/CDB unit conversion and section", args=("--manning", "rect"), need_run=True)

    def wave_ctrl():
        if not runs:
            return
        saved = (M.DT_MIN, M.DX_W, M.N_W, M.CENTRAL_W)
        M.DT_MIN, M.DX_W, M.N_W, M.CENTRAL_W = 2.0, 200.0, 100, False
        try:
            ws = root / "ctrl_wave_coarse_upstream"
            shutil.rmtree(ws, ignore_errors=True)
            e = M.build(ws, a.exe, "wave")
            st, msg = M.run(ws, a.exe)
            rc, out = check(ws, ["--wave", repr(e["x_obs"]), repr(e["celerity_m_per_d"]), repr(e["diffusivity_m2_per_d"])])
            fl = [l for l in out.splitlines() if l.startswith("[FAIL]") and "wave peak rise" in l]
            results.append(("control: wave_coarse_upstream is caught", rc == 1 and bool(fl),
                            f"MF6 {st}; " + (fl[0][:150] if fl else "no FAIL 'wave peak rise'")))
        finally:
            M.DT_MIN, M.DX_W, M.N_W, M.CENTRAL_W = saved
    wave_ctrl()

    def dry_deep(ws):
        e = json.loads((ws / "expected.json").read_text())
        b = np.array(e["bottom"])
        lines = []
        for l in (ws / "gwf.chd").read_text().splitlines():
            p = l.split()
            if len(p) == 4 and p[0] == "1" and p[1] in ("1", "3"):
                l = f"  1 {p[1]} {p[2]} {b[int(p[2]) - 1] - 2.0:.10g}"
            lines.append(l)
        (ws / "gwf.chd").write_text("\n".join(lines) + "\n")
        (ws / "chf.flw").write_text((ws / "chf.flw").read_text().replace("1 86400", "1 0"))
        (ws / "chf.ic").write_text(T.ic_text(b, len(b)))
    control("dry_channel_deep_water_table", dict(mode="coupled", regime="losing"), dry_deep, "CHF budget discrepancy",
            args=("--exchange",), need_run=True)
    control("no_fixed_conductance_area_cfact", C_, sub("sim.chfgwf", "  FIXED_CONDUCTANCE\n", ""),
            "exchange vs reference", args=("--exchange", "--exchange-ref", "{riv}"), need_run=True)

    print(f"\n=== selftest summary (workspaces in {root})")
    for name, ok, info in results:
        print(f"[{'PASS' if ok else 'FAIL'}] {name}  {info}")
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    return 0 if all(ok for _, ok, _ in results) else 1


def readers(ws: Path, mode: str, exp: dict, results: list, key: str) -> None:
    """The tools_chf readers on real output, each against an independent quantity."""
    if mode == "uniform":
        d = T.chf_depth(ws)
        b = T.chf_budget(ws)
        q12 = T.chf_face_flow(ws, 1, 2)
        out = sum(v[1] for k, v in b.items() if k in ("ZDG", "CDB", "CHD"))
        ok = abs(d[9] - exp["depth_normal"]) < 1e-6 and abs(q12 - 86400) < 1e-3 and abs(out - 86400) < 1e-3
        results.append((f"{key}: readers chf_depth / chf_face_flow / chf_budget", ok,
                        f"depth[10] {d[9]:.7f}, face 1->2 {q12:.4f}, outlet {out:.4f} m3/d"))
    elif mode == "wave":
        t, s = T.chf_stage(ws, cell=exp["cell_from"], time="all")
        t2, qo = T.chf_qoutflow(ws, cell=exp["cell_from"], time="all")
        t3, qf = T.chf_face_flow(ws, exp["cell_from"], exp["cell_to"], "all")
        vol = float(np.sum((qf[1:] - exp["q_base"]) * np.diff(t3)))
        ok = np.array_equal(s, qo) and abs(vol - exp["pulse_volume"]) < 1e-3 * exp["pulse_volume"]
        results.append((f"{key}: readers (QOUTFLOW == STAGE, P8; pulse volume at x)", ok,
                        f"QOUTFLOW identical to STAGE at {len(t)} times: {np.array_equal(s, qo)}; pulse volume "
                        f"{vol:.2f} vs {exp['pulse_volume']:.2f} m3"))
    elif mode == "network":
        g = T.read_grb(ws)
        x = T.chf_face_flow(ws, 10, 20)
        ok = g["NCELLS"] == 40 and abs(T.chf_face_flow(ws, 21, 22) - exp["q_out"]) < 1e-3 and abs(x) > 1.0
        results.append((f"{key}: readers read_grb / junction cross-flow", ok,
                        f"grb {g['GRID']} {g['NCELLS']} cells; cross-flow tributary A end -> B end {x:.2f} m3/d"))
    elif mode == "coupled":
        qg, qc = T.exchange_flow(ws, "gwf"), T.exchange_flow(ws, "chf")
        ok = qg is not None and abs(qg - qc) < 1e-6 * max(1, abs(qg))
        results.append((f"{key}: readers exchange_flow (gwf.lst == chf.lst)", ok, f"{qg} vs {qc} m3/d (+ = channel -> aquifer)"))


if __name__ == "__main__":
    sys.exit(main())

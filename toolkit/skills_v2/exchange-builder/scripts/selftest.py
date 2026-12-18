"""Self-test of the exchange-builder skill: every template mode + check_exchange.py, negative controls,
the PRT-across-an-exchange experiment and the tools_exchange readers.

Usage:
  python selftest.py --exe PATH_TO_MF6 [--keep DIR]
Exit code 1 if any expected-PASS case fails, any expected-FAIL case passes, or a run fails.

Cases (numbers from the template constants; WS/ref = the single-model or uniformly fine twin):
  split               2 GWF models (GWF-GWF) vs one model: heads equal (--ref-tol 1e-6)
  split-xt3d          the same with XT3D on the exchange
  lgr-plain           Lgr parent 100 m + child 20 m around a well, no correction: Thiem 5 %, fine twin
                      0.025 m (r >= 50 m); must print the coarse-fine WARN
  lgr-gnc             GNC on the exchange: fine twin 0.005 m, Thiem
  lgr-xt3d            XT3D on the exchange: fine twin 0.01 m, Thiem
  lgr-linear-gnc      uniform gradient: exact field (fine twin) to 1e-6 m
  lgr-linear-xt3d     the same with XT3D
  transport           GWF-GWF + GWT-GWT: plume crosses the interface; C vs one model (1e-6)
  gwe                 GWF-GWF + GWE-GWE: warm block crosses; T vs one model (1e-6)
  splitter            flopy Mf6Splitter.split_multi_model of the single GWF + GWT model, exchange options
                      fixed: C vs one model (1e-6)
  expected FAIL (MF6 terminates normally in all but separate-ims and lgr-gnc-cg):
  swap                split with the cellids of the two models swapped in every row (P1)
  hwva-x10            HWVA = width x thickness (10 x) (P2)
  cl-centre           CL1 = CL2 = centre distance (P2)
  ihc0                IHC = 0 on the horizontal interface (P2)
  row-missing         first exchange row left out (P2)
  lgr-parent-idomain1 parent IDOMAIN 1 under the child (P4)
  lgr-linear-plain    uniform gradient, no GNC/XT3D: vs the exact field at 1e-6 m (P3)
  lgr-noxorigin       child XORIGIN/YORIGIN left at 0 (P9): since v2.6.3 an INFO line (MF6 ignores the origins
                      when solving; readers by x, y do not), no FAIL
  lgr-cdist-offset    CDIST from an Lgr built with xllp = 1000, yllp = 500 (flopy cdist bug, P7)
  gwt-noexg           GWT models without the GWT-GWT exchange (P5)
  gwt-upstream        GWT-GWT exchange with the default ADV scheme (UPSTREAM) while the models use TVD (P6)
  gwe-noexg           GWE models without the GWE-GWE exchange (P5)
  splitter-nofix      split_multi_model output as written: GWT-GWT without ADV_SCHEME, no SAVE_FLOWS (P17, P6)
  splitter-split_model split_model() on GWF + GWT: the GWT models are dropped (P17; a measurement)
  separate-ims        the two GWF models in two IMS: MF6 stops (P11)
  lgr-gnc-cg          GNC on the exchange with CG: MF6 stops (P14)
  prt                 PRT models on both parts, particles released in the west: they stop at the interface
                      (P10); measured against the single-model PRT
  tools               tools_exchange value_at_sim/model_at/exchange_flows; mf6_read pitfalls of P8/P9
"""

from __future__ import annotations

import argparse
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
SKILL = HERE.parent
TPL = SKILL / "reference" / "exchange_template.py"
CHECK = HERE / "check_exchange.py"


def load_template():
    spec = importlib.util.spec_from_file_location("exchange_template", TPL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sh(cmd, env):
    r = subprocess.run(cmd, capture_output=True, text=True, env=env)
    return r.returncode, r.stdout + r.stderr


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--keep", type=Path, help="keep workspaces here (default: temp dir, removed)")
    a = ap.parse_args()
    exe = os.path.abspath(a.exe)
    root = a.keep or Path(tempfile.mkdtemp(prefix="exchange_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    scratch = Path(tempfile.mkdtemp(prefix="exchange_selftest_x_"))      # PRT + tools runs, never kept
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    py = sys.executable
    import warnings
    warnings.filterwarnings("ignore", category=DeprecationWarning)
    tpl = load_template()
    import flopy
    import numpy as np
    thiem = ["--thiem", str(tpl.Q_WELL), str(tpl.K * (tpl.P_TOP - tpl.P_BOT)), "100", "200", "400", "800"]
    results = []

    def case(name, build_args, check_args, expect_pass=True, must_contain=(), ws=None):
        ws = ws or root / name
        t0 = time.time()
        if build_args is not None:
            rc, out = sh([py, str(TPL), "--ws", str(ws), "--exe", exe, *build_args], env)
            if rc != 0:
                results.append((name, False, f"template run failed:\n{out[-800:]}"))
                print(f"=== {name}: template run failed\n{out[-800:]}")
                return
        rc, out = sh([py, str(CHECK), str(ws), *check_args], env)
        passed = rc == 0
        ok = passed == expect_pass and all(s in out for s in must_contain) and "Traceback" not in out
        tag = ("PASS as expected" if (passed and expect_pass) else "FAIL as expected" if (not passed and not expect_pass)
               else "UNEXPECTED")
        if "Traceback" in out:
            tag = "UNEXPECTED (check crashed)"
        shown = [l for l in out.splitlines() if l.startswith(("[FAIL]", "[WARN]")) or "Traceback" in l
                 or any(k in l for k in ("vs reference", "Thiem", "check_exchange:"))]
        print(f"=== {name} ({time.time() - t0:.1f} s): {tag}")
        print("\n".join("    " + l[:240] for l in shown))
        if not ok and must_contain:
            print(f"    missing expected text: {[s for s in must_contain if s not in out]}")
        results.append((name, ok, tag))

    def custom(name, build):
        """Build + run a modified model with the template functions (MF6 may fail: the check reports it)."""
        ws = root / name
        sim = build(ws)
        sim.write_simulation(silent=True)
        ok = sim.run_simulation(silent=True)[0]
        print(f"    ({name}: MF6 normal termination = {ok})")
        return ws

    def ref_of(n):
        return ["--ref", str(root / n / "ref")]

    # ---------------------------------------------------------------- template modes
    case("split", ["--mode", "split"], ref_of("split") + ["--ref-tol", "1e-6"])
    case("split-xt3d", ["--mode", "split", "--xt3d"], ref_of("split-xt3d") + ["--ref-tol", "1e-6"])
    case("lgr-plain", ["--mode", "lgr", "--exchange", "plain"],
         ref_of("lgr-plain") + ["--exclude-r", "50", "--ref-tol", "0.025", "--gnc", "off", "--xt3d", "off"] + thiem,
         must_contain=("[WARN] GWF6-GWF6 gwf_p-gwf_c (lgr.gwfgwf): coarse-fine faces corrected",))
    case("lgr-gnc", ["--mode", "lgr", "--exchange", "gnc"],
         ref_of("lgr-gnc") + ["--exclude-r", "50", "--ref-tol", "0.005", "--gnc", "on"] + thiem)
    case("lgr-xt3d", ["--mode", "lgr", "--exchange", "xt3d"],
         ref_of("lgr-xt3d") + ["--exclude-r", "50", "--ref-tol", "0.01", "--xt3d", "on"] + thiem)
    case("lgr-linear-gnc", ["--mode", "lgr", "--exchange", "gnc", "--field", "linear"],
         ref_of("lgr-linear-gnc") + ["--ref-tol", "1e-6"])
    case("lgr-linear-xt3d", ["--mode", "lgr", "--exchange", "xt3d", "--field", "linear"],
         ref_of("lgr-linear-xt3d") + ["--ref-tol", "1e-6"])
    case("transport", ["--mode", "transport"], ref_of("transport") + ["--ref-tol", "1e-6"])
    case("gwe", ["--mode", "gwe"], ref_of("gwe") + ["--ref-tol", "1e-6"])
    case("splitter", ["--mode", "splitter"], ref_of("splitter") + ["--ref-tol", "1e-6"])

    # ---------------------------------------------------------------- negative controls
    sref = ["--ref", str(root / "split" / "ref"), "--ref-tol", "1e-6"]
    ws = custom("swap", lambda ws: tpl.build_split(ws, exe, swap=True))
    case("swap", None, sref, False, ("[FAIL] GWF6-GWF6 gwf_w-gwf_e (split.gwfgwf): cells active and sharing a face",
                                     "[FAIL] head vs reference"), ws=ws)
    edits = {
        "hwva-x10": (lambda rows: [r[:5] + [10.0 * r[5]] + r[6:] for r in rows], "HWVA = face width"),
        "cl-centre": (lambda rows: [r[:3] + [tpl.S_D, tpl.S_D] + r[5:] for r in rows], "CL1/CL2 = centre-to-face"),
        "ihc0": (lambda rows: [r[:2] + [0] + r[3:] for r in rows], "IHC matches the geometry"),
        "row-missing": (lambda rows: rows[1:], "every face between the two models has an exchange row"),
    }
    for name, (fn, must) in edits.items():
        ws = custom(name, lambda ws, fn=fn: tpl.build_split(ws, exe, edit_exg=fn))
        case(name, None, sref, False, (f"[FAIL] GWF6-GWF6 gwf_w-gwf_e (split.gwfgwf): {must}", "[FAIL] head vs reference"),
             ws=ws)
    wref = ["--ref", str(root / "lgr-plain" / "ref"), "--exclude-r", "50", "--ref-tol", "0.025"]
    ws = custom("lgr-parent-idomain1", lambda ws: tpl.build_lgr(ws, exe, parent_idomain=np.ones((1, tpl.P_N, tpl.P_N), int)))
    case("lgr-parent-idomain1", None, wref + thiem, False,
         ("[FAIL] no active cells of gwf_p and gwf_c overlap", "[FAIL] head vs reference"), ws=ws)
    case("lgr-linear-plain", ["--mode", "lgr", "--exchange", "plain", "--field", "linear"],
         ref_of("lgr-linear-plain") + ["--ref-tol", "1e-6"], False,
         ("[FAIL] head vs reference", "[WARN] GWF6-GWF6 gwf_p-gwf_c (lgr.gwfgwf): coarse-fine faces corrected"))
    ws = custom("lgr-noxorigin", lambda ws: tpl.build_lgr(ws, exe, no_xorigin=True))
    # v2.6.3: MF6 never uses XORIGIN / YORIGIN when solving (heads identical, P9 below): an INFO line that warns of the
    # readers, and the rows judged where they place the child (no FAIL)
    case("lgr-noxorigin", None, [], True,
         ("[INFO] GWF6-GWF6 gwf_p-gwf_c (lgr.gwfgwf): XORIGIN / YORIGIN",), ws=ws)

    def cdist_offset(rows):
        from flopy.utils.lgrutil import Lgr
        lg = tpl.make_lgr()
        off = Lgr(1, tpl.P_N, tpl.P_N, tpl.P_D, tpl.P_D, tpl.P_TOP, [tpl.P_BOT], refine_mask=lg.refine_mask,
                  ncpp=tpl.NCPP, ncppl=[1], xllp=1000.0, yllp=500.0).get_exchange_data(angldegx=True, cdist=True)
        print(f"    lgr-cdist-offset: flopy cdist {min(r[7] for r in off):.1f}-{max(r[7] for r in off):.1f} m at "
              f"xllp=1000, yllp=500 vs {min(r[7] for r in rows):.1f}-{max(r[7] for r in rows):.1f} m at 0, 0")
        return [r[:7] + [o[7]] for r, o in zip(rows, off)]
    ws = custom("lgr-cdist-offset", lambda ws: tpl.build_lgr(ws, exe, edit_exg=cdist_offset))
    case("lgr-cdist-offset", None, [], False, ("[FAIL] GWF6-GWF6 gwf_p-gwf_c (lgr.gwfgwf): CDIST = centre distance",), ws=ws)
    try:   # P7: specific discharge in the child next to the interface
        q0 = flopy.utils.CellBudgetFile(str(root / "lgr-plain" / "gwf_c.cbc")).get_data(text="DATA-SPDIS")[0]
        q1 = flopy.utils.CellBudgetFile(str(ws / "gwf_c.cbc")).get_data(text="DATA-SPDIS")[0]
        h0 = flopy.utils.HeadFile(str(root / "lgr-plain" / "gwf_c.hds")).get_data()
        h1 = flopy.utils.HeadFile(str(ws / "gwf_c.hds")).get_data()
        a0, a1 = np.hypot(q0["qx"], q0["qy"]), np.hypot(q1["qx"], q1["qy"])
        i = int(np.argmax(np.abs(a1 - a0)))
        rel = abs(a1[i] - a0[i]) / a0[i]
        ok = np.abs(h1 - h0).max() < 1e-9 and rel > 0.01
        print(f"=== lgr-cdist-spdis: heads max |dh| {np.abs(h1 - h0).max():.2g} m; child |q| changed in "
              f"{int((np.abs(a1 - a0) > 1e-9).sum())} cells, max {100 * rel:.1f} % -> {'as expected' if ok else 'UNEXPECTED'}")
        results.append(("lgr-cdist-spdis", bool(ok), ""))
    except Exception as e:  # noqa: BLE001
        results.append(("lgr-cdist-spdis", False, repr(e)))

    ws = custom("gwt-noexg", lambda ws: tpl.build_split(ws, exe, transport="gwt", no_tr_exchange=True))
    case("gwt-noexg", None, ["--ref", str(root / "transport" / "ref"), "--ref-tol", "1e-6"], False,
         ("[FAIL] GWT-GWT exchange mirrors GWF-GWF gwf_w-gwf_e", "[FAIL] concentration vs reference"), ws=ws)
    ws = custom("gwt-upstream", lambda ws: tpl.build_split(ws, exe, transport="gwt", tr_adv_scheme=None))
    case("gwt-upstream", None, ["--ref", str(root / "transport" / "ref"), "--ref-tol", "0.5"], False,
         ("[FAIL] GWT-GWT exchange ADV_SCHEME = the models' ADV scheme", "[FAIL] concentration vs reference"), ws=ws)
    ws = custom("gwe-noexg", lambda ws: tpl.build_split(ws, exe, transport="gwe", no_tr_exchange=True))
    case("gwe-noexg", None, ["--ref", str(root / "gwe" / "ref"), "--ref-tol", "1e-6"], False,
         ("[FAIL] GWE-GWE exchange mirrors GWF-GWF gwf_w-gwf_e", "[FAIL] temperature vs reference"), ws=ws)
    def splitter_nofix(ws):
        sim, _ = tpl.build_splitter(ws, exe, fix=False)
        return sim
    ws = custom("splitter-nofix", splitter_nofix)
    case("splitter-nofix", None, ["--ref", str(ws / "ref"), "--ref-tol", "0.5"], False,
         ("[FAIL] GWT-GWT exchange ADV_SCHEME = the models' ADV scheme", "[FAIL] concentration vs reference",
          "[SKIP] GWT6-GWT6 gwt_0-gwt_1: mass out of model 1 = mass into model 2: no exchange records"), ws=ws)
    try:   # split_model() on a GWF + GWT simulation drops the GWT models (P17)
        import warnings as _w
        from flopy.mf6.utils import Mf6Splitter
        src = flopy.mf6.MFSimulation.load(sim_ws=str(root / "splitter" / "ref"), exe_name=exe, verbosity_level=0)
        lab = np.zeros((tpl.S_NROW, tpl.S_NCOL), int)
        lab[:, tpl.S_SPLIT:] = 1
        with _w.catch_warnings(record=True) as wl:
            _w.simplefilter("always")
            new = Mf6Splitter(src).split_model(lab)
        names = list(new.model_names)
        ok = names == ["gwf_0", "gwf_1"]
        print(f"=== splitter-split_model: source models {list(src.model_names)} -> {names}; warnings "
              f"{len([w for w in wl if 'gwt' in str(w.message).lower()])} about GWT -> {'as expected' if ok else 'UNEXPECTED'}")
        results.append(("splitter-split_model", ok, ""))
    except Exception as e:  # noqa: BLE001
        results.append(("splitter-split_model", False, repr(e)))
    ws = custom("separate-ims", lambda ws: tpl.build_split(ws, exe, separate_ims=True))
    case("separate-ims", None, [], False, ("[FAIL] GWF6-GWF6 gwf_w-gwf_e (split.gwfgwf): both models in one solution",
                                           "in different solutions"), ws=ws)
    ws = custom("lgr-gnc-cg", lambda ws: tpl.build_lgr(ws, exe, exchange="gnc", solver="CG"))
    case("lgr-gnc-cg", None, [], False, ("[FAIL] normal termination", "CONJUGATE GRADIENT"), ws=ws)

    # ---------------------------------------------------------------- PRT across a GWF-GWF exchange (P10)
    try:
        results.append(("prt", *prt_experiment(tpl, exe, scratch)))
    except Exception as e:  # noqa: BLE001
        import traceback
        traceback.print_exc()
        results.append(("prt", False, repr(e)))

    # ---------------------------------------------------------------- readers (P8, P9)
    try:
        results.append(("tools", *tools_test(tpl, root, exe, scratch)))
    except Exception as e:  # noqa: BLE001
        import traceback
        traceback.print_exc()
        results.append(("tools", False, repr(e)))

    print("\nSUMMARY")
    for name, ok, info in results:
        print(f"  [{'OK ' if ok else 'BAD'}] {name} {info.splitlines()[0] if info else ''}")
    shutil.rmtree(scratch, ignore_errors=True)
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    return 0 if all(ok for _, ok, _ in results) else 1


def prt_experiment(tpl, exe, scratch):
    """One PRT model per GWF model (GWF6-PRT6), 8 particles released at x = 125 m in the west part."""
    import flopy
    import numpy as np
    import pandas as pd

    def add_prt(sim, gname, pname, release):
        d = sim.get_model(gname).dis
        prt = flopy.mf6.ModflowPrt(sim, modelname=pname)
        flopy.mf6.ModflowPrtdis(prt, nlay=d.nlay.get_data(), nrow=d.nrow.get_data(), ncol=d.ncol.get_data(),
                                delr=d.delr.get_data(), delc=d.delc.get_data(), top=d.top.get_data(),
                                botm=d.botm.get_data(), xorigin=d.xorigin.get_data())
        flopy.mf6.ModflowPrtmip(prt, porosity=tpl.S_POR)
        if release:
            rp = [(n, (0, i, 2), 125.0, (tpl.S_NROW - i - 0.5) * tpl.S_D, 15.0) for n, i in enumerate(range(2, 18, 2))]
            flopy.mf6.ModflowPrtprp(prt, pname="prp1", nreleasepts=len(rp), packagedata=rp, perioddata={0: ["FIRST"]},
                                    exit_solve_tolerance=1e-5, extend_tracking=True)
        flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=f"{pname}.trk.csv", track_release=True, track_exit=True,
                               track_terminate=True)
        flopy.mf6.ModflowGwfprt(sim, exgtype="GWF6-PRT6", exgmnamea=gname, exgmnameb=pname)

    ends = {}
    for name, split in (("prt_ref", False), ("prt_split", True)):
        sim = tpl.build_split(scratch / name, exe, split=split)
        names = ["prt_w", "prt_e"] if split else ["prt"]
        for g, p in (zip(["gwf_w", "gwf_e"], names) if split else [("gwf", "prt")]):
            add_prt(sim, g, p, p in ("prt", "prt_w"))
        ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
        sim.register_solution_package(ems, names)
        sim.write_simulation(silent=True)
        if not sim.run_simulation(silent=True)[0]:
            return False, f"{name}: MF6 failed"
        dfs = [pd.read_csv(f) for f in sorted((scratch / name).glob("*.trk.csv"))]
        df = pd.concat([d for d in dfs if len(d)])
        end = df[df.ireason == 3]
        ends[name] = end
        print(f"    {name}: {len(end)} end points, x {end.x.min():.1f}-{end.x.max():.1f} m, istatus "
              f"{sorted(set(end.istatus))}, t_end {end.t.min():.0f}-{end.t.max():.0f} d; records per file "
              f"{[len(d) for d in dfs]}")
    # no PRT-PRT exchange type in MF6 6.8.1
    ws = scratch / "prt_split"
    nam = (ws / "mfsim.nam").read_text()
    (ws / "mfsim.nam").write_text(nam.replace("END exchanges", "  PRT6-PRT6  split.prtprt  prt_w  prt_e\nEND exchanges"))
    shutil.copy(ws / "split.gwfgwf", ws / "split.prtprt")
    subprocess.run([exe], cwd=ws, capture_output=True, text=True)
    txt = (ws / "mfsim.lst").read_text(errors="replace")
    msg = " ".join(txt[txt.find("ERROR REPORT"):][:200].split())
    print(f"    PRT6-PRT6 exchange line: {msg}")
    s, r = ends["prt_split"], ends["prt_ref"]
    ok = (np.allclose(s.x, tpl.S_SPLIT * tpl.S_D) and r.x.min() > tpl.S_SPLIT * tpl.S_D and s.t.min() > 5 * r.t.max()
          and "PRTPRT" in msg)
    print(f"=== prt: split particles all end at the interface x = {tpl.S_SPLIT * tpl.S_D:.0f} m after "
          f"{s.t.min():.0f}-{s.t.max():.0f} d (single model: x {r.x.min():.0f}-{r.x.max():.0f} m after "
          f"{r.t.min():.0f}-{r.t.max():.0f} d) -> {'as expected' if ok else 'UNEXPECTED'}")
    return bool(ok), ""


def tools_test(tpl, root, exe, scratch):
    import flopy
    import numpy as np
    sys.path.insert(0, str(SKILL))
    sys.path.insert(0, str(SKILL.parent / "tools"))
    import mf6_read as MR
    import tools_exchange as TX
    out = []
    lg = root / "lgr-gnc"
    # value_at_sim at child, parent and band points vs the fine twin
    for x, y in ((1050.0, 1050.0), (690.0, 1050.0), (650.0, 1050.0), (1500.0, 300.0)):
        v = TX.value_at_sim(lg, x, y)
        r = TX.value_at_sim(lg / "ref", x, y)
        out.append((f"value_at_sim({x:g}, {y:g}) vs fine twin", abs(v - r) < 0.01, f"{v:.5f} vs {r:.5f}"))
    out.append(("model_at(1050, 1050)", TX.model_at(lg, 1050.0, 1050.0) == ("gwf_c", (0, 17, 17)),
                str(TX.model_at(lg, 1050.0, 1050.0))))
    f = TX.exchange_flows(lg)
    out.append(("exchange_flows total = |Q_WELL| (all pumped water comes through the interface)",
                abs(f["total"] + tpl.Q_WELL) < 1e-6, f"{f['total']:.6f} m3/d over {len(f['q'])} rows"))
    ft = TX.exchange_flows(root / "transport", exchange="split.gwtgwt", time=1500.0)
    lst = MR.budget_term(root / "transport" / "gwt_e.lst", "FLOW-JA-FACE", t0=1500.0, package="GWT-GWT_4")
    out.append(("exchange_flows (GWT, t=1500) = gwt_e .lst FLOW-JA-FACE GWT-GWT_4", abs(ft["total"] - lst) < 1e-3 * abs(lst),
                f"{ft['total']:.5g} vs {lst:.5g} g/d"))
    c = TX.value_at_sim(root / "transport", 760.0, 500.0, text="CONCENTRATION", time=1500.0)
    cr = TX.value_at_sim(root / "transport" / "ref", 760.0, 500.0, text="CONCENTRATION", time=1500.0)
    out.append(("value_at_sim CONCENTRATION across the split vs one model", abs(c - cr) < 1e-9, f"{c:.6f} vs {cr:.6f}"))
    # P8: mf6_read.value_at on one model's file
    p = MR.value_at(lg / "gwf_p.hds", lg / "gwf_p.dis.grb", 660.0, 1050.0)
    ps = TX.value_at_sim(lg, 660.0, 1050.0)
    out.append(("P8 mf6_read.value_at(parent) at x=660 (next to the child) leaves out the inactive 1e30 cells "
                "(a head, not the marker mix)", p < 1e28 and abs(p - ps) < 0.5, f"{p:.4f} vs value_at_sim {ps:.4f}"))
    pin = MR.value_at(lg / "gwf_p.hds", lg / "gwf_p.dis.grb", 1050.0, 1050.0)
    out.append(("P8 mf6_read.value_at(parent) inside the child area (inactive parent cell) returns the marker",
                pin > 1e28, f"{pin:.3g}"))
    try:
        MR.value_at(lg / "gwf_c.hds", lg / "gwf_c.dis.grb", 690.0, 1050.0)
        out.append(("P8 mf6_read.value_at(child) at x=690 (50 m band) raises", False, "no error"))
    except ValueError as e:
        out.append(("P8 mf6_read.value_at(child) at x=690 (50 m band) raises", True, str(e)[:60]))
    w = MR.value_at(lg / "gwf_c.hds", lg / "gwf_p.dis.grb", 1050.0, 1050.0)
    t = TX.value_at_sim(lg, 1050.0, 1050.0)
    out.append(("P8 child head file read with the PARENT grb: a number, wrong", abs(w - t) > 1.0, f"{w:.4f} vs {t:.4f}"))
    d = flopy.utils.CellBudgetFile(str(lg / "gwf_c.cbc")).get_data(text="FLOW-JA-FACE")
    out.append(("P8 get_data(text='FLOW-JA-FACE') holds 2 records per step; [-1] is the exchange",
                len(d) == 2 and getattr(d[-1].dtype, "names", None) is not None and "node2" in d[-1].dtype.names,
                f"{len(d)} records, last has {len(d[-1])} rows"))
    # P9: child without XORIGIN/YORIGIN: same heads, wrong place for every reader
    nx = root / "lgr-noxorigin"
    hp = flopy.utils.HeadFile(str(root / "lgr-plain" / "gwf_c.hds")).get_data()
    hn = flopy.utils.HeadFile(str(nx / "gwf_c.hds")).get_data()
    v = MR.value_at(nx / "gwf_c.hds", nx / "gwf_c.dis.grb", 350.0, 350.0)
    tr = TX.value_at_sim(root / "lgr-plain", 350.0, 350.0)
    out.append(("P9 no child XORIGIN: heads identical, value_at(child, 350, 350) is the well-area head",
                np.abs(hp - hn).max() < 1e-12 and abs(v - tr) > 1.0,
                f"max |dh| {np.abs(hp - hn).max():.2g}; {v:.4f} vs true {tr:.4f} m"))
    ok = True
    for name, good, info in out:
        ok &= bool(good)
        print(f"    [{'OK ' if good else 'BAD'}] {name}: {info}")
    print(f"=== tools: {'PASS' if ok else 'UNEXPECTED'}")
    return ok, ""


if __name__ == "__main__":
    sys.exit(main())

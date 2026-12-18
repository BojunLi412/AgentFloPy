"""Self-test of the disu-builder skill: every template mode + check_disu.py, negative controls, tools_disu.

Usage:
  python selftest.py --exe PATH_TO_MF6 [--keep DIR]
Exit code 1 if any expected-PASS case fails, any expected-FAIL case passes, or a run fails.

Cases (numbers from the template constants):
  dis2disu            DIS as DISU (get_disu_kwargs) vs the DIS twin in WS/ref: identical (--ref-tol 1e-6)
  pinchout            aquitard pinched out, DISU through-connected vs DIS IDOMAIN -1 twin: identical
  quadtree            Gridgen quadtree + implicit GNC: Thiem r1 = 50 m (5 %)
  quadtree-explicit   the same with explicit GNC
  quadtree-xt3d       XT3D instead of GNC
  quadtree-nognc      no GNC, no XT3D: passes Thiem but must print the coarse-fine WARN
  nested              cvfdutil parent/child ratio 3 + flopy get_gnc: Thiem r1 = 100 m (>= 4 cells)
  layered             Gridgen 2 layers (20 m over 10 m) + GNC vs 10 m DIS twin (--ref-tol 0.01, r >= 50 m)
  expected FAIL (MF6 terminates normally in all but ja-1based):
  layered-top0        upper layer left at 80 m: vs the same DIS twin at 0.01 m
  pinch-noconnect     pinched cells removed without the layer 1 - layer 3 connection
  gnc-alpha-x4        GNC weights x4 (sum 1.0): MF6 accepts them
  gnc-swap-nm         GNC n and m swapped
  hwva-vertical-width vertical HWVA = face width (50 m) instead of the area
  cl12-horizontal-x2  horizontal CL12 = centre distance instead of centre-to-face
  angldegx-swapped    90 and 270 swapped: heads identical, specific discharge qy flipped
  area-one            AREA = 1 for every node (RCH x 1/2500)
  wel-2tuple          WEL cellid (2, 159) on DISU: flopy writes node 3
  ja-1based           JA passed 1-based: MF6 stops, the check names it
  tools               tools_disu value_at/node_at/icell/cellid vs mf6_read on the DIS twin; mf6_read on DISU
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
TPL = SKILL / "reference" / "disu_template.py"
CHECK = HERE / "check_disu.py"


def load_template():
    spec = importlib.util.spec_from_file_location("disu_template", TPL)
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
    root = a.keep or Path(tempfile.mkdtemp(prefix="disu_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    py = sys.executable
    tpl = load_template()
    import flopy
    import numpy as np
    q, t = tpl.Q_WELL, tpl.K * (tpl.Q_TOP - tpl.Q_BOT)
    thiem = ["--thiem", str(q), str(t), "50", "100", "200", "400"]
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
        ok = passed == expect_pass and all(s in out for s in must_contain)
        tag = ("PASS as expected" if (passed and expect_pass) else "FAIL as expected" if (not passed and not expect_pass)
               else "UNEXPECTED")
        shown = [l for l in out.splitlines() if l.startswith("  ") or l.startswith("[FAIL]") or l.startswith("[WARN]")
                 or any(k in l for k in ("reference", "Thiem", "normal termination", "GNC is", "XT3D is"))]
        print(f"=== {name} ({time.time() - t0:.1f} s): {tag}")
        print("\n".join("    " + l for l in shown))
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

    # ---------------------------------------------------------------- template modes
    case("dis2disu", ["--mode", "dis2disu"], ["--ref", str(root / "dis2disu" / "ref"), "--ref-tol", "1e-6"])
    case("pinchout", ["--mode", "pinchout"], ["--ref", str(root / "pinchout" / "ref"), "--ref-tol", "1e-6"])
    case("quadtree", ["--mode", "quadtree"], thiem + ["--gnc", "on", "--xt3d", "off"])
    case("quadtree-explicit", ["--mode", "quadtree", "--gnc", "explicit"], thiem + ["--gnc", "on"])
    case("quadtree-xt3d", ["--mode", "quadtree", "--xt3d"], thiem + ["--gnc", "off", "--xt3d", "on"])
    case("quadtree-nognc", ["--mode", "quadtree", "--gnc", "none"], thiem + ["--gnc", "off"],
         must_contain=("[WARN] coarse-fine faces",))
    case("nested", ["--mode", "quadtree", "--grid", "nested"],
         ["--thiem", str(q), str(t), "100", "200", "400", "--gnc", "on"])
    case("layered", ["--mode", "layered"], ["--ref", str(root / "layered" / "ref"), "--exclude-r", "50",
                                            "--ref-tol", "0.01", "--gnc", "on"])

    # ---------------------------------------------------------------- negative controls
    case("layered-top0", ["--mode", "layered", "--top-level", "0"],
         ["--ref", str(root / "layered" / "ref"), "--exclude-r", "50", "--ref-tol", "0.01"], expect_pass=False,
         must_contain=("[FAIL] heads vs reference",))

    ws = custom("pinch-noconnect", lambda ws: tpl.build_structured(ws, exe, disu=True, pinch=True, connect_through=False))
    case("pinch-noconnect", None, ["--ref", str(root / "pinchout" / "ref"), "--ref-tol", "1e-6"], expect_pass=False,
         must_contain=("[FAIL] every node connected to the nodes below it", "[FAIL] heads vs reference"), ws=ws)

    def alpha_x4(gk):
        na = gk["numalphaj"]
        return {**gk, "gncdata": [r[:2 + na] + tuple(4 * v for v in r[2 + na:]) for r in gk["gncdata"]]}
    ws = custom("gnc-alpha-x4", lambda ws: tpl.build_quadtree(ws, exe, "implicit", False, edit_gnc=alpha_x4))
    case("gnc-alpha-x4", None, thiem, expect_pass=False,
         must_contain=("[FAIL] GNC 0 < sum(alpha) < 1", "[FAIL] GNC ghost node aligned"), ws=ws)

    def swap_nm(gk):
        return {**gk, "gncdata": [(r[1], r[0]) + tuple(r[2:]) for r in gk["gncdata"]]}
    ws = custom("gnc-swap-nm", lambda ws: tpl.build_quadtree(ws, exe, "implicit", False, edit_gnc=swap_nm))
    case("gnc-swap-nm", None, thiem, expect_pass=False,
         must_contain=("[FAIL] GNC ghost node in the coarser cell n", "[FAIL] GNC ghost node aligned"), ws=ws)

    def edit_conn(fn):
        def edit(kw):
            iac = np.asarray(kw["iac"])
            ia = np.r_[0, np.cumsum(iac)]
            ihc = np.asarray(kw["ihc"])
            diag = np.zeros(len(ihc), bool)
            diag[ia[:-1]] = True
            kw = dict(kw)
            fn(kw, (ihc == 0) & ~diag, (ihc > 0) & ~diag)
            return kw
        return edit

    def hwva_width(kw, v, h):
        x = np.array(kw["hwva"], float); x[v] = tpl.S_D; kw["hwva"] = x

    def cl12_x2(kw, v, h):
        x = np.array(kw["cl12"], float); x[h] *= 2; kw["cl12"] = x

    def ang_swap(kw, v, h):
        x = np.array(kw["angldegx"], float); y = x.copy()
        y[h & (x == 90)] = 270; y[h & (x == 270)] = 90; kw["angldegx"] = y

    def area_one(kw, v, h):
        kw["area"] = np.ones(len(kw["area"]))

    def ja_1based(kw, v, h):
        kw["ja"] = np.asarray(kw["ja"]) + 1

    ref = str(root / "dis2disu" / "ref")
    for name, fn, must in [("hwva-vertical-width", hwva_width, ("[FAIL] vertical HWVA = footprint overlap area", "[FAIL] heads vs reference")),
                           ("cl12-horizontal-x2", cl12_x2, ("[FAIL] CL12 = centre-to-face distance", "[FAIL] heads vs reference")),
                           ("angldegx-swapped", ang_swap, ("[FAIL] ANGLDEGX = outward face normal",)),
                           ("area-one", area_one, ("[FAIL] AREA = cell polygon area", "[FAIL] heads vs reference")),
                           ("ja-1based", ja_1based, ("[FAIL] IAC/JA structure", "JA passed 1-based", "must have its first connection be itself"))]:
        ws = custom(name, lambda ws, fn=fn: tpl.build_structured(ws, exe, disu=True, pinch=False, edit=edit_conn(fn)))
        case(name, None, ["--ref", ref, "--ref-tol", "1e-6"], expect_pass=False, must_contain=must, ws=ws)

    def wel_2tuple(ws):
        sim = tpl.build_structured(ws, exe, disu=True, pinch=False)
        gwf = sim.get_model(tpl.GWF)
        gwf.remove_package("WEL-1")
        k, i, j = tpl.S_WELL
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(k, i * tpl.S_NCOL + j), tpl.S_Q]], pname="WEL-1")
        return sim
    ws = custom("wel-2tuple", wel_2tuple)
    txt = (ws / "gwf.wel").read_text()
    print("    wel-2tuple: WEL file period block:", " ".join(txt.split("BEGIN period")[1].split("END")[0].split()))
    case("wel-2tuple", None, ["--ref", ref, "--ref-tol", "1e-6"], expect_pass=False,
         must_contain=("[FAIL] heads vs reference",), ws=ws)

    # angldegx-swapped: heads identical, specific discharge qy flipped (P8)
    try:
        c0 = flopy.utils.CellBudgetFile(str(root / "dis2disu" / "gwf.cbc")).get_data(text="DATA-SPDIS")[0]
        c1 = flopy.utils.CellBudgetFile(str(root / "angldegx-swapped" / "gwf.cbc")).get_data(text="DATA-SPDIS")[0]
        h0 = flopy.utils.HeadFile(str(root / "dis2disu" / "gwf.hds")).get_data().ravel()
        h1 = flopy.utils.HeadFile(str(root / "angldegx-swapped" / "gwf.hds")).get_data().ravel()
        n = 2 * tpl.S_NROW * tpl.S_NCOL + 3 * tpl.S_NCOL + 10
        ok = np.abs(h0 - h1).max() < 1e-9 and np.sign(c0["qy"][n]) == -np.sign(c1["qy"][n])
        print(f"=== angldegx-spdis: max|dh| {np.abs(h0 - h1).max():.3g} m; qy at node {n + 1}: {c0['qy'][n]:.5g} vs "
              f"{c1['qy'][n]:.5g} -> {'as expected' if ok else 'UNEXPECTED'}")
        results.append(("angldegx-spdis", bool(ok), ""))
    except Exception as e:  # noqa: BLE001
        results.append(("angldegx-spdis", False, repr(e)))

    # ---------------------------------------------------------------- tools_disu vs mf6_read on the DIS twin
    sys.path.insert(0, str(SKILL))
    import tools_disu as TU
    pts = [(625.0, 375.0, 2), (25.0, 25.0, 0), (1025.0, 725.0, 1), (475.0, 375.0, 0)]   # node centres (DIS: bilinear, DISU: Delaunay)
    out = TU.test(root / "dis2disu", root / "dis2disu" / "ref", tpl.S_NROW, tpl.S_NCOL, tpl.S_NLAY, pts)
    # the pinch-out window: a z-slice at 10 m picks the layer-3 nodes, whose top is 20 m there
    zslice = TU.value_at(root / "pinchout" / "gwf.hds", root / "pinchout" / "gwf.disu.grb", 525.0, 375.0, z=10.0)
    hdis = flopy.utils.HeadFile(str(root / "pinchout" / "ref" / "gwf.hds")).get_data()[2, 7, 10]
    out.append(("tools_disu z-slice in the pinch-out window", abs(zslice - hdis) < 1e-9, f"{zslice:.6f} vs DIS layer 3 {hdis:.6f}"))
    ok = True
    for name, good, info in out:
        ok &= bool(good)
        print(f"    [{'OK ' if good else 'BAD'}] {name}: {info}")
    print(f"=== tools: {'PASS' if ok else 'UNEXPECTED'}")
    results.append(("tools", ok, ""))

    print("\nSUMMARY")
    for name, ok, info in results:
        print(f"  [{'OK ' if ok else 'BAD'}] {name} {info.splitlines()[0] if info else ''}")
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    return 0 if all(ok for _, ok, _ in results) else 1


if __name__ == "__main__":
    sys.exit(main())

"""Self-test of the disv-builder skill: every template mode + check_disv.py, negative cases, helpers.

Usage:
  python selftest.py --exe PATH_TO_MF6 [--keep DIR]
Exit code 1 if any expected-PASS case fails, any expected-FAIL case passes, or a run fails.

Cases (all numbers from the template constants):
  uniform           DISV vs DIS twin in WS/ref: heads identical (--ref-tol 1e-6 m)
  refined           Gridgen quadtree 80 -> 10 m around the well, XT3D on: Thiem r1 = 50 m
  refined-handmade  the same quadtree built by hand (fallback without gridgen): Thiem
  voronoi           Voronoi grid, tilted gradient + well: vs 10 m DIS (1 % of range), Thiem
  triangle          same with triangle cells (centroids), XT3D on: vs DIS, Thiem
  triangle-noxt3d   expected FAIL: heads vs DIS (XT3D off, non-orthogonal) + WARN line
  missing-hanging   expected FAIL: one coarse cell omits its mid-edge vertex (silent in MF6)
  ccw               expected FAIL: one cell counter-clockwise (MF6 stops; check names it)
  helpers           tools_disv.value_at / icell / cellid agree between the DIS and DISV twins;
                    GridIntersect well cell == modelgrid.intersect; river length sums to the line length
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
TPL = SKILL / "reference" / "disv_template.py"
CHECK = HERE / "check_disv.py"


def load_template():
    spec = importlib.util.spec_from_file_location("disv_template", TPL)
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
    root = a.keep or Path(tempfile.mkdtemp(prefix="disv_selftest_"))
    root.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    py = sys.executable
    tpl = load_template()
    q, t = tpl.Q_WELL, tpl.K * (tpl.TOP - tpl.BOT)
    vq = tpl.V_Q
    results = []

    def case(name, build_args, check_args, expect_pass=True, must_contain=()):
        ws = root / name
        t0 = time.time()
        if build_args is not None:
            rc, out = sh([py, str(TPL), "--ws", str(ws), "--exe", exe, *build_args], env)
            if rc != 0:
                results.append((name, False, f"template run failed:\n{out[-800:]}"))
                return
        rc, out = sh([py, str(CHECK), str(ws), *check_args], env)
        passed = rc == 0
        ok = passed == expect_pass and all(s in out for s in must_contain)
        tag = "PASS as expected" if (passed and expect_pass) else "FAIL as expected" if (not passed and not expect_pass) else "UNEXPECTED"
        lines = [l for l in out.splitlines() if l.startswith("[") or l.startswith("  ")]
        print(f"=== {name} ({time.time() - t0:.1f} s): {tag}")
        print("\n".join("    " + l for l in lines))
        if not ok:
            print(f"    missing expected text: {[s for s in must_contain if s not in out]}")
        results.append((name, ok, tag))

    case("uniform", ["--mode", "uniform"], ["--ref", str(root / "uniform" / "ref"), "--ref-tol", "1e-6"])
    case("refined", ["--mode", "refined"], ["--thiem", str(q), str(t), "50", "100", "200", "400", "--xt3d", "on"])
    case("refined-handmade", ["--mode", "refined", "--grid", "handmade"],
         ["--thiem", str(q), str(t), "50", "100", "200", "400", "--xt3d", "on"])
    case("voronoi", ["--mode", "voronoi"], ["--ref", str(root / "voronoi" / "ref"), "--exclude-r", "50",
                                            "--thiem", str(vq), str(t), "50", "100", "200"])
    case("triangle", ["--mode", "voronoi", "--cells", "triangle"],
         ["--ref", str(root / "triangle" / "ref"), "--exclude-r", "50", "--thiem", str(vq), str(t), "50", "100", "200"])
    case("triangle-noxt3d", ["--mode", "voronoi", "--cells", "triangle", "--no-xt3d"],
         ["--ref", str(root / "triangle-noxt3d" / "ref"), "--exclude-r", "50"], expect_pass=False,
         must_contain=("[FAIL] heads vs reference", "[WARN] XT3D"))

    # missing hanging vertex: build the refined model, drop the mid-edge vertex of one coarse cell
    import flopy
    import numpy as np
    ws = root / "missing-hanging"
    boxes = tpl.quadtree_boxes(tpl.R_L, tpl.R_N0, *tpl.R_WELL, tpl.R_LEVELS)
    vertices, cell2d = tpl.boxes_to_disv(boxes)
    k0 = next(k for k, c in enumerate(cell2d) if c[3] > 4)
    x0, y0, s = boxes[k0]
    vv = {int(r[0]): (r[1], r[2]) for r in vertices}
    corner = [i for i in cell2d[k0][4:] if min(abs(vv[i][0] - x0), abs(vv[i][0] - x0 - s)) < 1e-6
              and min(abs(vv[i][1] - y0), abs(vv[i][1] - y0 - s)) < 1e-6]
    cell2d[k0] = cell2d[k0][:3] + [len(corner)] + corner

    def build_custom(ws, cell2d):
        sim, gwf = tpl.base_sim(ws, exe)
        flopy.mf6.ModflowGwfdisv(gwf, nlay=1, ncpl=len(cell2d), nvert=len(vertices), top=tpl.TOP, botm=[tpl.BOT],
                                 vertices=vertices, cell2d=cell2d)
        flopy.mf6.ModflowGwfic(gwf, strt=tpl.H0)
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=tpl.K, xt3doptions=True)
        edge = tpl.boundary_cells(vertices, cell2d, tpl.R_L)
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, c), tpl.H0] for c in edge])
        g = flopy.discretization.VertexGrid(vertices=vertices, cell2d=cell2d, nlay=1, ncpl=len(cell2d))
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, g.intersect(*tpl.R_WELL)), q]])
        tpl.add_oc(gwf)
        sim.write_simulation(silent=True)
        return sim.run_simulation(silent=True)[0]

    mf6_ok = build_custom(ws, cell2d)
    print(f"    (missing-hanging: MF6 normal termination = {mf6_ok}; the failure is silent in MF6)")
    case("missing-hanging", None, ["--thiem", str(q), str(t), "50", "100", "200", "400"], expect_pass=False,
         must_contain=("[FAIL] no missing hanging vertices",))

    # counter-clockwise cell
    ws = root / "ccw"
    vertices, cell2d = tpl.boxes_to_disv(boxes)
    cell2d[10] = cell2d[10][:4] + cell2d[10][4:][::-1]
    mf6_ok = build_custom(ws, cell2d)
    print(f"    (ccw: MF6 normal termination = {mf6_ok})")
    case("ccw", None, [], expect_pass=False, must_contain=("[FAIL] vertices clockwise", "area less than zero"))

    # helpers: DIS and DISV twins of the uniform mode
    sys.path.insert(0, str(SKILL))
    import tools_disv as T
    u, r = root / "uniform", root / "uniform" / "ref"
    ok = True
    for x, y, lay in [(612.5, 400.0, 1), (25.0, 25.0, 0), (1049.0, 749.0, 1), (500.0, 380.0, 0)]:
        hv = T.value_at(u / "gwf.hds", u / "gwf.disv.grb", x, y, layer=lay)
        hd = T.value_at(r / "gwf.hds", r / "gwf.dis.grb", x, y, layer=lay)
        nv, nd = T.icell(u / "gwf.disv.grb", x, y, lay), T.icell(r / "gwf.dis.grb", x, y, lay)
        cv, cd = T.cellid(u / "gwf.disv.grb", x, y, layer=lay), T.cellid(r / "gwf.dis.grb", x, y, layer=lay)
        good = abs(hv - hd) < 1e-9 and nv == nd and cv[1] == cd[1] * tpl.U_NCOL + cd[2]
        ok &= good
        print(f"    helpers ({x}, {y}, lay {lay}): h DISV {hv:.6f} DIS {hd:.6f}; icell {nv}/{nd}; cellid {cv}/{cd}")
    g = T.grid(str(root / "refined" / "gwf.disv.grb"))
    for x, y in [tpl.R_WELL, (1000.0, 1005.0), (1234.0, 567.0)]:
        a1, a2 = tpl.cell_of_point(g, x, y), int(g.intersect(x, y))
        ok &= a1 == a2
        print(f"    GridIntersect ({x}, {y}): {a1}, modelgrid.intersect: {a2}")
    for line in ([(1040.0, 200.0), (1040.0, 1800.0)], [(100.0, 100.0), (1900.0, 1700.0)]):
        L = sum(l for _, l in tpl.cells_along_line(g, line))
        true = float(np.hypot(*np.subtract(line[1], line[0])))
        ok &= abs(L - true) < 1e-6 * true
        print(f"    river {line}: sum of cell lengths {L:.2f} m, line length {true:.2f} m")
    print(f"=== helpers: {'PASS' if ok else 'UNEXPECTED'}")
    results.append(("helpers", ok, ""))

    print("\nSUMMARY")
    for name, ok, info in results:
        print(f"  [{'OK ' if ok else 'BAD'}] {name} {info.splitlines()[0] if info else ''}")
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    return 0 if all(ok for _, ok, _ in results) else 1


if __name__ == "__main__":
    sys.exit(main())

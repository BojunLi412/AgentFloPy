"""Post-run checks for a MODFLOW 6 GWF model on a DISV grid. Exit code 1 if any check FAILs
([WARN] [INFO] [SKIP] lines never do; SKIP = not checked because an output is missing).

Usage:
  python check_disv.py WS [--gwf gwf] [--tol 1] [--allow-dry]
                          [--ref REFWS [--ref-gwf gwf] [--ref-tol M] [--exclude-r R]]
                          [--thiem Q T R1 R2 [R3 ...]]
                          [--xt3d on|off]

Checks:
  1. mfsim.lst reports Normal termination (prints the ERROR REPORT block if not); the
     geometry checks (2) still run from the input files so the cause is visible
  2. geometry, from the DISV input (works even when MF6 failed):
     - every cell's vertices are CLOCKWISE (shoelace area < 0 with y up)
     - no used vertex lies inside another cell's edge without being listed by that cell
       (a missing hanging node = the two cells are NOT connected: a silent no-flow barrier)
     - every CELL2D (xc, yc) lies inside its cell
     - after the run: MF6 connections (.grb IA/JA) == pairs of cells sharing an edge
  3. worst model-level budget PERCENT DISCREPANCY <= --tol (needs printrecord BUDGET in OC; SKIP without)
  4. no dry cells (|h| >= 1e29, active cells) at any saved time, unless --allow-dry; a dry cell above a wet
     cell of its column (water table in a lower layer) is INFO
  5. XT3D: reports the NPF flag, the grid's worst non-orthogonality angle (centre line vs
     face normal) and K anisotropy. FAIL if K22 != K on a grid with non-axis-aligned faces
     or with ANGLE1 != 0 and XT3D is off (P4); WARN (exit 0) if the angle exceeds 5 deg and
     XT3D is off (P3); FAIL if --xt3d is given and differs from the NPF setting
  6. --ref: heads at every cell centre (each layer) vs a reference model (DIS or DISV,
     interpolated linearly between its cell centres). Cells within --exclude-r of a WEL
     cell centre are skipped. PASS if max |err| <= --ref-tol (default 1 % of the reference
     head range)
  7. --thiem: h(r) - h(r1) at r_i, each the mean of 4 directions (+x, -x, +y, -y) from the
     WEL cell centre, vs |Q|/(2 pi T) ln(r_i/r1); max rel. error <= 5 %. The mean over 4
     directions cancels a linear regional gradient. Prints the well-cell equivalent radius
     r_eq and r_eq/sqrt(cell area).
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import flopy
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tools_disv as T  # noqa: E402


def model_budgets(lst: str):
    out = []
    for blk in re.split(r"\n\s*(?=\S+ BUDGET FOR ENTIRE MODEL)", lst):
        if not blk.lstrip().startswith("VOLUME BUDGET FOR ENTIRE MODEL"):
            continue
        tin = re.findall(r"TOTAL IN =\s*([-+0-9.Ee]+)", blk)
        pdc = re.findall(r"PERCENT DISCREPANCY =\s*([-+0-9.Ee]+)", blk)
        if tin and pdc:
            out.append((abs(float(tin[-1])), float(pdc[-1])))
    return out


def load_input(ws: Path, gwf: str):
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), load_only=["disv", "dis", "npf", "wel"],
                                      verbosity_level=0)
    return sim.get_model(gwf)


class Geo:
    """Minimal VertexGrid-like object from DISV input (vertices, cell2d)."""

    def __init__(self, disv):
        v = disv.vertices.get_data()
        c = disv.cell2d.get_data()
        self.verts = np.c_[v["xv"], v["yv"]].astype(float)
        names = c.dtype.names
        ivn = [n for n in names if n.startswith("icvert")]
        self.iverts = []
        for row in c:
            iv = [int(row[n]) for n in ivn[: int(row["ncvert"])]]
            self.iverts.append(iv)
        self.xcellcenters = np.asarray(c["xc"], float)
        self.ycellcenters = np.asarray(c["yc"], float)
        self.ncpl = len(c)


def npf_xt3d(ws: Path, gwf: str) -> bool:
    nam = (ws / f"{gwf}.nam").read_text(errors="replace")
    m = re.search(r"NPF6\s+(\S+)", nam, re.I)
    f = ws / (m.group(1) if m else f"{gwf}.npf")
    txt = f.read_text(errors="replace")
    opt = re.search(r"BEGIN\s+OPTIONS(.*?)END\s+OPTIONS", txt, re.I | re.S)
    body = "\n".join(l.split("#")[0] for l in (opt.group(1) if opt else "").splitlines())
    return bool(re.search(r"^\s*XT3D\b", body, re.I | re.M))


def wel_cells(model):
    wel = model.get_package("wel")
    if wel is None:
        return []
    out = []
    for kper, spd in sorted(wel.stress_period_data.get_data().items()):
        if spd is None:
            continue
        for rec in spd:
            if rec["q"] != 0:
                out.append((tuple(int(v) for v in rec["cellid"]), float(rec["q"])))
        if out:
            return out
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ws", type=Path)
    ap.add_argument("--gwf", default="gwf")
    ap.add_argument("--tol", type=float, default=1.0)
    ap.add_argument("--allow-dry", action="store_true")
    ap.add_argument("--ref", type=Path)
    ap.add_argument("--ref-gwf", default="gwf")
    ap.add_argument("--ref-tol", type=float)
    ap.add_argument("--exclude-r", type=float, default=0.0)
    ap.add_argument("--thiem", nargs="+", type=float, metavar="Q T R1 R2")
    ap.add_argument("--xt3d", choices=["on", "off"])
    a = ap.parse_args()
    res: list[tuple[str, bool, str]] = []

    # ---- geometry from the input files (runs even if MF6 failed)
    model = load_input(a.ws, a.gwf)
    disv = model.get_package("disv")
    if disv is None:
        print("[FAIL] no DISV package in the model (this checker is for DISV; use check_gwf.py for DIS)")
        return 1
    geo = Geo(disv)
    ar = T.signed_areas(geo)
    nccw = int((ar >= 0).sum())
    res.append(("vertices clockwise", nccw == 0,
                f"{nccw} of {geo.ncpl} cells counter-clockwise/zero area"
                + (" (also the symptom of 1-based vertex numbers passed to flopy)" if nccw else "")))
    used = sorted({v for iv in geo.iverts for v in iv})
    hang = [(c, v) for c, v in T.hanging_vertices(geo) if v in set(used)]
    res.append(("no missing hanging vertices", not hang,
                f"{len(hang)} (cell, vertex) pairs" + (f", first: icell2d {hang[0][0]} misses vertex {hang[0][1]}"
                                                       " -> the cells along that edge are NOT connected" if hang else "")))
    inside = T.centres_inside(geo)
    res.append(("CELL2D centre inside its cell", bool(inside.all()), f"{int((~inside).sum())} outside"))

    sim_lst = (a.ws / "mfsim.lst").read_text(errors="replace") if (a.ws / "mfsim.lst").exists() else ""
    if "Normal termination" not in sim_lst:
        lines = sim_lst.splitlines()
        s = next((i for i, l in enumerate(lines) if "ERROR REPORT" in l.upper()), max(len(lines) - 15, 0))
        print("[FAIL] normal termination\n" + "\n".join(lines[s:s + 15]))
        for name, ok, info in res:
            print(f"[{ok if isinstance(ok, str) else 'WARN' if ok is None else 'PASS' if ok else 'FAIL'}] {name} {info}")
        return 1
    res.insert(0, ("normal termination", True, ""))

    grbf = a.ws / f"{a.gwf}.disv.grb"
    grb = flopy.mf6.utils.MfGrdFile(str(grbf))
    mg = grb.modelgrid
    ncpl, nlay = mg.ncpl, mg.nlay
    ia, ja = grb.ia, grb.ja
    mf = {(n, int(m)) for n in range(ncpl) for m in ja[ia[n] + 1:ia[n + 1]] if int(m) < ncpl and int(m) > n}
    v = np.round(np.asarray(mg.verts, float), 6)
    edges: dict = {}
    for ic, iv in enumerate(mg.iverts):
        iv = [int(k) for k in iv]
        if len(iv) > 1 and iv[0] == iv[-1]:          # closed polygon (Gridgen): drop the repeat
            iv = iv[:-1]
        for p, q in zip(iv, iv[1:] + iv[:1]):
            edges.setdefault(tuple(sorted([tuple(v[p]), tuple(v[q])])), set()).add(ic)
    geo_pairs = {tuple(sorted(c)) for c in edges.values() if len(c) == 2}
    res.append(("MF6 connections == shared edges", mf == geo_pairs,
                f"{len(mf)} MF6 vs {len(geo_pairs)} geometric (layer 1)"))

    lst = (a.ws / f"{a.gwf}.lst").read_text(errors="replace")
    steps = model_budgets(lst)
    if steps:
        big = max(t for t, _ in steps)
        live = [(t, p) for t, p in steps if t > 1e-6 * max(big, 1e-30) and abs(p) / 100.0 * t > 1e-6]
        worst = max(abs(p) for _, p in live) if live else 0.0
        res.append((f"budget |%diff| <= {a.tol}", worst <= a.tol, f"max={worst:.3g}% over {len(live)} steps"))
    else:
        res.append((f"budget |%diff| <= {a.tol}", "SKIP", "no VOLUME BUDGET in .lst: not checked (add OC printrecord BUDGET)"))

    hobj = flopy.utils.HeadFile(str(a.ws / f"{a.gwf}.hds"))
    hall = hobj.get_alldata()
    shape_ok = hall.shape[1:] == (nlay, 1, ncpl)
    res.append(("head array shape (nlay, 1, ncpl)", shape_ok, f"{hall.shape[1:]}"))
    h = T.layer_array(hall[-1])
    # dry cells (HDRY) above a wet cell of their column (same icell2d) are the unsaturated zone above the water
    # table: INFO; a dry cell with no wet cell below it (bottom of the column dry) FAILs unless --allow-dry.
    # Inactive cells (IDOMAIN <= 0) hold HNOFLO and are not dry.
    idm = getattr(grb, "idomain", None)
    act = (np.asarray(idm).reshape(hall.shape[1:]) > 0) if idm is not None else np.ones(hall.shape[1:], bool)
    dry = (np.abs(hall) >= 1e29) & act[None]
    wet = act[None] & ~dry
    wb = np.flip(np.logical_or.accumulate(np.flip(wet, axis=1), axis=1), axis=1)
    wb = np.concatenate([wb[:, 1:], np.zeros_like(wb[:, :1])], axis=1)
    nbad, nabove = int((dry & ~wb).any(axis=0).sum()), int((dry & wb).any(axis=0).sum())
    res.append(("no dry cells below the water table (all times)", nbad == 0 or a.allow_dry,
                f"{nbad} active cells dry with no wet cell below them at some time"
                + (f" ({int((~act).sum())} inactive cells ignored)" if (~act).any() else "")))
    if nabove:
        res.append(("dry cells above the water table", "INFO", f"{nabove} cells lie above a wet cell of their column "
                    "at some time: the water table is in a lower layer there"))

    xt3d = npf_xt3d(a.ws, a.gwf)
    ang, axis_aligned = T.non_orthogonality(mg)[0], T.axis_aligned(mg)
    npf = model.get_package("npf")

    def arr(name):
        try:
            d = getattr(npf, name).get_data()
            return None if d is None else np.asarray(d, float)
        except Exception:
            return None
    k, k22, angle1 = arr("k"), arr("k22"), arr("angle1")
    aniso = k22 is not None and not np.allclose(k22, k if k is not None else k22)
    rotated = angle1 is not None and bool(np.any(np.abs(angle1) > 1e-9))
    need = aniso and (rotated or not axis_aligned)
    info = (f"NPF XT3D={'on' if xt3d else 'off'}; worst non-orthogonality {ang:.1f} deg; "
            f"faces axis-aligned={axis_aligned}; K anisotropic={aniso} rotated={rotated}")
    if need and not xt3d:
        res.append(("XT3D appropriate for the grid", False,
                    info + "  -> anisotropic K on this grid needs XT3D (P4: Voronoi 0.092 m error without it)"))
    elif ang > 5.0 and not xt3d:
        res.append(("XT3D appropriate for the grid", None,
                    info + "  -> non-orthogonal grid without XT3D: heads biased (P3); turn XT3D on or justify"))
    else:
        res.append(("XT3D appropriate for the grid", True, info))
    if a.xt3d:
        res.append((f"XT3D is {a.xt3d} as intended", xt3d == (a.xt3d == "on"), f"NPF XT3D={'on' if xt3d else 'off'}"))

    wells = wel_cells(model)
    xc, yc = T.centres(mg)
    if a.ref is not None:
        rgrb = next(iter(sorted(a.ref.glob(f"{a.ref_gwf}.dis*.grb"))), None)
        if rgrb is None:
            res.append(("reference heads", False, f"no {a.ref_gwf}.dis*.grb in {a.ref}"))
        else:
            rmg = T.grid(str(rgrb))
            rh = T.layer_array(flopy.utils.HeadFile(str(a.ref / f"{a.ref_gwf}.hds")).get_data())
            keep = np.ones(ncpl, bool)
            for cid, _ in wells:
                keep &= np.hypot(xc - xc[cid[-1]], yc - yc[cid[-1]]) >= a.exclude_r - 1e-9
            errs = []
            for k in range(nlay):
                ref_k = np.array([T.interp(rh[k], rmg, x, y) for x, y in zip(xc[keep], yc[keep])])
                errs.append(np.abs(h[k][keep] - ref_k))
            err = np.concatenate(errs)
            rng = float(np.ptp(rh[np.abs(rh) < 1e29]))
            tol = a.ref_tol if a.ref_tol is not None else 0.01 * rng
            res.append((f"heads vs reference (tol {tol:.3g} m)", float(err.max()) <= tol,
                        f"max|err|={err.max():.4g} m, RMSE={np.sqrt(np.mean(err**2)):.4g} m, "
                        f"{keep.sum() * nlay} cells (r >= {a.exclude_r:g} m from wells), ref range {rng:.3g} m"))

    if a.thiem:
        q, t, *radii = a.thiem
        if not wells:
            res.append(("Thiem", False, "no WEL entry with q != 0"))
        else:
            lay, icw = wells[0][0][0], wells[0][0][-1]
            xw, yw = xc[icw], yc[icw]
            hk = h[lay]

            def ring(r):
                return float(np.mean([T.interp(hk, mg, xw + dx * r, yw + dy * r)
                                      for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))]))
            r1 = radii[0]
            h1 = ring(r1)
            worst = 0.0
            for r in radii[1:]:
                sim_d = ring(r) - h1
                ana_d = abs(q) / (2 * np.pi * t) * np.log(r / r1)
                worst = max(worst, abs(sim_d - ana_d) / abs(ana_d))
                print(f"  thiem r={r:g}: h(r)-h(r1) sim={sim_d:.4f} ana={ana_d:.4f}")
            hw = float(hk[icw])
            req = r1 * np.exp(-2 * np.pi * t * (h1 - hw) / abs(q))
            area = abs(ar[icw])
            print(f"  well cell icell2d {icw}: {len(geo.iverts[icw])} vertices, area {area:.4g} m2; "
                  f"head {hw:.4f} = Thiem head at r_eq={req:.3f} m = {req / np.sqrt(area):.3f}*sqrt(area) "
                  f"(square cell: 0.20*dx). NOT the well-bore head.")
            res.append((f"Thiem differences r1={r1:g} m", worst <= 0.05, f"max rel err={worst:.2%}"))

    for name, ok, info in res:
        print(f"[{ok if isinstance(ok, str) else 'WARN' if ok is None else 'PASS' if ok else 'FAIL'}] {name} {info}")
    return 0 if all(ok is not False for _, ok, _ in res) else 1


if __name__ == "__main__":
    sys.exit(main())

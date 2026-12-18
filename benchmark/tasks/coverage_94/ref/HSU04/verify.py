"""HSU04 verification. Usage: python verify.py [grid] [area] [variants] [weak]
depth:    release depth with recharge left as a distributed source (PRT default, no IFLOWFACE) and with top-face recharge:
          only top-face recharge gives a result that does not depend on the release depth (second review).
weak:     where do weak-sink events occur (only in river cells), and does STOP_AT_WEAK_SINK change the capture fraction (no).
grid:     all 30 sets on a 16.67 m grid (x3; the active area and the river cells are those of the 50 m grid).
area:     water balance of the capture zone: particles on a 25 m lattice over the whole valley; captured area x recharge
          against the well discharge (minus river water drawn in), 4 sets.
variants: release just below the water table (local z 0.999) and a tighter exit tolerance.
Results are merged into verify.json."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as m  # noqa: E402

OUTF = HERE / "verify.json"


def save(key, val):
    out = json.loads(OUTF.read_text()) if OUTF.exists() else {}
    out[key] = val
    OUTF.write_text(json.dumps(out, indent=1))


def over_tol(a):
    tol = json.loads((HERE / "tol.json").read_text())
    ref = json.loads((HERE / "answer.json").read_text())
    return {k: abs(a[k] - ref[k]) / (tol[k][1] * (abs(ref[k]) if tol[k][0] == "rel" else 1.0)) for k in ref}


if __name__ == "__main__":
    what = sys.argv[1:] or ["area", "variants"]
    if "grid" in what:
        frac, dd, det = m.run_ensemble(refine=3)
        a = m.statistics(frac, dd)
        save("grid_x3", {"answer": a, "change_over_tol": over_tol(a), "capture_fraction": [float(x) for x in frac],
                         "drawdown_n2_m": [float(x) for x in dd]})
        print("grid x3", a, over_tol(a), flush=True)
    if "variants" in what:
        frac, dd, det = m.run_ensemble(zloc=0.999)
        a = m.statistics(frac, dd)
        save("release_at_local_z_0.999", {"answer": a, "change_over_tol": over_tol(a)})
        print("zloc 0.999", over_tol(a), flush=True)
        frac, dd, det = m.run_ensemble(newton=False)
        a = m.statistics(frac, dd)
        save("standard_formulation_no_newton", {"answer": a, "change_over_tol": over_tol(a)})
        print("no newton", over_tol(a), flush=True)
        frac, dd, det = m.run_ensemble(iflowface=False, zloc=0.5)
        a = m.statistics(frac, dd)
        save("distributed_recharge_release_at_mid_depth", {"answer": a, "change_over_tol": over_tol(a)})
        print("distributed recharge, mid-depth release", over_tol(a), flush=True)
    if "area" in what:
        g = m.geometry()
        lx = np.arange(12.5, m.NCOL * m.D, 25.0)
        ly = np.arange(12.5, m.NROW * m.D, 25.0)
        X, Y = np.meshgrid(lx, ly)
        pts = np.column_stack([X.ravel(), Y.ravel()])
        keep = np.array([g["act"][m.cell_of(g, x, y)] for x, y in pts])
        g2 = dict(g); g2["pts"] = pts[keep]
        rows = []
        sets = m.read_sets()
        for i in (0, 7, 15, 29):
            p = sets[i]
            r = m.simulate(p, g2)
            area = r["n_captured"] * 25.0 * 25.0
            rch = p["rch"] / 1000.0 / m.YEAR
            rows.append({"set": i + 1, "captured_area_m2": area, "recharge_on_captured_area_m3d": area * rch,
                         "well_m3d": m.Q_LS * 86.4, "river_loss_to_aquifer_m3d": r["riv_in"],
                         "ratio": area * rch / (m.Q_LS * 86.4)})
            print(rows[-1], flush=True)
        save("capture_area_water_balance", rows)
    if "weak" in what:
        import tempfile
        import flopy
        g = m.geometry()
        rivcells = {(i, j) for (i, j, s) in g["riv"]}
        e = json.loads((HERE / "ensemble_results.json").read_text())["capture_fraction"]
        nw = nother = nriv = 0
        fr = []
        for p in m.read_sets():
            W = tempfile.mkdtemp(prefix="hsu04w_")
            m.simulate(p, g, keep=W)
            sim = flopy.mf6.MFSimulation.load(sim_ws=W, verbosity_level=0, exe_name=m.MF6)
            prt = sim.get_model("prt")
            prt.oc.track_release = None; prt.oc.track_terminate = None; prt.oc.track_weaksink = True
            sim.write_simulation(silent=True); sim.run_simulation(silent=True)
            t = np.atleast_1d(np.genfromtxt(W + "/prt_all.trk.csv", delimiter=",", names=True))
            for rec in t:
                lay, rem = divmod(int(rec["icell"]) - 1, m.NROW * m.NCOL)
                row, col = divmod(rem, m.NCOL)
                if (lay, row, col) == (1, 19, 42):
                    nw += 1
                elif (row, col) in rivcells and lay == 0:
                    nriv += 1
                else:
                    nother += 1
            prt.oc.track_release = True; prt.oc.track_terminate = True; prt.oc.track_weaksink = None
            prt.prp.stop_at_weak_sink = True
            sim.write_simulation(silent=True); sim.run_simulation(silent=True)
            t = np.genfromtxt(W + "/prt_all.trk.csv", delimiter=",", names=True)
            term = t[t["ireason"] == 3]
            x0, y0 = m.WELL_XY
            inwell = (np.abs(term["x"] - x0) <= 25 + 1e-6) & (np.abs(term["y"] - y0) <= 25 + 1e-6) & (term["ilay"] == 2)
            fr.append(float(inwell.sum() / len(term)))
            import shutil
            shutil.rmtree(W, ignore_errors=True)
        res = {"weak_sink_events_in_well_cell": nw, "in_river_cells": nriv, "elsewhere": nother,
               "max_abs_change_of_capture_fraction_with_STOP_AT_WEAK_SINK": float(np.abs(np.array(fr) - np.array(e)).max())}
        save("weak_sinks", res)
        print(res)
    if "depth" in what:
        rows = {}
        for iface in (True, False):
            for z in (1.0, 0.999, 0.99, 0.9, 0.5):
                frac, dd, det = m.run_ensemble(iflowface=iface, zloc=z)
                a = m.statistics(frac, dd)
                name = f"{'top_face' if iface else 'distributed'}_recharge_local_z_{z}"
                rows[name] = {"answer": a, "change_over_tol": over_tol(a)}
                print(name, round(a["capture_mean"], 4), round(max(over_tol(a).values()), 2), flush=True)
        save("release_depth_against_recharge_assignment", rows)

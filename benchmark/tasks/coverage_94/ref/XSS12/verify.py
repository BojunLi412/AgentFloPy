"""XSS12 verification -> verify.json

A. meshes: the request asks for Voronoi cells of at most about 3 000 m2 on average; the reference uses 620 m2
   (largest triangle 500 m2). Fourteen other Voronoi meshes that meet the requirement (largest triangle 350 to 2 500 m2,
   smallest angle 20 to 30 degrees, random extra nodes with three seeds, a refined band at the wellfield) must agree
   with the reference within tol/2 on every key; three meshes coarser than asked show how far the margin reaches.
B. one independent check per graded key: the same site on a structured grid of square cells (DIS, XT3D, Pollock
   tracking instead of the ternary method of Voronoi cells) at 40, 25 and 20 m, extrapolated to zero cell size;
   and the water balance for the river gain.
C. open choices (Newton, STOP_AT_WEAK_SINK instead of stop zones, river conductance from equal lengths).
D. the data problem: what the uncorrected table does (no cell for W-4 / well dropped / well snapped to the nearest
   cell), and the list of single-change repairs.
Run on a compute node:  drafts/special_sites/sr <scratch> ref/XSS12/verify.py
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import model as M  # noqa: E402
from common import scratch, shifts, clean_binaries, DRAFT  # noqa: E402

TOL = {"median_travel_time_yr": ["rel", 0.06], "fraction_older_50yr": ["abs", 0.012],
       "wellfield_capture_fraction": ["abs", 0.030], "river_net_gain_m3_per_d": ["rel", 0.03]}

MESH_OK = [
    ("tri350", dict(max_area=350.0)), ("tri750", dict(max_area=750.0)), ("tri1000", dict(max_area=1000.0)), ("tri1500", dict(max_area=1500.0)),
    ("tri2000", dict(max_area=2000.0)), ("tri2500", dict(max_area=2500.0)),
    ("tri2500_angle20", dict(max_area=2500.0, angle=20.0)), ("tri2500_angle25", dict(max_area=2500.0, angle=25.0)),
    ("tri1000_angle20", dict(max_area=1000.0, angle=20.0)),
    ("tri2500_seed1", dict(max_area=2500.0, extra_nodes=300, seed=1)), ("tri2500_seed2", dict(max_area=2500.0, extra_nodes=300, seed=2)),
    ("tri1500_seed3", dict(max_area=1500.0, extra_nodes=500, seed=3)),
    ("tri2500_band600", dict(max_area=2500.0, refine_band=600.0)), ("tri1500_band300", dict(max_area=1500.0, refine_band=300.0)),
]
MESH_COARSE = [("tri4000", dict(max_area=4000.0)), ("tri6000", dict(max_area=6000.0)), ("tri4000_band800", dict(max_area=4000.0, refine_band=800.0))]
STRUCT = [("dis40", dict(grid="dis", dis_cell=40.0)), ("dis25", dict(grid="dis", dis_cell=25.0)), ("dis20", dict(grid="dis", dis_cell=20.0))]
OPEN = [("flow_newton", dict(newton=True)), ("stop_at_weak_sink_instead_of_zones", dict(stop="weak")),
        ("river_conductance_equal_lengths", dict(riv_length=False))]
DATA = [("w4_dropped", dict(w4="drop")), ("w4_snapped_to_nearest_cell", dict(w4="nearest"))]


def run(case):
    name, var = case
    try:
        r = M.solve(var, ws=scratch("XSS12", "v_" + name))
        clean_binaries(DRAFT / "scratch" / "XSS12" / ("v_" + name))
        return name, r
    except Exception as e:
        return name, {"FAILED": str(e)[-500:]}


if __name__ == "__main__":
    t0 = time.time()
    ref = json.loads((M.HERE / "answer.json").read_text())
    state = json.loads((M.HERE / "reference_state.json").read_text())
    out = {"reference": ref, "tol": TOL}
    with ProcessPoolExecutor(2) as ex:
        res = dict(ex.map(run, MESH_OK + MESH_COARSE + STRUCT + OPEN + DATA))
    worst = {}
    for group, cases in (("meshes_meeting_the_requirement", MESH_OK), ("meshes_coarser_than_asked", MESH_COARSE),
                         ("structured_alternative", STRUCT), ("open_choices", OPEN), ("uncorrected_data", DATA)):
        out[group], worst[group] = {}, 0.0
        for name, _ in cases:
            r = res[name]
            if "FAILED" in r:
                out[group][name] = r
                print(group, name, "FAILED", r["FAILED"][-200:])
                continue
            keys = {k: r[k] for k in TOL}
            s = {k: v["ratio"] for k, v in shifts(ref, keys, TOL).items()}
            out[group][name] = {"answers": keys, "shift_over_tol": s,
                                "diag": {k: r[k] for k in ("_ncpl", "_cell_area_mean_max", "_n_well_river_lake_other", "_status_counts",
                                                           "_river_loss_m3_per_d", "_q_lake", "_t_gwf", "_t_prt", "_budget_error_pct")}}
            worst[group] = max(worst[group], max(s.values()))
            print(group, name, {k: round(v, 4) for k, v in keys.items()}, {k: round(v, 2) for k, v in s.items()},
                  "cells", r["_ncpl"], "mean area", round(r["_cell_area_mean_max"][0]), flush=True)
    out["worst_shift_over_tol"] = worst
    # spread of every key over the meshes that meet the requirement (reference included)
    vals = {k: [ref[k]] + [out["meshes_meeting_the_requirement"][n]["answers"][k] for n, _ in MESH_OK] for k in TOL}
    out["mesh_spread"] = {k: {"min": min(v), "max": max(v), "n": len(v)} for k, v in vals.items()}
    # independent checks
    chk = {}
    s = out["structured_alternative"]
    h = np.array([40.0, 25.0, 20.0])
    for k in TOL:
        y = np.array([s[n]["answers"][k] for n in ("dis40", "dis25", "dis20")])
        a, b = np.polyfit(h, y, 1)                       # linear in the cell size
        chk.setdefault("structured_grid_extrapolated_to_zero_cell_size", {})[k] = {
            "dis40": y[0], "dis25": y[1], "dis20": y[2], "extrapolated": float(b), "reference": ref[k],
            "shift_over_tol": float(abs(b - ref[k]) / (TOL[k][1] * (abs(ref[k]) if TOL[k][0] == "rel" else 1.0)))}
    rech = state["_q_rch"]
    chk["water_balance_m3_per_d"] = {"recharge": rech, "wells": -state["_q_well"], "lake": -state["_q_lake"],
                                     "river_net_gain": ref["river_net_gain_m3_per_d"],
                                     "recharge_minus_wells_minus_lake": rech + state["_q_well"] + state["_q_lake"],
                                     "budget_error_pct": state["_budget_error_pct"]}
    chk["captured_recharge_vs_pumping_m3_per_d"] = {
        "captured_points_x_1ha_x_recharge": ref["wellfield_capture_fraction"] * 1538 * 1.0e4 * M.RECH_MM_YR / 1000 / M.YEAR,
        "pumping": -state["_q_well"], "river_loss": state["_river_loss_m3_per_d"],
        "note": "pumping minus captured recharge is river (and lake) water drawn in by the wells; it cannot exceed the river loss"}
    out["independent_checks"] = chk
    # the data problem
    d = M.read_inputs()
    w4 = [w for w in d["wells"] if w["id"] == "W-4"][0]
    from shapely.geometry import Point, Polygon
    poly = Polygon(d["outline"])
    out["data_problem"] = {
        "as_given": {"x": w4["x"], "y": w4["y"], "inside_basin": bool(poly.contains(Point(w4["x"], w4["y"]))),
                     "distance_to_basin_m": float(poly.distance(Point(w4["x"], w4["y"]))),
                     "effect": "no model cell contains the point: a point-in-cell search returns nothing (no run)"},
        "single_change_repairs": {
            "interchange x and y (3320, 1710)": "the reference; W-4 then lies on the stated line, 250 m from W-3 and from W-5, 260 m south of the river",
            "place W-4 by the stated geometry (line, 250 m spacing)": "gives the same point (3320, 1710)",
            "leave W-4 out": "contradicts the request (five wells pump); shift/tol %s" % {k: round(v, 2) for k, v in out["uncorrected_data"]["w4_dropped"]["shift_over_tol"].items()},
            "snap W-4 to the nearest model cell (north edge of the basin)": "contradicts the stated line on the south bank; shift/tol %s" % {k: round(v, 2) for k, v in out["uncorrected_data"]["w4_snapped_to_nearest_cell"]["shift_over_tol"].items()},
            "enlarge the model to include the point": "contradicts the outline file",
        }}
    out["wall_s"] = time.time() - t0
    (M.HERE / "verify.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out["mesh_spread"], indent=1), json.dumps(chk, indent=1, default=float))
    ok = worst["meshes_meeting_the_requirement"] < 0.5 and worst["open_choices"] < 0.5 and worst["uncorrected_data"] > 1.0
    print("worst shift/tol:", worst, "-> OK" if ok else "-> CHECK", f"({out['wall_s']:.0f} s)")

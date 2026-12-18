"""HSS06 verification -> verify.json.
1. Grid refinement: both grids refined 3 x in all three directions (parent 20 m, child 4 m, 9 and 27 layers).
2. Independent check of every key: one uniform 12 m grid over the whole valley (no exchange, no ghost nodes; the trench
   inflow then comes from the CHD record alone, the reservoir seepage from one GHB package), plus the water balance
   reservoir seepage = trench north + trench south.
3. Spread over what the text leaves open: ghost nodes from flopy's Lgr utility (parent layer 1 only), explicit ghost
   nodes, no ghost nodes, default IMS closure.
4. States of the reference run.
Run:  python verify.py   (about 20 s)"""
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import model as M
import common as C

t0 = time.time()
ws = C.scratch("HSS06", "verify")
ref = M.solve({}, ws); info = ref.pop("_info")
out = {"reference": ref, "tol": M.TOL}


def cmp(name, v, note):
    a = M.solve(v, ws); i = a.pop("_info")
    s = C.shifts(ref, a, M.TOL)
    worst = max(x["ratio"] for x in s.values())
    print(f"{name:22s} max shift/tol = {worst:.2f}  " + " ".join(f"{x['value']:.3f}" for x in s.values()))
    return {"note": note, "answer": a, "shift_over_tol": {k: round(x["ratio"], 3) for k, x in s.items()},
            "max_shift_over_tol": round(worst, 3), "mf6_s": round(i["mf6_s"], 2), "balance_L_per_min": i["balance_L_per_min"]}


out["refinement_f3"] = cmp("refined 3x", {"f": 3}, "both grids refined 3 x in x, y and z (parent 20 m / 9 layers, child 4 m / 27 layers)")
out["independent_single_grid"] = cmp("single 12 m grid", {"single": 1}, "one uniform 12 m, 9-layer grid over the whole valley; no exchange, CHD record complete")
out["independent_single_grid_f3"] = cmp("single 4 m grid", {"single": 1, "f": 3}, "one uniform 4 m, 27-layer grid (the converged answer without any exchange)")
out["open_choices"] = {
    "ghost_nodes_from_flopy_Lgr": cmp("Lgr ghost nodes", {"lgr": 1}, "exchange and ghost nodes from flopy 3.11.0 Lgr (corrections only for parent layer 1)"),
    "ghost_nodes_explicit": cmp("explicit GNC", {"gnc_explicit": 1}, "EXPLICIT option of the GNC file"),
    "no_ghost_nodes": cmp("no GNC", {"no_gnc": 1}, "exchange without ghost nodes"),
    "default_ims_closure": cmp("looser IMS", {"dvclose": 1e-6, "rclose": 1e-3}, "outer_dvclose 1e-6 m, rclose 1e-3 m3/d"),
}
out["water_balance"] = {"reservoir_minus_trench_L_per_min": info["balance_L_per_min"],
                        "note": "steady state, only two boundaries: reservoir seepage must equal trench north + south"}
out["states"] = {k: info[k] for k in info if k.endswith(("hmin", "hmax", "discrepancy", "of_toe")) or k.startswith(("min_net", "n_", "cell_", "chd_"))}
out["states"]["note"] = ("all layers confined by design; heads lie between the trench level 97.0 and the reservoir level 118.0; "
                         "every trench cell gains water; the top-layer head on the valley floor downstream of the toe is the trench level; "
                         "heads above 100 m occur only under the reservoir, under the dam and in the abutments")
assert 97.0 - 1e-6 <= min(info["parent_hmin"], info["child_hmin"]) and max(info["parent_hmax"], info["child_hmax"]) < 118.0
assert info["min_net_inflow_of_a_trench_cell_m3_per_d"] > 0 and abs(info["balance_L_per_min"]) < 1e-3
assert out["refinement_f3"]["max_shift_over_tol"] < 0.5 and out["independent_single_grid"]["max_shift_over_tol"] < 0.5
assert all(x["max_shift_over_tol"] < 0.5 for x in out["open_choices"].values())
out["seconds"] = round(time.time() - t0, 1)
(Path(__file__).resolve().parent / "verify.json").write_text(json.dumps(out, indent=1, default=str))
C.clean_binaries(ws)
print("verify.json written,", out["seconds"], "s")

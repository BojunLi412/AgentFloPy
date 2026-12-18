"""XSS10 verification -> verify.json.   sr <scratch dir> ref/XSS10/verify.py
 A  time-step refinement (all maximum steps and the first step halved, quartered)
 B  refinement of the child grid (9 x 9 child cells per valley cell; four child layers per valley layer)
 C  independent check of every key: a hand-assembled conductance network of the same two grids (no MF6, no Lgr);
    budget of the listing files
 D  spread over what the request leaves open (< tol/2)
 E  proof that PZ-A cannot fall below 280.0 m: steady state with the complete curtain at reservoir level 300.0 m
"""
import json, re, sys, time
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/XSS10")
from pathlib import Path
import numpy as np
import flopy
from common import REF, DRAFT, shifts, clean_binaries
import model, independent_fd

K, TOL = model.KEYS, model.TOL
out = {}
t0 = time.time()
ref = model.solve({"name": "v_ref"})
wall_all = time.time() - t0
out["reference"] = {k: ref[k] for k in K}
ws = Path(ref["_ws"])
rr = {"wall_s_mf6": ref["_wall_s"], "wall_s_workflow": wall_all, "nstep": ref["_nstep"],
      "day_of_pzb_peak": ref["_day_pzb_peak"], "pza_min_up_to_day_52": ref["_pza_min_to_day52"],
      "pza_day_40_44_47_52": [ref["_pza_day40"], ref["_pza_day44"], ref["_pza_day47"], ref["_pza_day52"]],
      "pzb_before_day50": [ref["_pzb_before"], ref["_pzb_day50"]],
      "gallery_before_day40_peak_flood_L_per_min": [ref["_gallery_before"], ref["_gallery_day40"], ref["_gallery_peak_flood"]]}
for nm in ("valley", "dam"):
    lst = (ws / f"{nm}.lst").read_text()
    rr[f"max_abs_budget_discrepancy_percent_{nm}"] = max(abs(float(x)) for x in re.findall(r"PERCENT DISCREPANCY =\s+(-?\d+\.\d+)", lst))
    h = flopy.utils.HeadFile(ws / f"{nm}.hds").get_alldata()
    h = h[h < 1e29]
    rr[f"head_range_{nm}_m"] = [float(h.min()), float(h.max())]
sl = (ws / "mfsim.lst").read_text()
rr["failed_steps_retried_by_ats"] = sl.count("will be retried")
# gallery inflow at the end of day 50 from the listing budget of the child (rate of the DRN package)
out["reference_run"] = rr
ser = [h for d, h in ref["_pza_series"]]
out["E_infeasibility"] = {"target_m": model.TARGET_A, "pza_series_day_head": ref["_pza_series"],
                          "pza_never_rises_between_saved_days": bool(all(b <= a + 1e-6 for a, b in zip(ser[:-1], ser[1:])))}


def cmp(name, variant, group):
    a = model.solve({**variant, "name": "v_" + name})
    s = shifts(ref, a, TOL)
    rat = {k: s[k]["ratio"] for k in K}
    out.setdefault(group, {})[name] = {"variant": {k: str(v) for k, v in variant.items()}, "values": {k: a[k] for k in K},
                                       "shift_over_tol": rat, "nstep": a["_nstep"], "wall_s": a["_wall_s"],
                                       "max_shift_over_tol": max(v for v in rat.values() if v is not None)}
    print(group, name, {k: (None if v is None else round(v, 3)) for k, v in rat.items()}, f"{a['_wall_s']:.0f}s", flush=True)
    return a


cmp("steps_halved", {"dtmax_scale": 0.5, "dt0_s": 300.0}, "A_time_step")
cmp("steps_quartered", {"dtmax_scale": 0.25, "dt0_s": 150.0}, "A_time_step")
cmp("child_layers_4_per_valley_layer", {"ncppl": (4, 4, 4)}, "B_grid")
cmp("child_9x9_per_valley_cell", {"ncpp": 9}, "B_grid")
cmp("equal_steps_no_ats", {"ats": False}, "D_open_choices")
cmp("first_step_60s", {"dt0_s": 60.0}, "D_open_choices")
cmp("time_series_LINEAR", {"ts_method": "linear"}, "D_open_choices")
cmp("no_ghost_nodes", {"gnc": False}, "D_open_choices")
cmp("grout_K33_left_as_rock", {"tvk": "k_k22"}, "D_open_choices")
cmp("absolute_K22_K33_arrays_and_tvk", {"tvk": "abs_arrays"}, "D_open_choices")
cmp("periods_only_at_panel_days_values_interpolated", {"work_days": [0, 5, 10, 15, 20, 26, 31, 36, 43, 52]}, "D_open_choices")
cmp("tight_solver", {"ims": {"outer_dvclose": 1e-8, "inner_dvclose": 1e-9, "rcloserecord": [1e-10, "strict"]}}, "D_open_choices")

# E: steady state with the complete curtain, reservoir 300.0 m (the lowest level of the record)
E = out["E_infeasibility"]
for nm, v in (("reference_grid", {}), ("child_9x9", {"ncpp": 9}), ("child_layers_4", {"ncppl": (4, 4, 4)})):
    a = model.solve({**v, "steady_only": "full", "name": "v_steady_" + nm})
    E[f"steady_complete_curtain_pza_{nm}_m"] = a["_pza"]
fd = independent_fd.run()
E["steady_complete_curtain_pza_independent_network_m"] = fd["pza_head_day45_m"]
E["lowest_of_all_m"] = min(v for k, v in E.items() if k.startswith("steady_complete"))
E["margin_m"] = E["lowest_of_all_m"] - model.TARGET_A
E["margin_over_head_tolerance"] = E["margin_m"] / TOL["pza_head_day45_m"][1]
s = shifts(ref, fd, TOL)
out["C_independent"] = {"conductance_network": {k: fd[k] for k in K}, "shift_over_tol": {k: s[k]["ratio"] for k in K},
                        "network_extras": {k: v for k, v in fd.items() if k.startswith("_")}}
out["worst"] = {g: max(v["max_shift_over_tol"] for v in out[g].values()) for g in ("A_time_step", "B_grid", "D_open_choices")}
out["worst"]["C_network"] = max(v for v in out["C_independent"]["shift_over_tol"].values() if v is not None)
(REF / "XSS10" / "verify.json").write_text(json.dumps(out, indent=1, default=float))
print(json.dumps(out["worst"], indent=1), json.dumps(out["C_independent"], indent=1), json.dumps({k: v for k, v in E.items() if k != "pza_series_day_head"}, indent=1))
clean_binaries(DRAFT / "scratch" / "XSS10")

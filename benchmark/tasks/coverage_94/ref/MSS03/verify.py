"""MSS03 verification: an independent particle tracker (pollock_check.py), refinement in plan and in depth, the water
balance, and the spread over what the text leaves open.  Writes verify.json.
    drafts/special_sites/sr <this folder> <this folder>/verify.py"""
import sys, json, time
import numpy as np
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/MSS03")
import model, pollock_check
from common import scratch, clean_binaries, REF, DRAFT

TOL = {k: ["rel", 0.04] for k in model.KEYS}
K = model.KEYS
out = {"tol": TOL}
t0 = time.time()
ref = model.solve(dict(return_arrays=True), ws=scratch("MSS03", "v_ref"))
out["reference"] = {k: ref[k] for k in K}
out["reference_state"] = {k: v for k, v in ref.items() if k.startswith("_") and k not in ("_tt", "_dest", "_ws", "_geo")}


def cmp(name, a, group):
    d = {}
    for k in K:
        if a[k] is None:
            d[k] = {"value": None, "diff_over_tol": float("inf")}
        else:
            d[k] = {"value": a[k], "rel_diff": a[k] / ref[k] - 1, "diff_over_tol": abs(a[k] / ref[k] - 1) / TOL[k][1]}
    d["max_diff_over_tol"] = max(x["diff_over_tol"] for x in d.values())
    for kk in ("_n_well", "_n_brook", "_n_other", "_status_counts"):
        if kk in a:
            d[kk] = a[kk]
    out.setdefault(group, {})[name] = d
    print(f"[{group}] {name}: " + ", ".join(f"{a[k]:.3f} ({d[k]['diff_over_tol']:.2f} tol)" if a[k] is not None else "None" for k in K), flush=True)
    return d


# ---- 1. independent tracker on the flow field of the reference GWF run
tt, dest = pollock_check.track(ref["_ws"], ref["_geo"], model.P)
na = [n for n, (x, y, i, j) in enumerate(ref["_geo"]["rel"]) if (x, y) == model.P["site_a"]][0]
ind = {K[0]: float(np.median(tt[dest == 1])), K[1]: float(np.median(tt[dest == 2])), K[2]: float(tt[na])}
d = cmp("python_pollock_tracker", ind, "independent")
dd = np.abs(tt - ref["_tt"])
d.update({"destinations_that_differ": int((dest != ref["_dest"]).sum()), "n_well": int((dest == 1).sum()),
          "n_brook": int((dest == 2).sum()), "max_abs_diff_single_particle_yr": float(np.nanmax(dd)),
          "share_of_particles_within_1pct": float(np.mean(dd <= 0.01 * np.maximum(ref["_tt"], 1.0)))})

# ---- 2. refinement (grid and layers are prescribed in the text; release points stay the same 1,504 points)
fine_layers = [(47.5, 0), (43.75, 0), (40.0, 0), (37.5, 1), (35.0, 1), (30.0, 2), (25.0, 2), (20.0, 2), (15.0, 2)]
sand_split = [(47.5, 0), (43.75, 0), (40.0, 0), (35.0, 1), (15.0, 2)]
cmp("cells_16.7m", model.solve(dict(refine=3), ws=scratch("MSS03", "v_r")), "refinement")
cmp("9_layers", model.solve(dict(layering=fine_layers), ws=scratch("MSS03", "v_r")), "refinement")
cmp("sand_in_3_layers_only", model.solve(dict(layering=sand_split), ws=scratch("MSS03", "v_r")), "refinement")
cmp("cells_16.7m_and_9_layers", model.solve(dict(refine=3, layering=fine_layers), ws=scratch("MSS03", "v_r")), "refinement")

# ---- 3. water balance of the flow model
out["balance"] = {"recharge_m3d": ref["_recharge_m3d"], "recharge_on_the_32_brook_cells_m3d_not_counted_by_mf6":
                  32 * 2500.0 * 0.25 / model.YEAR, "well_m3d": ref["_well_m3d"], "brook_m3d": ref["_brook_outflow_m3d"],
                  "mf6_percent_discrepancy": ref["_budget_pct"]}
assert abs(ref["_recharge_m3d"] - 32 * 2500.0 * 0.25 / model.YEAR - ref["_well_m3d"] - ref["_brook_outflow_m3d"]) < 0.01

# ---- 4. spread over what the text leaves open (must stay below tol/2)
open_choices = {
    "NEWTON": dict(newton=True),
    "VARIABLECV": dict(cvoptions="VARIABLECV"),
    "VARIABLECV_DEWATERED": dict(cvoptions="VARIABLECV DEWATERED"),
    "default_IMS_closure": dict(ims_default=True),
    "release_absolute_z_above_water_table": dict(release_abs_z_above_water_table=True),
    "no_EXTEND_TRACKING_but_period_of_1000_years": dict(extend=False, perlen_d=365250.0),
    "EXTEND_TRACKING_with_10_time_steps": dict(nstp=10, perlen_d=3652.5),
    "STOP_AT_WEAK_SINK": dict(stop_at_weak_sink=True),
    "brook_with_IFLOWFACE_top_entry_time": dict(brook_iflowface=True),
}
for nm, v in open_choices.items():
    a = model.solve(v, ws=scratch("MSS03", "v_open"))
    d = cmp(nm, a, "open_choices")
    d["median_by_termination_time_well_brook"] = a["_median_by_termination_time_well_brook"]
out["open_choices_max_diff_over_tol"] = max(d["max_diff_over_tol"] for d in out["open_choices"].values())

# ---- 5. IMS presets as a solver might leave them (not modelling choices; shown to stay inside the tolerance)
for nm, kw in {"flopy_default_arguments": dict(), "SIMPLE_preset": dict(complexity="SIMPLE"),
               "MODERATE_preset": dict(complexity="MODERATE"), "COMPLEX_preset": dict(complexity="COMPLEX"),
               "SIMPLE_preset_BICGSTAB": dict(complexity="SIMPLE", linear_acceleration="BICGSTAB")}.items():
    a = model.solve(dict(ims_kwargs=kw), ws=scratch("MSS03", "v_open"))
    cmp(nm, a, "solver_presets")
out["solver_presets_max_diff_over_tol"] = max(d["max_diff_over_tol"] for d in out["solver_presets"].values())
out["reference_median_by_termination_time_well_brook"] = ref["_median_by_termination_time_well_brook"]
out["wall_s"] = time.time() - t0
(REF / "MSS03" / "verify.json").write_text(json.dumps(out, indent=1, default=float))
clean_binaries(DRAFT / "scratch" / "MSS03" / "v_ref", DRAFT / "scratch" / "MSS03" / "v_r", DRAFT / "scratch" / "MSS03" / "v_open")
print("done", round(out["wall_s"]), "s")

"""MSS02 verification: refinement, an independent finite-element solution (fem_check.py), the balance and the spread
over what the text leaves open.  Writes verify.json.  Run on a compute node:
    drafts/special_sites/sr <this folder> <this folder>/verify.py"""
import sys, json, time
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/MSS02")
import model, fem_check
from common import scratch, clean_binaries, REF, DRAFT

TOL = {"seepage_gpm_per_100ft": ["rel", 0.03], "uplift_head_p1_ft": ["abs", 0.3], "uplift_force_kip_per_ft": ["rel", 0.025]}
K = model.KEYS
out = {"tol": TOL}
t0 = time.time()
ref = model.solve(ws=scratch("MSS02", "v_ref"))
out["reference"] = {k: ref[k] for k in K}
out["reference_state"] = {k: v for k, v in ref.items() if k.startswith("_") and k != "_base_heads"}
out["reference_state"]["base_heads_first_last"] = [ref["_base_heads"][0], ref["_base_heads"][-1]]


def tolabs(k):
    kind, val = TOL[k]
    return abs(ref[k]) * val if kind == "rel" else val


def cmp(name, a, group):
    d = {k: {"value": a[k], "diff": a[k] - ref[k], "diff_over_tol": abs(a[k] - ref[k]) / tolabs(k)} for k in K}
    d["max_diff_over_tol"] = max(x["diff_over_tol"] for x in d.values())
    out.setdefault(group, {})[name] = d
    print(f"[{group}] {name}: " + ", ".join(f"{a[k]:.4f} ({d[k]['diff_over_tol']:.2f} tol)" for k in K), flush=True)
    return d


# ---- 1. independent finite-element solution (river levels on the bed surface)
for d_ in (1.0, 0.5, 0.25):
    f = fem_check.fem(d_)
    cmp(f"fem_node_spacing_{d_}ft", f, "independent_fem")
    out["independent_fem"][f"fem_node_spacing_{d_}ft"]["q_out_gpm_per_100ft"] = f["_q_out_gpm_per_100ft"]

# ---- 2. grid refinement of the MF6 model (the 0.5 ft grid is prescribed in the text)
a = model.solve(dict(params=dict(d=1.0)), ws=scratch("MSS02", "v_coarse"))
cmp("cells_1ft", a, "refinement")
# 589,000 cells with XT3D: about 5 to 15 minutes; closure 1e-6 ft / 1e-4 ft3/d is ample for this comparison
a = model.solve(dict(refine=2, ims_kwargs=dict(outer_dvclose=1e-6, inner_dvclose=1e-6, rcloserecord=1e-4,
                                               outer_maximum=500, inner_maximum=500, linear_acceleration="BICGSTAB")),
                ws=scratch("MSS02", "v_refine2"))
cmp("cells_0.25ft", a, "refinement")["mf6_s"] = a["_mf6_s"]

# ---- 3. balance of the graded flux
out["balance"] = {"inflow_through_upstream_bed_ft3_per_d_per_ft": ref["_q_in_ft3_per_d_per_ft"],
                  "outflow_through_downstream_bed_ft3_per_d_per_ft": ref["_q_out_ft3_per_d_per_ft"],
                  "through_pile": ref["_q_through_pile"], "below_pile": ref["_q_below_pile"],
                  "mf6_percent_discrepancy": ref["_budget_pct"]}

# ---- 4. spread over what the text leaves open (must stay below tol/2)
open_choices = {
    "river_level_on_bed_surface_GHB_half_cell": dict(bed_ghb=True),
    "row_width_100ft": dict(delc=100.0),
    "K22_given_equal_K": dict(k22=True),
    "closure_1e-5ft_1e-3ft3d": dict(ims_kwargs=dict(outer_dvclose=1e-5, inner_dvclose=1e-5, rcloserecord=1e-3,
                                                    outer_maximum=500, inner_maximum=500, linear_acceleration="BICGSTAB")),
}
for nm, v in open_choices.items():
    a = model.solve(v, ws=scratch("MSS02", "v_open"))
    cmp(nm, a, "open_choices")["budget_pct"] = a["_budget_pct"]
out["open_choices_max_diff_over_tol"] = max(d["max_diff_over_tol"] for d in out["open_choices"].values())

# ---- 5. solver settings (the text asks for a water balance within 0.1 %): what the IMS presets do on this model
presets = {
    "SIMPLE_preset_CG": dict(complexity="SIMPLE"),
    "SIMPLE_preset_BICGSTAB_default_iteration_limits": dict(complexity="SIMPLE", linear_acceleration="BICGSTAB"),
    "SIMPLE_preset_BICGSTAB_200x200_iterations": dict(complexity="SIMPLE", linear_acceleration="BICGSTAB",
                                                      outer_maximum=200, inner_maximum=200),
    "MODERATE_preset": dict(complexity="MODERATE"),
    "COMPLEX_preset": dict(complexity="COMPLEX"),
    "XT3D_RHS_with_reference_closure": None,
}
out["solver_settings"] = {}
for nm, kw in presets.items():
    try:
        a = model.solve(dict(ims_kwargs=kw) if kw is not None else dict(xt3d_rhs=True), ws=scratch("MSS02", "v_open"))
        d = {k: {"value": a[k], "diff_over_tol": abs(a[k] - ref[k]) / tolabs(k)} for k in K}
        d.update(budget_pct=a["_budget_pct"], ends="normal termination",
                 max_diff_over_tol=max(x["diff_over_tol"] for x in d.values()))
        print(f"[solver] {nm}: " + ", ".join(f"{a[k]:.4f}" for k in K) + f" budget {a['_budget_pct']} %", flush=True)
    except Exception as e:
        msg = [ln.strip() for ln in str(e).splitlines() if "ASYMMETRIC" in ln or "convergence failure" in ln]
        d = {"ends": "MF6 stops with an error: " + (msg[0] if msg else "see listing")}
        print(f"[solver] {nm}: stops with an error: {msg[:1]}", flush=True)
    out["solver_settings"][nm] = d
out["wall_s"] = time.time() - t0
(REF / "MSS02" / "verify.json").write_text(json.dumps(out, indent=1, default=float))
clean_binaries(DRAFT / "scratch" / "MSS02")
print("done", round(out["wall_s"]), "s")

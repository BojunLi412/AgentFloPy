"""MSS01 verification: refinement, an independent (explicit) formulation of the perched leakage, balances, and the
spread over what the text leaves open.  Writes verify.json.  Run on a compute node:
    drafts/special_sites/sr <this folder> <this folder>/verify.py"""
import sys, json, time
import numpy as np
import flopy
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/MSS01")
import model
from common import scratch, clean_binaries, REF, DRAFT

TOL = {"water_table_upper_sand_at_house_m": ["abs", 0.05], "water_level_pit_centre_m": ["abs", 0.35],
       "leakage_through_silt_L_per_s": ["rel", 0.02]}
K = model.KEYS
out = {"tol": TOL}
t0 = time.time()
ref = model.solve(ws=scratch("MSS01", "v_ref"))
out["reference"] = {k: ref[k] for k in K}
out["reference_state"] = {k: ref[k] for k in ref if k.startswith("_") and k not in ("_h", "_ws")}


def tolabs(k):
    kind, val = TOL[k]
    return abs(ref[k]) * val if kind == "rel" else val


def cmp(name, a, group):
    d = {k: {"value": a[k], "diff": a[k] - ref[k], "diff_over_tol": abs(a[k] - ref[k]) / tolabs(k)} for k in K}
    d["max_diff_over_tol"] = max(x["diff_over_tol"] for x in d.values() if isinstance(x, dict))
    out.setdefault(group, {})[name] = d
    print(f"[{group}] {name}: " + ", ".join(f"{k.split('_')[0]}..={a[k]:.4f} ({d[k]['diff_over_tol']:.2f} tol)" for k in K), flush=True)


# ---- 1. grid refinement (the 5 m grid is prescribed in the text; this shows how far it is from grid convergence)
for rf in (2, 3):
    a = model.solve(dict(refine=rf), ws=scratch("MSS01", f"v_refine{rf}"))
    cmp(f"cells_{5.0 / rf:.3g}m", a, "refinement")
    out["refinement"][f"cells_{5.0 / rf:.3g}m"]["mf6_s"] = a["_mf6_s"]

# ---- 2. independent formulation: no PERCHED option; where the lower sand is below the base of the silt the direct
#         silt-to-lower-sand connection is cut (vertical barrier, HYDCHR 0), the silt drains to its own base through a
#         drain with the same vertical conductance, and the drained water is injected into the lower sand cell below.
elev, kv = model.P["elev"], [model.P["kv_sand"], model.P["kv_silt"], model.P["kv_low"], model.P["kv_low"]]
A = model.P["dx"] ** 2
cv = A / (0.5 * (elev[1] - elev[2]) / kv[1] + 0.5 * (elev[2] - elev[3]) / kv[2])     # MF6 vertical conductance L2-L3
Z, inj, hist = None, None, []
a = model.solve(dict(perched=False, return_arrays=True), ws=scratch("MSS01", "v_alt"))
for it in range(12):
    Znew = a["_h"][2] < elev[2]
    if Z is not None:
        drn = flopy.utils.CellBudgetFile(a["_ws"] + "/pit.cbc", precision="double").get_data(text="DRN")[0]
        injnew = np.zeros_like(a["_h"][2])
        nrow, ncol = injnew.shape
        for node, q in zip(drn["node"] - 1, drn["q"]):
            i, j = divmod(node - nrow * ncol, ncol)
            injnew[i, j] = -q
        dinj = float(np.abs(injnew - (inj if inj is not None else 0)).sum())
        dz = int((Znew != Z).sum())
        hist.append({"iter": it, "cells_in_zone": int(Z.sum()), "zone_changes": dz, "sum_abs_change_injection_m3s": dinj,
                     **{k: a[k] for k in K}})
        print(hist[-1], flush=True)
        if dz == 0 and dinj < 1e-9 and it > 1:
            break
        inj = injnew
        # keep the injection only where the cell stays in the zone
    Z = Znew
    cells = list(zip(*np.where(Z)))

    def extra(gwf, info, cells=cells, inj=inj):
        flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=[((1, int(i), int(j)), elev[2], cv) for i, j in cells])
        if inj is not None:
            w = [((2, int(i), int(j)), float(inj[i, j])) for i, j in cells if inj[i, j] != 0.0]
            if w:
                flopy.mf6.ModflowGwfwel(gwf, stress_period_data=w, pname="inject")
    xh = [((1, int(i), int(j)), (2, int(i), int(j)), 0.0) for i, j in cells]
    a = model.solve(dict(perched=False, wel=False, extra=extra, extra_hfb=xh, return_arrays=True),
                    ws=scratch("MSS01", "v_alt"))
# the explicit run has the silt outflow in the drains; its total leakage is drain flow + remaining direct flow
drn = flopy.utils.CellBudgetFile(a["_ws"] + "/pit.cbc", precision="double").get_data(text="DRN")[0]
alt = {k: a[k] for k in K}
alt["leakage_through_silt_L_per_s"] = a["leakage_through_silt_L_per_s"] + float(-drn["q"].sum()) * 1000.0
alt_chk = {"chd_in_upper_sand_Lps": a["_chd_in_Lps_by_layer"][0]}
cmp("explicit_drain_barrier_injection", alt, "independent")
out["independent"]["explicit_drain_barrier_injection"]["iterations"] = hist
out["independent"]["explicit_drain_barrier_injection"]["check"] = alt_chk

# ---- 3. balances of the graded flux (reference run)
out["balance"] = {
    "leakage_from_FLOW_JA_FACE_Lps": ref["leakage_through_silt_L_per_s"],
    "net_inflow_across_upper_sand_edges_Lps": ref["_chd_in_Lps_by_layer"][0],
    "pumped_Lps": ref["_pumped_Lps"], "sum_of_all_fixed_head_inflow_Lps": sum(ref["_chd_in_Lps_by_layer"]),
    "mf6_percent_discrepancy": ref["_budget_pct"]}

# ---- 4. spread over what the text leaves open (must stay below tol/2)
open_choices = {
    "silt_convertible": dict(icelltype=[1, 1, 1, 1]),
    "WEL_instead_of_MAW": dict(wel=True),
    "model_in_days": dict(time_factor=86400.0),
    "default_IMS_closure_seconds": dict(ims_default=True),
    "default_IMS_closure_days": dict(ims_default=True, time_factor=86400.0),
    "VARIABLECV_DEWATERED": dict(cvoptions="VARIABLECV DEWATERED"),
    "VARIABLECV": dict(cvoptions="VARIABLECV"),
    "hydchr_1e-15": dict(hydchr=1e-15),
    "inside_block_inactive": dict(inside_inactive=True),
    "strt_all_-1.5": dict(strt=-1.5),
    "strt_all_0": dict(strt=0.0),
    "strt_upper_-1.5_rest_-6.5": dict(strt=[-1.5, -6.5, -6.5, -6.5]),
}
for nm, v in open_choices.items():
    try:
        a = model.solve(v, ws=scratch("MSS01", "v_open"))
        cmp(nm, a, "open_choices")
        out["open_choices"][nm]["dry_outside_ring"] = a["_ndry_outside_ring"]
    except Exception as e:
        out.setdefault("open_choices", {})[nm] = {"failed": str(e)[-300:]}
        print(nm, "FAILED", str(e)[-300:], flush=True)
out["open_choices_max_diff_over_tol"] = max(d["max_diff_over_tol"] for d in out["open_choices"].values() if "max_diff_over_tol" in d)

# ---- 5. IMS presets as a solver might leave them (not modelling choices; shown to stay inside the tolerance)
for nm, kw in {"flopy_default_arguments": dict(), "SIMPLE_preset": dict(complexity="SIMPLE"),
               "MODERATE_preset": dict(complexity="MODERATE"), "COMPLEX_preset": dict(complexity="COMPLEX")}.items():
    a = model.solve(dict(ims_kwargs=kw), ws=scratch("MSS01", "v_open"))
    cmp(nm, a, "solver_presets")
    out["solver_presets"][nm]["budget_pct"] = a["_budget_pct"]
out["solver_presets_max_diff_over_tol"] = max(d["max_diff_over_tol"] for d in out["solver_presets"].values())
out["wall_s"] = time.time() - t0
(REF / "MSS01" / "verify.json").write_text(json.dumps(out, indent=1, default=float))
clean_binaries(DRAFT / "scratch" / "MSS01")
print("done", round(out["wall_s"]), "s")

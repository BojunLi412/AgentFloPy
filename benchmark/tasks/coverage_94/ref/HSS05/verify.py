"""HSS05 verification -> verify.json.   sr <scratch dir> ref/HSS05/verify.py
 A  time-step refinement (maximum steps halved and quartered)
 B  grid refinement (cells of 16.7 ft; 16 layers) - the request prescribes the grid, the change must stay < tol/2
 C  one independent check per key: a separate finite-difference solver (head, flow, volume), Manning's formula by
    hand at the simulated peak flow (stage), the cumulative budget of the MF6 listing (volume)
 D  spread over what the request leaves open (< tol/2)
"""
import json, re, sys, time
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/HSS05")
from pathlib import Path
from scipy.optimize import brentq
from common import REF, DRAFT, shifts, clean_binaries
import model, independent_fd

K, TOL = model.KEYS, model.TOL
out = {}
t0 = time.time()
ref = model.solve({"name": "v_ref"})
out["reference"] = {k: ref[k] for k in K}
out["reference_run"] = {"wall_s_mf6": ref["_wall_s"], "wall_s_workflow": time.time() - t0, "nstep": ref["_nstep"],
                        "dt_min_h": ref["_dt_min"], "dt_max_h": ref["_dt_max"], "t_peak_head_h": ref["_t_peak_head_h"],
                        "t_peak_flow_h": ref["_t_peak_flow_h"], "peak_depth_ft": ref["_peak_depth_ft"],
                        "peak_well_heads_ft": ref["_hwell_peak"], "peak_well_flows_gpm": ref["_q_wells_peak_gpm"],
                        "peak_head_far_side_ft": ref["_h_far_peak"]}
# states of the reference run
lst = (Path(ref["_ws"]) / "levee.lst").read_text()
disc = [abs(float(x)) for x in re.findall(r"PERCENT DISCREPANCY =\s+(-?\d+\.\d+)", lst)]
out["reference_run"]["max_abs_budget_discrepancy_percent"] = max(disc)
sl = (Path(ref["_ws"]) / "mfsim.lst").read_text()
out["reference_run"]["failed_steps_retried_by_ats"] = sl.count("will be retried")
# cumulative volume in the listing (MAW budget, flowing wells to the mover), last table
m = re.findall(r"FW-RATE-TO-MVR =\s+([\d.Ee+-]+)\s+FW-RATE-TO-MVR", lst)
vol_lst = float(m[-1]) / model.ACFT


def cmp(name, variant, group):
    a = model.solve({**variant, "name": "v_" + name})
    s = shifts(ref, a, TOL)
    out.setdefault(group, {})[name] = {"variant": {k: str(v) for k, v in variant.items()},
                                       "values": {k: a[k] for k in K},
                                       "shift_over_tol": {k: s[k]["ratio"] for k in K},
                                       "max_shift_over_tol": max(s[k]["ratio"] for k in K), "nstep": a["_nstep"],
                                       "wall_s": a["_wall_s"]}
    print(group, name, {k: round(s[k]["ratio"], 3) for k in K}, flush=True)


cmp("dtmax_halved", {"dtmax": (0.125, 1.0), "dt0": 0.025}, "A_time_step")
cmp("dtmax_quartered", {"dtmax": (0.0625, 0.5), "dt0": 0.0125}, "A_time_step")
cmp("layers_16", {"vrefine": 2}, "B_grid")
cmp("cells_16.7ft", {"refine": 3}, "B_grid")
cmp("stage_step_average_LINEAR", {"stage": "linear"}, "D_open_choices")
cmp("equal_steps_no_ats", {"ats": False}, "D_open_choices")
cmp("ats_dt0_0.01_dtadj_1.5", {"dt0": 0.01, "dtadj": 1.5}, "D_open_choices")
cmp("one_period_per_record_ats", {"per_record": True}, "D_open_choices")
cmp("outer_maximum_25", {"outer_maximum": 25}, "D_open_choices")
cmp("fw_smoothing_0.01ft", {"fwrlen": 0.01}, "D_open_choices")
cmp("fw_smoothing_0.25ft", {"fwrlen": 0.25}, "D_open_choices")
cmp("no_well_storage", {"no_well_storage": True}, "D_open_choices")

# C independent checks
fd = independent_fd.run()
s = shifts(ref, fd, TOL)
qcfs = ref["peak_relief_flow_gpm"] * model.GPM / 3600.0
w, n, sl_ = model.DITCH_W, model.DITCH_N, model.DITCH_S
d = brentq(lambda d: 1.486 / n * w * d * (w * d / (w + 2 * d)) ** (2 / 3) * sl_ ** 0.5 - qcfs, 1e-3, 10)
stage_hand = model.DITCH_INV_OUT + sl_ * (model.GAUGE_Y - model.Y_OUT) + d
out["C_independent"] = {
    "finite_difference_solver": {"values": {k: fd[k] for k in K}, "shift_over_tol": {k: s[k]["ratio"] for k in K}},
    "stage_by_hand_manning_at_mf6_peak_flow_ft": stage_hand,
    "stage_hand_minus_mf6_ft": stage_hand - ref["peak_channel_stage_ft"],
    "volume_from_listing_cumulative_budget_acre_ft": vol_lst,
    "volume_listing_minus_obs_rel": vol_lst / ref["relief_volume_acre_ft"] - 1.0,
    "channel_outflow_peak_gpm": ref["_peak_qout_gpm"], "channel_outflow_volume_acre_ft": ref["_vol_out_acft"]}
out["worst"] = {g: max(v["max_shift_over_tol"] for v in out[g].values()) for g in ("A_time_step", "B_grid", "D_open_choices")}
out["worst"]["C_fd"] = max(s[k]["ratio"] for k in K)
(REF / "HSS05" / "verify.json").write_text(json.dumps(out, indent=1, default=float))
print(json.dumps(out["worst"], indent=1), json.dumps(out["C_independent"], indent=1))
clean_binaries(DRAFT / "scratch" / "HSS05")

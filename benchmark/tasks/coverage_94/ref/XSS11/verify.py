"""XSS11 - verification of the reference (writes verify.json).
    sr <workdir> verify.py          (about 4 minutes on a compute node)

 A  reference run and its state (no dry reservoir, releases fully delivered, heads against ground and cell bottoms)
 B  time-step refinement (0.5 d, 0.25 d against the prescribed 1 d)
 C  space refinement (the same site, every cell split in four, built by make_inputs.write_delivered(shift=1))
 D  alternative formulations of the liner: stop-and-restart at 1 July; compensated K33 in TVK (no API)
 E  choices the request leaves open: closure exactly at the stated limits, daily stress periods, weir constants
 F  independent check of each graded key
       stage keys   : reservoir water balance integrated outside MF6 with the geometry read from the model files,
                      and the weir discharge recomputed by hand for every day with overflow
       seepage key  : Darcy through the 2-ft floor layer cell by cell from the heads below it (full liner thickness),
                      and the LAK term of the groundwater budget
       drain key    : conductance * (head - drain elevation) from the head file and the DRN input
       piezometer   : the restarted run and the refined grid (interpolated to the piezometer)
"""
import json, re, sys, time
from pathlib import Path
import numpy as np
import flopy

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REF, DRAFT, scratch, shifts, clean_binaries  # noqa: E402
import model as M  # noqa: E402
import make_inputs as MI  # noqa: E402

TID = "XSS11"
ACFT = M.ACFT
out = {}


def ratios(ref, a):
    return {k: round(v["ratio"], 4) for k, v in shifts(ref, a, M.TOL).items()}


def run(name, var):
    t0 = time.time()
    a = M.solve(var, ws=scratch(TID, f"verify/{name}"))
    return a, time.time() - t0


# ------------------------------------------------------------------ A reference and its state
ws = scratch(TID, "verify/ref")
t0 = time.time()
ref = M.solve(dict(keep=True, info=True), ws=ws)
wall = time.time() - t0
info = ref.pop("_info")
stored = json.loads((REF / TID / "answer.json").read_text())
assert all(abs(ref[k] - stored[k]) < 1e-6 * max(1.0, abs(stored[k])) for k in M.KEYS), "answer.json is not the current reference"
out["reference"] = ref
out["reference_wall_s"] = round(wall, 1)

sim = flopy.mf6.MFSimulation.load(sim_ws=str(ws), verbosity_level=0)
gwf = sim.get_model(M.NAME)
xc, yc, area = M.cell_geometry(gwf)
top = np.asarray(gwf.disv.top.array); botm = np.asarray(gwf.disv.botm.array)
lc = M.lake_cells(gwf)
floor = np.zeros(len(xc), bool); floor[lc] = True
emb = (xc > 2250) & (xc < 3950) & (yc > 1850) & (yc < 3150) & ~floor
land = ~floor & ~emb
hf = flopy.utils.HeadFile(str(ws / f"{M.NAME}.hds"))
H = hf.get_alldata()[:, :, 0, :]
t = np.array(hf.get_times())
dt = np.diff(np.concatenate([[0.0], t]))
stage = info["stage"]
lb = info["lakbud"]
sched = M.read_schedule()
rate_at = lambda tt, j: [r for r in sched if r[0] <= tt - 1 + 1e-9][-1][j]
lst = (ws / f"{M.NAME}.lst").read_text()
pdv = [abs(float(x)) for x in re.findall(r"PERCENT DISCREPANCY =\s+([-\d.Ee+]+)", lst)]
spill = -lb["EXT-OUTFLOW"]
out["state"] = dict(
    stage_min_ft=float(stage.min()), stage_max_ft=float(stage.max()), stage_start_ft=info["stage0"],
    lined_cells=int(info["n_lined"]),
    release_delivered_max_abs_diff_acft_per_d=float(np.abs(-lb["WITHDRAWAL"] / ACFT - np.array([rate_at(x, 2) for x in t])).max()),
    diversion_max_abs_diff_acft_per_d=float(np.abs(lb["EXT-INFLOW"] / ACFT - np.array([rate_at(x, 1) for x in t])).max()),
    overflow_days=int((spill > 1.0).sum()), overflow_first_last_day=[float(t[spill > 1.0][0]), float(t[spill > 1.0][-1])],
    overflow_volume_acft=float((spill * dt).sum() / ACFT),
    groundwater_inflow_to_reservoir_max_acft_per_d=float(info["seep"].max() / ACFT),
    layer1_land_max_head_ft=float(H[:, 0, land].max()), ground_ft=5214.0,
    layer2_land_max_head_ft=float(H[:, 1, land].max()),
    layer1_under_embankment_max_head_ft=float(H[:, 0, emb].max()),
    layer1_min_saturated_thickness_outside_floor_ft=float((H[:, 0, ~floor] - botm[0][~floor][None, :]).min()),
    layer1_floor_min_head_minus_bottom_ft=float((H[:, 0, floor] - botm[0][floor][None, :]).min()),
    layer2_min_head_minus_top_ft=float((H[:, 1, :] - botm[0][None, :]).min()),
    gwf_max_percent_discrepancy=max(pdv), toe_drain_peak_day=info["t_peak"],
)
assert out["state"]["stage_min_ft"] > 5202.5 and out["state"]["release_delivered_max_abs_diff_acft_per_d"] < 1e-6
assert out["state"]["layer1_land_max_head_ft"] < 5214.0 and out["state"]["layer1_min_saturated_thickness_outside_floor_ft"] > 0.5
assert out["state"]["layer2_min_head_minus_top_ft"] > 0.0 and out["state"]["gwf_max_percent_discrepancy"] <= 0.01

# ------------------------------------------------------------------ F independent checks (from the files of run A)
chk = {}
# F1 stage: integrate the reservoir balance outside MF6, invert with the geometry of the model files
a_l, top_l = area[lc], top[lc]
vol = float(np.sum(a_l * np.clip(info["stage0"] - top_l, 0, None)))
assert abs(vol / ACFT - M.V0_ACFT) < 1e-6
net = sum(lb[k] for k in ("GWF", "RAINFALL", "EVAPORATION", "EXT-INFLOW", "WITHDRAWAL", "EXT-OUTFLOW", "FROM-MVR"))
st_bal = []
for q, d in zip(net, dt):
    vol += q * d
    st_bal.append(M.stage_from_volume(a_l, top_l, vol))
st_bal = np.array(st_bal)
i76, i214, i184 = (int(np.argmin(abs(t - x))) for x in (76.0, 214.0, 184.0))
chk["stage_15may_from_balance_ft"] = float(st_bal[i76]); chk["stage_30sep_from_balance_ft"] = float(st_bal[i214])
chk["stage_balance_max_abs_diff_ft"] = float(np.abs(st_bal - stage).max())
# the scheduled volumes
chk["diversion_total_acft"] = float((lb["EXT-INFLOW"] * dt).sum() / ACFT)
chk["diversion_total_from_csv_acft"] = float(sum(r[1] * (b - r[0]) for r, b in zip(sched, [x[0] for x in sched[1:]] + [245])))
# the weir by hand: Q = (2/3) * 0.61 * L * H * sqrt(2 g H), g = 32.174 ft/s2, in ft3/d
g = 32.17405 * 86400.0 ** 2
Hw = np.clip(stage - 5230.0, 0, None)
qw = (2.0 / 3.0) * 0.61 * 12.0 * Hw * np.sqrt(2 * g * Hw)
m = spill > 1.0
chk["weir_hand_over_mf6_min_max"] = [float((qw[m] / spill[m]).min()), float((qw[m] / spill[m]).max())]
chk["weir_head_max_ft"] = float(Hw.max())
# F2 seepage: Darcy through the 2-ft floor layer from the heads in layer 2 (liner: full thickness at K_LINER)
k = np.asarray(gwf.npf.k.array); r33 = np.asarray(gwf.npf.k33.array)
k33_1, k33_2 = k[0] * r33[0], k[1] * r33[1]
lined_ids = lc[(xc[lc] > M.LINER[0]) & (xc[lc] < M.LINER[1]) & (yc[lc] > M.LINER[2]) & (yc[lc] < M.LINER[3])]
lined = np.zeros(len(xc), bool); lined[lined_ids] = True
assert abs(area[lined].sum() - M.LINER_AREA) < 1.0
thk1 = top - botm[0]; thk2 = botm[0] - botm[1]
hand = np.zeros(len(t)); hand_lined = np.zeros(len(t))
for it in range(len(t)):
    kv = np.where(lined & (t[it] > M.T_LINER + 1e-6), M.K_LINER, k33_1)
    res = thk1 / kv + 0.5 * thk2 / k33_2
    wet = floor & (stage[it] > top)
    q = np.where(wet, area * (stage[it] - H[it, 1, :]) / res, 0.0)
    # benches above the water level: groundwater seeps out where the head in layer 1 is above the floor
    dry = floor & ~wet
    q = q - np.where(dry, area * np.clip(H[it, 0, :] - top, 0, None) * k33_1 / (0.5 * thk1), 0.0)
    hand[it] = q[floor].sum(); hand_lined[it] = q[lined].sum()
win = (t > M.T_SEEP0 + 1e-6) & (t <= M.T_SEEP1 + 1e-6)
chk["seepage_jul_sep_darcy_acft"] = float((hand[win] * dt[win]).sum() / ACFT)
chk["seepage_jul_sep_darcy_lined_part_acft"] = float((hand_lined[win] * dt[win]).sum() / ACFT)
conn_lined = np.array([j for j, c in enumerate(lc) if lined[c]])
lakb = flopy.utils.CellBudgetFile(str(ws / f"{M.NAME}.lak.cbc"))
lakq = np.array([r["q"] for r in lakb.get_data(text="GWF")])            # one value per lake connection
chk["seepage_jul_sep_mf6_lined_part_acft"] = float(-(lakq[:, conn_lined].sum(axis=1)[win] * dt[win]).sum() / ACFT)
cb = flopy.utils.CellBudgetFile(str(ws / f"{M.NAME}.cbc"))
gl = np.array([r["q"].sum() for r in cb.get_data(text="LAK")])
chk["seepage_jul_sep_gwf_budget_acft"] = float((gl[win] * dt[win]).sum() / ACFT)
# F3 toe drain: conductance * (head - elevation) from the head file and the DRN input
d = gwf.get_package("toe_drain").stress_period_data.get_data(0)
dc = np.array([c[1] for c in d["cellid"]]); dl = np.array([c[0] for c in d["cellid"]])
assert (dl == 1).all() and len(d) == 98
qd = np.array([(d["cond"] * np.clip(H[it, 1, dc] - d["elev"], 0, None)).sum() for it in range(len(t))])
chk["toe_drain_peak_from_heads_gpm"] = float(qd.max() * M.GPM); chk["toe_drain_peak_day_from_heads"] = float(t[qd.argmax()])
out["independent_checks"] = chk
assert abs(chk["stage_15may_from_balance_ft"] - ref["stage_15may_ft"]) < 0.01
assert abs(chk["stage_30sep_from_balance_ft"] - ref["stage_30sep_ft"]) < 0.01
assert abs(chk["seepage_jul_sep_darcy_acft"] / ref["seepage_jul_sep_acft"] - 1) < 0.015
assert abs(chk["seepage_jul_sep_gwf_budget_acft"] / ref["seepage_jul_sep_acft"] - 1) < 1e-4
assert abs(chk["toe_drain_peak_from_heads_gpm"] / ref["toe_drain_peak_gpm"] - 1) < 1e-3
assert abs(chk["weir_hand_over_mf6_min_max"][0] - 1) < 0.01 and abs(chk["weir_hand_over_mf6_min_max"][1] - 1) < 0.01
clean_binaries(ws)

# ------------------------------------------------------------------ B time, D alternatives, E open choices
runs = {
    "B_dt_0.5": dict(dt=0.5), "B_dt_0.25": dict(dt=0.25),
    "D_restart_at_liner_date": dict(liner="restart"), "D_compensated_k33_in_tvk": dict(liner="comp"),
    "E_closure_at_stated_limits": dict(ims=dict(outer_dvclose=1e-3, inner_dvclose=1e-3, rcloserecord=[1.0, "strict"])),
    "E_closure_at_stated_limits_delivered_relaxation": dict(ims=dict(outer_dvclose=1e-3, inner_dvclose=1e-3, rcloserecord=[1.0, "strict"],
                                                                under_relaxation="SIMPLE", under_relaxation_gamma=0.7,
                                                                relaxation_factor=0.97, inner_maximum=30, outer_maximum=50)),
    "E_daily_stress_periods": dict(periods="daily"),
    "E_weir_length_conversion_3.2808399": dict(weir_len=3.2808399),
    "E_compensated_k33_without_api_at_stated_limits": dict(liner="comp", ims=dict(outer_dvclose=1e-3, inner_dvclose=1e-3,
                                                                                 rcloserecord=[1.0, "strict"])),
}
out["runs"] = {}
for name, var in runs.items():
    a, w = run(name, var)
    out["runs"][name] = dict(answer=a, shift_over_tol=ratios(ref, a), wall_s=round(w, 1))
    print(name, out["runs"][name]["shift_over_tol"], f"{w:.0f} s", flush=True)
    assert max(out["runs"][name]["shift_over_tol"].values()) < 0.5, name
chk["head_pzn2_31aug_restart_ft"] = out["runs"]["D_restart_at_liner_date"]["answer"]["head_pzn2_31aug_ft"]

# ------------------------------------------------------------------ C space
fine = scratch(TID, "verify/fine_model")
gp, gnc, s, inf = MI.write_delivered(fine, scratch(TID, "verify/fine_work"), shift=1)
a, w = run("C_fine", dict(model_dir=str(fine)))
out["runs"]["C_grid_refined_once"] = dict(answer=a, shift_over_tol=ratios(ref, a), wall_s=round(w, 1), ncpl=int(s["ncpl"]),
                                          note="K zones follow the 100-ft lattice, so both grids hold the same K field; "
                                               "piezometer = mean of the 4 cells that meet at the point")
print("C_grid_refined_once", out["runs"]["C_grid_refined_once"]["shift_over_tol"], f"{w:.0f} s")
assert max(out["runs"]["C_grid_refined_once"]["shift_over_tol"].values()) < 0.5
chk["head_pzn2_31aug_refined_grid_ft"] = a["head_pzn2_31aug_ft"]

out["max_shift_over_tol"] = {g: max(max(r["shift_over_tol"].values()) for n, r in out["runs"].items() if n.startswith(g))
                             for g in "BCDE"}
(REF / TID / "verify.json").write_text(json.dumps(out, indent=1, default=float))
clean_binaries(DRAFT / "scratch" / TID / "verify")
print(json.dumps(out["state"], indent=1)); print(json.dumps(out["independent_checks"], indent=1)); print(out["max_shift_over_tol"])

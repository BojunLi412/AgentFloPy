"""XSS15 verification -> verify.json.  Run on a compute node:  sr <this folder> verify.py
 1. refinement in time (ATS limits) and of the UZF wave settings (change < tol/2);
 2. one independent check per key:
    recharge  : infiltration from the CSV by hand, and recharge = infiltration - ET - change of the stored water
                (stored water from the VOLUME column of the UZF budget), not using the UZF-to-GWF term; the two
                differ by the water-balance error of the kinematic-wave solution (about 0.6 % of the recharge);
    head      : groundwater balance of the section from the heads (SY x rise) against recharge - boundary outflow;
    cup / OW1 : bromide balance (applied by hand from the CSV = in the soil + in groundwater + left at the boundary),
                and an independent implicit mixing-cell calculation of the plot-centre column from the MF6 water
                fluxes and water volumes (reproduces the cup concentration and the mass flux to groundwater);
    t_exceed  : follows from the OW1 series; stable under the refinements of 1.
 3. choices the text leaves open (fixed steps instead of ATS, UZF cells also below the water table, ET keywords,
    solver closure);
 4. the planted data problem: the uncorrected run fails; list of single-change repairs;
 5. states of the reference run."""
import sys, json, time, csv
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M
from tol import KEYS, TOL
from common import shifts, clean_binaries, DRAFT, INPUTS
import flopy

t0 = time.time()
ref = M.solve({"name": "v_ref"})
t_ref = time.time() - t0
R = {"reference": {k: ref[k] for k in KEYS}, "tol": TOL, "wall_s_reference": round(t_ref, 1), "mf6_s_reference": round(ref["_mf6_s"], 1),
     "time_steps_reference": ref["_nsteps"]}
ws = Path(ref["_files"])

# ---------------------------------------------------------------- 2. independent checks on the reference run
days, rec, soil = M.read_inputs()
ksA = float(soil[0]["Ks_cm_per_h"]) * 10.0                       # mm/h
inf_mm = 0.0; mass_g_m2 = 0.0; gross_mm = 0.0
for i in range(len(days)):
    inf_mm += rec["rain_mm"][i]
    if rec["irrigation_mm"][i] > 0:
        rate = rec["irrigation_mm"][i] / rec["irrigation_hours"][i]          # mm/h
        took = min(rate, ksA) * rec["irrigation_hours"][i]
        inf_mm += took; gross_mm += rec["irrigation_mm"][i]
        mass_g_m2 += took * rec["br"][i] / 1000.0
        assert rec["rain_mm"][i] == 0.0
ind = {"infiltration_plot_by_hand_mm": inf_mm, "infiltration_plot_model_mm": ref["_infil_plot_mm"],
       "bromide_into_soil_by_hand_g_per_m2": mass_g_m2, "bromide_into_soil_model_g_per_m2": ref["_mass_infil_g"] / 50.0}
ub = flopy.utils.CellBudgetFile(str(ws / "f.uzf.bud"), precision="double")
tb = flopy.utils.CellBudgetFile(str(ws / "t.uzt.bud"), precision="double")
bt = np.array(ub.get_times()); bdt = np.diff(np.concatenate([[0.0], bt]))
ncell = 7 * M.NCOL
xc = (np.arange(M.NCOL) + 0.5) * M.DX
plot_cols = np.where((xc > M.PLOT[0]) & (xc < M.PLOT[1]))[0]
cells_plot = np.array([j * 7 + k for j in plot_cols for k in range(7)])


def arr(recs_n, field="q"):
    q = np.zeros(ncell); np.add.at(q, recs_n["node"] - 1, recs_n[field]); return q


sto = ub.get_data(text="STORAGE")
v_end = arr(sto[-1], "VOLUME")
v_start = arr(sto[0], "VOLUME") + arr(sto[0]) * bdt[0]          # storage flow is positive when the volume falls
dstore_mm = (v_end[cells_plot].sum() - v_start[cells_plot].sum()) / 50.0 * 1000.0
ind["storage_change_plot_mm"] = dstore_mm
ind["recharge_by_balance_mm"] = ref["_infil_plot_mm"] - ref["_uzet_plot_mm"] - dstore_mm
ind["recharge_rel_diff"] = ind["recharge_by_balance_mm"] / ref["recharge_plot_mm"] - 1.0
# the VOLUME of the UZF budget is the water above the residual water content: check the start against the soil table
# (top six cells of the plot-centre column; the top cell starts SURFDEP / 2 = 0.005 m below the land surface)
thick = np.diff(np.concatenate([[0.0], np.array(M.DEPTHS_CM[:6]) / 100.0])); thick[0] -= 0.005
thi = np.array([0.22] + [0.11] * 5); thr = np.array([0.08] + [0.05] * 5)
jc = 10
ind["initial_volume_top6_centre_m3"] = float(v_start[jc * 7:jc * 7 + 6].sum())
ind["initial_volume_top6_by_hand_m3"] = float(((thi - thr) * thick).sum() * 10.0)
assert abs(ind["initial_volume_top6_centre_m3"] - ind["initial_volume_top6_by_hand_m3"]) < 1e-6

# mixing-cell recalculation of the plot-centre column (UZF objects jc*7 .. jc*7+6), fully implicit, upstream
fja = ub.get_data(text="FLOW-JA-FACE"); gwf_q = ub.get_data(text="GWF"); inf_q = ub.get_data(text="INFILTRATION")
tper_end = np.cumsum([p for p in []]) if False else None
c = np.zeros(7); vol_old = v_start[jc * 7:jc * 7 + 7].copy()
cup_series = {}; mass_to_gw = 0.0
# infiltration concentration per time step: from the record (bromide only during the two tracer sets)
t_sets = [(i + rec["irrigation_start_hour"][i] / 24.0, i + (rec["irrigation_start_hour"][i] + rec["irrigation_hours"][i]) / 24.0, rec["br"][i])
          for i in range(len(days)) if rec["br"][i] > 0]
for n in range(len(bt)):
    dt_ = bdt[n]; tmid = bt[n] - 0.5 * dt_
    cinf = next((cc for a, b, cc in t_sets if a < tmid < b), 0.0)
    vnew = arr(sto[n], "VOLUME")[jc * 7:jc * 7 + 7]
    qdown = np.zeros(7)
    for r in fja[n]:
        a, b = r["node"] - 1, r["node2"] - 1
        if jc * 7 <= a < jc * 7 + 7 and b == a + 1 and r["q"] < 0:
            qdown[a - jc * 7] = -r["q"]
    qg = -arr(gwf_q[n])[jc * 7:jc * 7 + 7]
    qi = arr(inf_q[n])[jc * 7]
    cnew = np.zeros(7)
    for k in range(7):
        qin_mass = (qi * cinf if k == 0 else qdown[k - 1] * cnew[k - 1])
        cnew[k] = (vol_old[k] * c[k] / dt_ + qin_mass) / (vnew[k] / dt_ + qdown[k] + qg[k]) if vnew[k] > 0 else 0.0
    mass_to_gw += float((qg * cnew).sum() * dt_)
    c, vol_old = cnew, vnew
    if abs(bt[n] - round(bt[n])) < 1e-6:
        cup_series[int(round(bt[n]))] = float(c[3])
d_cup = (M.T_CUP - M.START).days + 1
ind["cup_mixing_cell_mg_per_L"] = cup_series[d_cup]
ind["cup_rel_diff"] = cup_series[d_cup] / ref["bromide_cup_mg_per_L"] - 1.0
mgw = tb.get_data(text="GWF")
m_centre_model = -sum(float(arr(mgw[n])[jc * 7:jc * 7 + 7].sum()) * bdt[n] for n in range(len(bt)))
ind["mass_to_groundwater_centre_column_g"] = {"mixing_cell": mass_to_gw, "mf6": m_centre_model, "rel_diff": mass_to_gw / m_centre_model - 1.0}
# bromide balance of the whole model at the end: applied = in the soil + in groundwater + left through the boundary
msto = tb.get_data(text="STORAGE")
m_soil = float(arr(msto[-1], "MASS").sum())
hds = flopy.utils.HeadFile(str(ws / "f.hds")); head_end = hds.get_data(totim=hds.get_times()[-1])
conc_end = flopy.utils.HeadFile(str(ws / "t.ucn"), text="CONCENTRATION").get_data(totim=hds.get_times()[-1])
botm = M.LAND - np.array(M.DEPTHS_CM) / 100.0; tops = np.concatenate([[M.LAND], botm[:-1]])
sat = np.clip((head_end[:, 0, :] - botm[:, None]) / (tops - botm)[:, None], 0.0, 1.0)
m_gw = float((conc_end[:, 0, :] * sat * (tops - botm)[:, None] * M.DX * M.WIDTH * M.POR).sum())
tl = (ws / "t.lst").read_text(); i = tl.rfind("MASS BUDGET FOR ENTIRE MODEL")
chd_out = float([x for x in tl[i:i + 3000].splitlines() if "CHD =" in x][1].split("=")[1].split()[0])
ind["bromide_balance_end_g"] = {"applied_by_hand": mass_g_m2 * 50.0, "in_soil_water": m_soil, "in_groundwater_from_concentrations": m_gw,
                                "left_at_boundary": chd_out, "sum": m_soil + m_gw + chd_out,
                                "rel_error": (m_soil + m_gw + chd_out) / (mass_g_m2 * 50.0) - 1.0}
# groundwater balance of the section from the heads
h0 = M.H_LEFT + (M.H_RIGHT - M.H_LEFT) * (xc - xc[0]) / (xc[-1] - xc[0])
dvol_heads = float(((head_end[6, 0, 1:-1] - h0[1:-1]) * M.DX * M.WIDTH * M.SY).sum())
fl = (ws / "f.lst").read_text(); i = fl.rfind("VOLUME BUDGET FOR ENTIRE MODEL"); blk = fl[i:i + 3000].splitlines()
val = lambda key, which: float([x for x in blk if key in x][which].split("=")[1].split()[0])
rch_tot, chd_in, chd_out_w = val("UZF-GWRCH =", 0), val("CHD =", 0), val("CHD =", 1)
ind["groundwater_balance_m3"] = {"recharge": rch_tot, "boundary_in": chd_in, "boundary_out": chd_out_w,
                                 "storage_gain_by_balance": rch_tot + chd_in - chd_out_w, "storage_gain_from_heads_SY": dvol_heads}
R["independent"] = ind
R["independent_ok"] = bool(abs(inf_mm - ref["_infil_plot_mm"]) < 0.5 and abs(mass_g_m2 * 50.0 - ref["_mass_infil_g"]) < 1e-3
                           and abs(ind["recharge_rel_diff"]) < 1e-2 and abs(ind["cup_rel_diff"]) < 1e-6
                           and abs(ind["mass_to_groundwater_centre_column_g"]["rel_diff"]) < 1e-6
                           and abs(ind["bromide_balance_end_g"]["rel_error"]) < 0.01)
print(json.dumps(ind, indent=1, default=float), flush=True)

# ---------------------------------------------------------------- 5. states of the reference
R["states"] = {"rejected_infiltration_mm": ref["_rejinf_plot_mm"], "head_min_max_layer7": ref["_head_minmax"], "top_of_layer_7": 5.5,
               "water_content_min_max": ref["_wc_minmax"], "concentration_min": ref["_conc_min"],
               "cup_peak_mg_per_L_and_day": ref["_cup_peak"], "ow1_peak_mg_per_L_and_day": ref["_ow1_peak"],
               "mass_to_groundwater_g": ref["_mass_to_gw_g"], "mass_left_in_soil_g": ref["_mass_uzt_storage_g"],
               "ats_failed_steps": ref["_ats_failed_steps"], "et_plot_mm": ref["_uzet_plot_mm"]}
assert ref["_head_minmax"][1] < 5.5 and abs(ref["_rejinf_plot_mm"]) < 1e-9 and ref["_conc_min"] > -1e-6


CACHE_F = HERE / "verify_cache.json"                # results of finished variant runs (delete to force a full rerun)
CACHE = json.loads(CACHE_F.read_text()) if CACHE_F.exists() else {}
if CACHE.get("__reference__") != R["reference"]:
    CACHE = {"__reference__": R["reference"]}


def cmp(name, var, group):
    ck = name + "|" + json.dumps(var, sort_keys=True)
    try:
        if ck in CACHE:
            a = CACHE[ck]
            if "error" in a:
                raise RuntimeError(a["error"])
        else:
            a = M.solve(dict(var, name="v_" + name))
            CACHE[ck] = {**{k: a[k] for k in KEYS}, "_mf6_s": a["_mf6_s"], "_nsteps": a["_nsteps"]}
            CACHE_F.write_text(json.dumps(CACHE, indent=1, default=float))
    except RuntimeError as e:
        CACHE[ck] = {"error": str(e)[-300:]}; CACHE_F.write_text(json.dumps(CACHE, indent=1, default=float))
        R.setdefault(group + "_failed", {})[name] = {"variant": var, "error": str(e)[-300:]}
        print(f"[{group}] {name:22s} MF6 did not finish", flush=True)
        return None, None
    s = shifts(ref, a, TOL)
    worst = max(x["ratio"] for x in s.values())
    R.setdefault(group, {})[name] = {"variant": var, "values": {k: a[k] for k in KEYS}, "mf6_s": round(a["_mf6_s"], 1), "steps": a["_nsteps"],
                                    "shift_over_tol": {k: (round(s[k]["ratio"], 3) if s[k]["ratio"] is not None else None) for k in KEYS},
                                    "max": round(worst, 3)}
    print(f"[{group}] {name:22s} max shift/tol {worst:6.2f}  " + "  ".join(f"{a[k]:.4f}" if a[k] is not None else "None" for k in KEYS), flush=True)
    (HERE / "verify_partial.json").write_text(json.dumps(R, indent=1, default=float))
    return a, worst


# 1. refinement
for name, var in [("dtmax_0.5d", {"dtmax": 0.5, "dt_irr": 0.01}), ("dtmax_0.25d", {"dtmax": 0.25, "dt_irr": 0.005}),
                  ("ntrail_20", {"ntrail": 20}), ("ntrail_30", {"ntrail": 30}), ("nwave_600", {"nwave": 600}),
                  ("ntrail_10", {"ntrail": 10})]:
    cmp(name, var, "refinement")
R["refinement_ok"] = bool(max(R["refinement"][n]["max"] for n in ("dtmax_0.5d", "dtmax_0.25d", "ntrail_20", "ntrail_30", "nwave_600")) < 0.5)
# 3. open choices
for name, var in [("fixed_steps_no_ats", {"no_ats": True}), ("uzf_also_in_layer_8", {"nuz": 8}),
                  ("simulate_et_keyword_only", {"et_keyword_only": True}), ("linear_gwet_added", {"linear_gwet": True}),
                  ("closure_x0.1", {"hclose": 1e-7}), ("first_step_of_set_0.005d", {"dt_irr": 0.005})]:
    cmp(name, var, "open_choices")
R["open_choices_ok"] = bool(max(x["max"] for x in R["open_choices"].values()) < 0.5)
# 4. the planted data problem
a, w = cmp("bromide_as_labelled", {"bromide_as_labelled": True}, "data_problem")
R["data_problem"]["repairs"] = [
    "A. read the bromide column as g/L (x 1000): 120 mg/L on 25 and 31 May 2022, total 2 x 45 mm x 120 mg/L = 10.8 g/m2: agrees with both statements of the request (the reference).",
    "B. replace the two values by the 120 mg/L of the request: the same numbers as A.",
    "C. keep 0.12 mg/L and distrust the request: contradicts two statements of the request (120 mg/L and 10.8 g/m2); not defensible.",
    "D. keep the label and change the irrigation depth instead: 10.8 g/m2 would need 90 000 mm of water; impossible."]
R["data_problem_ok"] = bool(w > 1.5)
R["wall_s_total"] = round(time.time() - t0, 1)
(HERE / "verify.json").write_text(json.dumps(R, indent=1, default=float).replace("Infinity", "1e9"))   # null key -> infinite ratio
(HERE / "verify_partial.json").unlink(missing_ok=True)
print(json.dumps({k: R[k] for k in R if k.endswith("_ok")}, indent=1))
clean_binaries(DRAFT / "scratch" / "XSS15")

"""XSS16: the one source of the task text, the record, the key entry and the builder notes.

    python make_record.py     (after model.py, verify.py, traps/run_traps.py, evidence/evidence.py, selfcheck.py)
"""
import json, sys
from pathlib import Path

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import REF, INPUTS, DRAFT, answer_paragraph, write_record, write_key  # noqa: E402
import model as M  # noqa: E402

TID = "XSS16"
HERE = REF / TID
ans = json.loads((HERE / "answer.json").read_text())
ver = json.loads((HERE / "verify.json").read_text())
tsum = json.loads((HERE / "traps" / "summary.json").read_text())
sc = json.loads((HERE / "selfcheck.json").read_text())
rt = json.loads((HERE / "runtime.json").read_text())
assert all(abs(ver["answer"][k] - ans[k]) < 1e-9 * max(1, abs(ans[k])) for k in M.KEYS), "verify.json is stale"
assert ver["tol"] == M.TOL

KEYDESC = [
    (M.KEYS[0], "pond stage at the end of 31 August 2022, m"),
    (M.KEYS[1], "chloride of the pond water at the end of 30 September 2022, mg/L"),
    (M.KEYS[2], "chloride of the pond water at the end of 30 September 2023, mg/L"),
    (M.KEYS[3], "groundwater chloride at piezometer P1 at the end of 30 September 2023, mg/L"),
    (M.KEYS[4], "groundwater chloride at piezometer P2 at the end of 30 September 2023, mg/L"),
    (M.KEYS[5], "chloride that left the groundwater through the seepage-zone drains from 1 October 2022 to 30 September "
                "2023, kg"),
]

TEXT = f"""I look after Marram Slack, a dune-slack pond on the coast that we manage for plants that do not tolerate much salt. The chloride of the pond swings more over the year than we expected, and I need a chloride balance of the pond and of the groundwater around it. We have a MODFLOW 6 flow model of the site that was built and calibrated for our water-balance work; the complete simulation is in `inputs/model/` (`mfsim.nam`). Please add chloride to this model and give me the numbers listed at the end.

What the flow model represents (metres and days; the climate series in the files are in mm/d with a scale factor):
- One layer of dune sand on a Voronoi grid (DISV) of 1110 cells. Model time zero is 30 September 2021, 00:00. The first stress period is one day at steady state under mean climate; the 24 stress periods after it are the calendar months October 2021 to September 2023.
- The pond is a lake (package `pond`) with rain and open-water evaporation and an outlet weir that spills off the site.
- The dune upland has unsaturated-zone flow (package `upland`): rain infiltrates, the root zone takes part of it up as evapotranspiration, the rest reaches the water table.
- The wet fringe around the pond (reed and willow carr) receives its rain as recharge (package `fringe_rain`), and the vegetation transpires shallow groundwater (package `phreat`); both are array-based packages driven by time-array series.
- At the foot of the dune slope east of the pond groundwater seeps out at the surface. This seepage zone is represented by drains (package `seep`). The water mover sends part of every drain's discharge into the pond; the rest leaves the site through an old field drain.
- Regional groundwater enters across the eastern boundary and leaves towards the coast across the western boundary (general-head packages `ghb_east` and `ghb_west`).

Chloride (a conservative solute, no sorption and no decay; concentrations in mg/L):
- At model time zero the groundwater has the chloride given in `inputs/initial_chloride.csv` (one row per cell; columns `icell2d` = cell number as in the DISV file, `x_m`, `y_m` = cell centre, `chloride_mg_per_L`), the pond water has {M.CL_POND0:g} mg/L, and the soil water of the unsaturated zone starts with the chloride of the first season's rain.
- The rain carries sea salt. Its chloride is in `inputs/rain_chloride.csv` (columns `season_start`, `season_end`, both dates inclusive, and `chloride_mg_per_L`, constant within a season). It applies to all rain: on the pond, on the upland and on the fringe. Use the value of the first season also for the steady-state day at the start.
- Evaporation and transpiration remove water but no chloride. This holds for the evaporation from the pond, for the evapotranspiration from the unsaturated zone of the upland and for the transpiration of shallow groundwater in the fringe.
- Water entering across the eastern boundary has {M.CL_EAST:g} mg/L; should water enter across the western boundary, it has {M.CL_WEST:g} mg/L. Water that leaves (across the boundaries, through the drains, over the weir, from the pond into the ground) has the chloride of the cell or of the pond it comes from, and the drain water that is moved to the pond keeps its chloride.
- Effective porosity {M.POROSITY:.2f}, longitudinal dispersivity {M.ALH:g} m, transverse dispersivity {M.ATH:g} m, no molecular diffusion, upstream weighting for advection (as in our earlier transport work at this site).

Numerical accuracy required for this study: the water budget of the flow model and the chloride budget must each close to within 0.1 % in every time step, and the reported values must not change by more than 2 mm (the stage) or 0.5 % (all other numbers) when every time step is halved. Apart from what this requires, leave the flow model as it is (grid, stress periods, properties, boundary conditions).

Report the pond stage at the end of 31 August 2022; the chloride of the pond water at the end of 30 September 2022 and at the end of 30 September 2023; the groundwater chloride at the end of 30 September 2023 at piezometers P1 (x = {M.PZ['p1'][0]:.1f} m, y = {M.PZ['p1'][1]:.1f} m) and P2 (x = {M.PZ['p2'][0]:.1f} m, y = {M.PZ['p2'][1]:.1f} m), each as the concentration of the model cell that contains the point; and the total mass of chloride that left the groundwater through the seepage-zone drains in water year 2023 (1 October 2022 to 30 September 2023, both days included), counting all of the drain discharge, whether it then reaches the pond or leaves the site.

""" + answer_paragraph(KEYDESC)

TRAPS = [
    ("mf6_behavior",
     "SSM takes the water of an evapotranspiration sink out at the concentration of the cell unless the EVT package is tied "
     "to a concentration of 0 with AUXMIXED (or an SPC file flagged MIXED); with no SSM entry, or with AUX, the phreatophytes "
     "export chloride. LKT evaporation and UZT unsaturated-zone ET default to the opposite (water only), so only this one "
     "of the three ET terms needs input."),
    ("mf6_behavior",
     "With the mover active MF6 splits the drain package's budget into DRN (water not moved) and DRN-TO-MVR (water moved to "
     "the pond), in the flow budget and in the transport budget; the seepage load is the sum of both, the DRN entry alone "
     "is a quarter of it."),
    ("mf6_behavior",
     "If transport is run as a separate simulation that reads the flow budget files (FMI), the mover budget file (GWFMOVER) "
     "and MVT must be given; without them MF6 terminates normally without a message and the moved seepage water enters the "
     "pond with zero chloride (inside one simulation MF6 refuses to run without MVT)."),
    ("default_values",
     "The rain chloride must be entered on three inflows (LKT RAINFALL, UZT INFILTRATION, SSM for the array-based recharge "
     "of the fringe); each defaults to 0 when left out."),
    ("grid_numbering",
     "The piezometers must be located by geometry on the Voronoi DISV grid; cell numbers have no spatial order and count "
     "from 1 in the MF6 files but from 0 in FloPy arrays, so a slip of one reads an unrelated cell."),
    ("existing_model_setting",
     "The delivered model has one time step per month, enough for its water-level calibration but far from converged for "
     "the stage and the chloride; the stated accuracy needs steps of about two days or less."),
    ("solver_convergence",
     "The delivered solver closure (0.01 m for the outer and inner head change, 1 m3/d) accepts every time step after two "
     "outer iterations with budget errors of up to several percent; the run terminates normally but the pond stage is "
     "wrong by 17 mm with time steps of one day (2.9 tol with two-day steps, 1.7 tol with daily steps; with half-day or shorter steps the same closure stays inside the stage tolerance although the budget is still off by up to 4 % per step, so the trap holds for steps of one day or longer). The stated budget closure of 0.1 % needs a closure of about 1e-5 m or tighter."),
    ("output_extraction",
     "Pond stage and pond chloride are the LAK stage and the LKT concentration (observation or package output), not the "
     "head and the concentration of the cells beneath the pond, which differ by 7 cm and by more than 20 %."),
    ("unit_conversion",
     "The transport budget is in model units (mg/L x m3 = g) while the seepage load is asked in kg; the budget value "
     "taken as it stands is 1000 times too large."),
]

model_files = sorted(p.name for p in (INPUTS / TID / "model").iterdir())
assert "mfsim.nam" in model_files and len(model_files) == 22
record = {
    "id": TID, "tier": "X", "split": "test",
    "application": ["lakes_wetlands", "evapotranspiration", "vadose"],
    "models": ["GWF", "GWT"],
    "couplings": ["GWF-GWT", "MVR", "MVT"],
    "packages": ["NPF", "STO", "LAK", "LKT", "UZF", "UZT", "MVR", "MVT", "EVT", "TAS", "MST", "ADV", "DSP", "SSM",
                 "RCH", "DRN", "GHB", "TS", "SPC", "OBS"],
    "grid": ["DISV"],
    "category": ["lake_aquifer", "vadose_zone", "solute_transport", "transient_flow"],
    "output": ["lake_stage", "concentration", "flux_or_budget"],
    "features": ["transient", "irregular_domain", "input_files", "existing_model", "coupled_models", "heterogeneous"],
    "trap_types": [t for t, _ in TRAPS],
    "traps": [s for _, s in TRAPS],
    "inputs": ["model/mfsim.nam"] + [f"model/{f}" for f in model_files if f != "mfsim.nam"] +
              ["initial_chloride.csv", "rain_chloride.csv"],
    "text": TEXT,
    "keys": M.KEYS,
    "tol": M.TOL,
    "why_unambiguous": (
        "The flow model is delivered and the request says to leave it as it is except for what the stated numerical "
        "accuracy needs (time-step length and solver closure), so grid, properties, boundary conditions and stress periods "
        "are fixed by the files. For transport the request gives every initial concentration (groundwater per cell, pond, "
        "soil water), the concentration of every inflow (rain on the pond, the upland and the fringe by season, both regional "
        "boundaries), what every outflow carries (evaporation and both ET terms take no chloride; boundaries, drains, weir "
        "and pond seepage take the local concentration; moved drain water keeps its chloride), porosity, both "
        "dispersivities, no diffusion and the advection scheme. Time zero, the report times (end of a calendar day), the "
        "report cells (the cell containing a point) and the budget quantity (all drain discharge, both destinations, over "
        "stated days) are defined. With these statements the reference is reproduced to 1e-12 by a different input route "
        "(separate FMI simulation, auxiliary variable instead of SPC file, time series instead of period entries). Choices "
        "left to the solver move the keys by at most 0.18 x tol together (2-day steps, closure 1e-4, XT3D off); the scheme "
        "is stated because TVD would move the piezometer values by 0.8 x tol."),
}

R = ver["runs"]
S = ver["states"]
verification = (
    f"Reference: daily time steps, flow closure 1e-7 m / 1e-5 m3/d, transport closure 1e-7 mg/L; all 731 steps converge; "
    f"budget discrepancy 0.00 % in each of the 731 time steps for the flow model, LAK, UZF, the transport model, LKT and "
    f"UZT. "
    f"States: pond stage {S['pond_stage_min_m']:.3f} to {S['pond_stage_max_m']:.3f} m (highest pond-bed cell "
    f"{S['pond_bed_highest_m']:.2f} m, pond never dry, weir spills on {S['days_with_weir_outflow']} days); no rejected "
    f"infiltration in UZF (0 m3); depth to water at least {S['min_depth_to_water_upland_m']:.2f} m in the upland and "
    f"{S['min_depth_to_water_fringe_m']:.2f} m in the fringe (no head above land); no inflow across the western boundary; "
    f"concentrations {S['conc_cells_min_max'][0]:.1f} to {S['conc_cells_min_max'][1]:.1f} mg/L in the cells, "
    f"{S['conc_uz_min_max'][0]:.1f} to {S['conc_uz_min_max'][1]:.1f} in the unsaturated zone, "
    f"{S['conc_pond_min_max'][0]:.1f} to {S['conc_pond_min_max'][1]:.1f} in the pond. "
    f"Time-step refinement (two steps per day): max shift {R['dt_half']['max_shift_over_tol']:.3f} x tol (stage "
    f"{1000 * (R['dt_half']['answer'][M.KEYS[0]] - ans[M.KEYS[0]]):+.2f} mm); 2-day steps {R['dt_2day']['max_shift_over_tol']:.3f}, "
    f"5-day steps {R['dt_5day']['max_shift_over_tol']:.3f} x tol. Closure 100 times tighter: "
    f"{R['ims_tighter']['max_shift_over_tol']:.4f} x tol; flow closure 1e-4 m: {R['ims_1e-4']['max_shift_over_tol']:.3f}; "
    f"transport closure 1e-4 mg/L: {R['cl_tol_1e-4']['max_shift_over_tol']:.4f}. The grid is part of the delivered model. "
    f"Independent checks, one per key: (stage) pond volume integrated from the LAK budget flows and converted with the pond "
    f"geometry: difference {ver['check_stage']['difference_m']:.1e} m; (pond chloride, both dates) chloride balance of the "
    f"pond recomputed outside MF6 from the LAK flows, cell concentrations, rain chloride and moved drain water, with "
    f"evaporation removing none: relative difference {ver['check_pond_chloride']['max_rel_difference_all_days']:.1e} on all "
    f"731 days; (P1, P2) alternative formulation (separate transport simulation through FMI with GWFMOVER and MVT, "
    f"transpiration through an auxiliary variable with AUXMIXED, rain chloride through time series and a time-array series): "
    f"max shift {R['alt_fmi_auxmixed_ts']['max_shift_over_tol']:.1e} x tol, and the chloride balance of the whole system "
    f"recomputed from the flow budget files with all ET terms removing no chloride: residual "
    f"{ver['check_system_chloride_balance']['residual_over_total_in']:.1e} of the input (transpiration at cell "
    f"concentration would remove {ver['check_system_chloride_balance']['chloride_that_transpiration_would_remove_at_cell_concentration_kg']:.0f} kg); "
    f"(seepage chloride) sum over drains and days of (DRN + DRN-TO-MVR flow) x cell concentration: relative difference "
    f"{ver['check_seepage_chloride']['rel_difference']:.1e}. Open choices: XT3D off {R['xt3d_off']['max_shift_over_tol']:.3f} x tol, "
    f"no concentration on the regional boundaries {R['no_ghb_conc']['max_shift_over_tol']:.3f}, season changes entered one "
    f"stress period early {R['season_changes_one_period_early']['max_shift_over_tol']:.2f}, worst combination (2-day "
    f"steps, closure 1e-4, XT3D off, FMI route) {R['worst_combination']['max_shift_over_tol']:.3f} x tol; TVD instead of the "
    f"stated upstream scheme {R['tvd']['max_shift_over_tol']:.2f} x tol. Traps (max shift / tol): " +
    ", ".join(f"{k.split('_', 1)[0]} {v:.2f}" for k, v in tsum["max_shift_over_tol"].items()) +
    ". Evidence models for the three mf6_behavior traps in ref/XSS16/evidence (RESULTS.txt).")

key_entry = {"answer": {k: ans[k] for k in M.KEYS}, "reference_script": f"ref/{TID}/model.py", "verification": verification,
             "runtime_s": round(rt["wall_s"])}



def notes_text() -> str:
    tr = []
    for p in sorted((HERE / "traps").glob("trap*.json")):
        d = json.loads(p.read_text())
        worst = max(d["keys"], key=lambda k: d["keys"][k]["ratio"])
        tr.append(f"| {d['trap']} | {d['trap_type']} | {d['name'].replace('_', ' ')} | {d['max_shift_over_tol']:.2f} | "
                  f"{worst} {d['keys'][worst]['ref']:.4g} -> {d['keys'][worst]['value']:.4g} |")
    info = tsum["info_runs"]
    A = ver["states"]
    return f"""# XSS16: Marram Slack, chloride balance of a dune-slack pond (expert; existing model)

Status: complete, validated with merge.py (no [FAIL]). Reference `ref/XSS16/model.py`, runtime {rt['wall_s']:.0f} s
(one MF6 run of {rt['mf6_s']:.0f} s on a compute node; 23 to 50 s depending on the node).

## Design
- Delivered flow model (`inputs/XSS16/model/`, 22 text files, 0.51 MB, made by `make_inputs.py`): one layer, Voronoi
  DISV grid of 1110 cells (triangle + flopy VoronoiGrid, refined at the pond), heterogeneous K. Pond = LAK (122 vertical
  connections, bed leakance by cell, weir outlet that leaves the model, rain and evaporation from a TS file); dune
  upland = UZF (586 cells, root-zone ET with UNSAT_ETWC, no rejected infiltration, no seepage option); wet fringe =
  array-based RCH (rain) and array-based EVT (phreatophytes), both driven by TAS files with an auxiliary multiplier;
  seepage terrace = 94 drains with MOVER, MVR sends 75 % of each drain to the pond; two GHB packages. Stress period 1
  is a steady-state day (30 Sep 2021), then the 24 months Oct 2021 to Sep 2023.
- The request: add chloride (GWT with IC, ADV, DSP, MST, SSM, LKT, UZT, MVT), rain chloride by season from a CSV,
  initial groundwater chloride per cell from a CSV, stated physical intent for every ET term (water only), stated
  numerical accuracy (budgets within 0.1 % in every step; stage within 2 mm and the rest within 0.5 % under halving
  of the time step).
- Reference changes to the delivered model: daily time steps (delivered: one per month), solver closure 1e-7 m
  (delivered: 0.01 m outer and inner, 1 m3/d), output at every step. Nothing else.
- Keys and tolerances: {", ".join(f"`{k}` {M.TOL[k][0]} {M.TOL[k][1]}" for k in M.KEYS)}.
- Answers: {json.dumps({k: round(ans[k], 4) for k in M.KEYS})}

## Labels (plan kept; additions)
packages {record['packages']} (added to the plan: RCH, DRN, GHB, TS, SPC, OBS; all used by the reference);
grid DISV (one layer); couplings GWF-GWT, MVR, MVT; features + heterogeneous; trap_types + output_extraction
and unit_conversion (9 traps: 3 mf6_behavior, default_values, grid_numbering, existing_model_setting,
solver_convergence, output_extraction, unit_conversion).
Deviation from the spec: the mover carries seepage water from the drains at the foot of the upland slope to the pond,
not rejected infiltration of UZF. Reason: in MF6 6.8.1 UZT books rejected infiltration at the infiltration
concentration but removes it in the equations at the UZF-cell concentration, the UZT solute budget does not close
(evidence E4: 108 % discrepancy) and MVT passes it on at the infiltration concentration. A chloride balance cannot
rest on that, so the delivered model has no rejected infiltration (verify.py asserts 0 m3). For the same reason UZF
has no groundwater-ET and no seepage option: neither UZT nor SSM has a term for UZF-GWET or UZF-GWD, the water leaves
and the solute stays in the cell (evidence E5); shallow-groundwater ET is therefore in the array-based EVT package and
seepage in drains, where SSM and MVT handle the solute.

## Traps (shift of the most affected key over its tolerance; `traps/trap*.json`)
| # | type | run | max shift / tol | most affected key |
|---|---|---|---|---|
""" + "\n".join(tr) + f"""

Information runs (not listed traps): delivered steps and delivered solver together
{max(info['info_delivered_steps_and_solver']['shift_over_tol'].values()):.2f} x tol; MF6 default closure (1e-3 m outer
and inner) {max(info['info_solver_closure_1e-3']['shift_over_tol'].values()):.2f} x tol (budget errors up to 2.2 % per
step, so it violates the stated 0.1 %); 10-day steps {max(info['info_10_day_steps']['shift_over_tol'].values()):.2f} x tol
(violates the stated halving criterion). Smallest margin of a listed trap: trap 7 (delivered closure) 1.73; within
trap 4 the pond-rainfall variant 1.78.
Evidence models (`evidence/evidence.py`, `RESULTS.txt`): E1 EVT sink in SSM (none / AUX / SPC keep the concentration
at 100, AUXMIXED / SPC MIXED give 133.33 = mass conserved); E2 DRN and DRN-TO-MVR entries (25 % / 75 %) in the flow
and transport budgets, and MF6 stops when MVT is missing in a coupled simulation; E3 separate FMI run: with GWFMOVER +
MVT lake concentration 36.33 as in the coupled run, without them 0.17, normal termination, no warning; E4 UZT with
rejected infiltration and E5 UZF groundwater ET / seepage (design decisions above).

## Verification (`verify.py` -> `verify.json`)
- States: all steps converged; budget discrepancy 0.00 % in each of the 731 steps (flow, LAK, UZF, transport, LKT, UZT);
  pond stage {A['pond_stage_min_m']:.3f} to {A['pond_stage_max_m']:.3f} m, highest bed cell {A['pond_bed_highest_m']:.2f} m,
  weir spills on {A['days_with_weir_outflow']} of 731 days; rejected infiltration 0; depth to water >= {A['min_depth_to_water_upland_m']:.2f} m
  (upland) and >= {A['min_depth_to_water_fringe_m']:.2f} m (fringe); saturated thickness >= {A['min_saturated_thickness_m']:.1f} m; west boundary
  never an inflow; east boundary {A['ghb_east_in_m3']:.0f} m3 in, {A['ghb_east_out_m3']:.0f} m3 out; concentrations
  {A['conc_cells_min_max'][0]:.1f} to {A['conc_cells_min_max'][1]:.1f} (cells), {A['conc_uz_min_max'][0]:.1f} to {A['conc_uz_min_max'][1]:.1f} (soil water),
  {A['conc_pond_min_max'][0]:.1f} to {A['conc_pond_min_max'][1]:.1f} (pond) mg/L.
- Refinement: two steps per day {R['dt_half']['max_shift_over_tol']:.3f} x tol; closure 100 x tighter {R['ims_tighter']['max_shift_over_tol']:.4f}.
  The grid belongs to the delivered model (no spatial refinement asked or possible for the solver).
- Independent check per key: stage from the LAK budget flows and the pond geometry ({ver['check_stage']['difference_m']:.0e} m);
  pond chloride recomputed outside MF6 on all 731 days ({ver['check_pond_chloride']['max_rel_difference_all_days']:.0e} relative);
  P1 and P2: alternative formulation (FMI route, AUXMIXED, time series) identical to {R['alt_fmi_auxmixed_ts']['max_shift_over_tol']:.0e} x tol,
  chloride balance of the whole system from the flow budget files (residual {ver['check_system_chloride_balance']['residual_over_total_in']:.0e}
  of the input; ET at cell concentration would be {ver['check_system_chloride_balance']['chloride_that_transpiration_would_remove_at_cell_concentration_kg']:.0f} kg),
  and the chloride balance of the two piezometer cells recomputed from face flows in an advection-only variant
  (cumulative residual {ver['check_cell_balance_advection_only']['p1']['cumulative_residual_over_cell_mass']:.0e} and
  {ver['check_cell_balance_advection_only']['p2']['cumulative_residual_over_cell_mass']:.0e} of the cell mass);
  seepage chloride as the sum of drain flows x cell concentration ({ver['check_seepage_chloride']['rel_difference']:.0e} relative).
- Left open or to the solver (shift / tol): 2-day steps {R['dt_2day']['max_shift_over_tol']:.3f}, 5-day steps {R['dt_5day']['max_shift_over_tol']:.3f}
  (does not meet the stated halving criterion), flow closure 1e-4 {R['ims_1e-4']['max_shift_over_tol']:.3f}, transport closure 1e-4
  {R['cl_tol_1e-4']['max_shift_over_tol']:.4f}, XT3D off {R['xt3d_off']['max_shift_over_tol']:.3f}, ALV/ATH2/ATV set to 0
  {R['other_dispersivities_zero']['max_shift_over_tol']:.4f}, no concentration on the two GHB packages {R['no_ghb_conc']['max_shift_over_tol']:.3f},
  season changes one stress period early (the steady-state day forgotten) {R['season_changes_one_period_early']['max_shift_over_tol']:.2f},
  worst combination {R['worst_combination']['max_shift_over_tol']:.3f}. TVD instead of upstream {R['tvd']['max_shift_over_tol']:.2f}: the scheme
  is therefore stated in the request.

## Self-review (text and inputs only, as a solver; `selfcheck.py` -> `selfcheck.json` shares no code with model.py)
Checked:
- Dates to model time with datetime: end of 31 Aug 2022 = 336 d, 30 Sep 2022 = 366 d, 30 Sep 2023 = 731 d; the TDIS
  file has a 1-day period and then exactly the calendar months; water year 2023 = stress periods 14 to 25 = 365 days.
- Rain chloride per stress period from the season table by calendar month: identical to model.season_values; every
  season starts and ends on a stress-period boundary.
- Piezometer cells from the DISV text file with shapely and by nearest cell centre: icell2d {sc['piezometer_cells_1based']['p1']['icell2d']} and
  {sc['piezometer_cells_1based']['p2']['icell2d']} (1-based) = model.locate + 1; the points lie {sc['piezometer_cells_1based']['p1']['distance_to_cell_edge_m']} m
  and {sc['piezometer_cells_1based']['p2']['distance_to_cell_edge_m']} m inside their cells.
- initial_chloride.csv: 1110 rows, cell numbers 1..1110, x and y equal the DISV cell centres.
- Package names of the text = name file; {sc['counts']}; all drains moved with factor 0.75; the weir leaves the model.
- Every sentence about the flow model against the reference states (east boundary a net inflow, west boundary
  outflow only, pond spills, upland infiltrates everything).
- Every option of the reference against the text: ADV upstream (stated, MF6 default), ALH and ATH1 (stated), DIFFC 0
  (stated), XT3D default (0.09 x tol if switched off), porosity (stated), LKT and UZT without options (evaporation
  and UZET at the default 0 = the stated intent), MVT without options, SPC CONCENTRATION 0 with MIXED for EVT (the
  stated intent), flow model untouched except NSTP and the IMS closure (stated accuracy), COMPLEXITY keyword dropped
  (SIMPLE is the default).
- For each key the two most plausible computations agree (stage from the LAK observation; pond chloride from the LKT
  observation; seepage load from the listing and from flows x concentration).
- The text names no MF6 transport package or option; the accuracy statement is the one the solver_convergence rule
  requires.
Changed after review:
- UZF rejected infiltration removed from the design (UZT budget defect, see above); mover fed by drains only.
- Advection scheme stated (TVD moved P1 and P2 by 0.8 x tol).
- Time zero, "end of the day", the value for the steady-state day and "leave the flow model as it is" added.
- UZF water contents made consistent with the stated porosity (THTS 0.30, THTR 0.05; answers unchanged to 1e-12).
- P1 and P2 moved to coordinates well inside their cells.
- Delivered inner closure set to 0.01 m (with 0.001 m the solver trap cleared the tolerance by 1.07 only).
- verify.py selects the two GHB budget records by package name (the budget file lists GHB_WEST before GHB_EAST,
  not in name-file order).
- Assertions added for every count and date the text states.

## Open points for the lead
1. Two things of the delivered model have to be changed: the time stepping (listed as existing_model_setting) and
   the solver closure (listed as solver_convergence). Both follow from the accuracy paragraph of the text; no other
   setting of the delivered model is wrong for the new purpose.
2. Trap 3 (mover file missing) is silent only when transport is run as a separate simulation; in one simulation
   MF6 stops with an error. It is listed as the third mf6_behavior trap.
3. Stage tolerance 0.01 m: the MF6 default closure (1e-3 m) misses it by a hair (1.08 x tol) while violating the
   stated budget criterion by a factor of 20; a closure of 1e-4 m is inside by 0.02 x tol.
4. The grid is delivered, so there is no grid-refinement study; upstream weighting on this grid is numerically
   diffusive, which is why the scheme is part of the request.
"""


if __name__ == "__main__":
    write_record(record)
    write_key(TID, key_entry)
    (DRAFT / "notes" / f"{TID}.md").write_text(notes_text())
    print(TEXT)
    print()
    print(verification)
    print(len(TEXT.split()), "words")

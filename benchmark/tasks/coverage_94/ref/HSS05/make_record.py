"""HSS05: the one source of the task text, the labels, the trap list and the key entry.
    python make_record.py   -> drafts/special_sites/records/HSS05.json and ref/HSS05/key_entry.json"""
import json, sys
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/ref/HSS05")
from common import REF, answer_paragraph, write_record, write_key
import model

TID = "HSS05"
D = REF / TID
ans = json.loads((D / "answer.json").read_text())
ver = json.loads((D / "verify.json").read_text())
traps = {int(p.name.split("_")[0][4:]): json.loads(p.read_text()) for p in sorted((D / "traps").glob("trap*.json"))}

TEXT = """I am the engineer of the Marrow Bend Levee District. A flood wave is forecast on the river and I need to know whether our line of relief wells and its collector channel can cope with it. Please build a three-dimensional transient MODFLOW 6 model of the levee foundation and report the four numbers listed at the end.

Site and coordinates. All lengths are in feet and all elevations in feet above the project datum. x runs landward from the river bank line (x = 0), y runs north along the levee. The model covers 0 <= x <= 4,000 ft (the valley wall is at x = 4,000 ft) and 0 <= y <= 1,500 ft.

Foundation. A clay blanket covers the whole area; its base is at elevation 0 ft. Treat the blanket as impervious. Below it lie 80 ft of sand (elevation 0 to -80 ft) on tight shale; the sand stays confined throughout. Horizontal hydraulic conductivity of the sand: 40 ft/day from elevation 0 to -20 ft, 120 ft/day from -20 to -40 ft and 350 ft/day from -40 to -80 ft. An old gravel-filled channel crosses under the levee: in the strip 600 <= y <= 800 ft, from x = 0 to x = 1,200 ft, the material between elevation 0 and -40 ft has a horizontal conductivity of 250 ft/day. Everywhere the vertical conductivity is one quarter of the horizontal one. Specific storage of all the foundation material: 2e-5 per ft.

Grid. Please use exactly this grid, so that the results can be compared with our earlier work: 30 rows and 80 columns of 50 ft by 50 ft cells, row 1 along the northern edge (y = 1,500 ft), column 1 along the river (x = 0 to 50 ft), and 8 layers of 10 ft (layer 1 from elevation 0 to -10 ft, layer 8 from -70 to -80 ft).

River. The river channel is cut 40 ft into the sand. Represent it by prescribing the river stage as the head in the cells of column 1, layers 1 to 4, in all 30 rows. All other sides, the top and the bottom of the model are no-flow boundaries. The forecast stage is in `inputs/flood_hydrograph.csv` (columns `time_h`, hours after the start of the rise, and `river_stage_ft`); between the listed times the stage varies linearly. The river has stood at 8.0 ft for weeks, so the head is 8.0 ft everywhere at time 0. Simulate the 240 hours of the record.

Relief wells. `inputs/relief_wells.csv` lists the eight wells of the line at x = 475 ft (columns `well`, `x_ft`, `y_ft`, `screen_top_elev_ft`, `screen_bottom_elev_ft`, `outlet_elev_ft`, `status`). Every well in service has a 12-inch screen (well radius 0.5 ft) that is open over the whole listed interval and has no skin or other screen loss, so that the only head loss between a 50-ft cell and the well is that of radial flow towards a well of that radius (the usual well-bore correction). The wells are not pumped. A well discharges freely at its outlet elevation whenever the water level in the well stands above the outlet; the losses in riser and outlet pipe are such that the discharge is 250 US gallons per minute for every foot by which the water level in the well exceeds the outlet elevation. Nothing flows back into a well. If your program needs a transition length over which this discharge sets in above the outlet elevation, keep it at 0.25 ft or less. The well with status "capped" is sealed and plays no part.

Collector channel. The discharge of every well runs through a short pipe into the concrete collector channel abreast of it (same row). The channel lies in the blanket along x = 525 ft (column 11), from y = 1,350 ft down to its free outfall into the pump-station sump at y = 100 ft (rows 4 to 28, flow towards the south, one reach per cell). It is watertight (no exchange with the ground), rectangular, 3.0 ft wide between vertical walls 4 ft high, with Manning's n = 0.017; its invert is at elevation 7.00 ft at the outfall and rises northward at 0.0003 ft per ft. It is dry before the flood. The water level in a reach is to be computed with Manning's equation for the actual rectangular section, that is, with the hydraulic radius taken from the wetted bed and both wetted walls, for the flow that passes the reach at that moment (no storage in the channel).

Time stepping. Use adaptive time stepping: a first step of 0.05 h, the step length doubling from step to step up to a maximum of 0.25 h during the first 48 hours and up to a maximum of 2 h from hour 48 to hour 240.

Please report:
- `peak_head_rw4_ft`: the highest head reached during the 240 h in the top sand layer at the capped well RW-4 (x = 475 ft, y = 825 ft; layer 1, row 14, column 10), in ft;
- `peak_relief_flow_gpm`: the highest combined discharge of the seven working relief wells, in US gallons per minute (1 cubic foot = 7.48052 gallons);
- `peak_channel_stage_ft`: the highest water-surface elevation in the channel reach at the staff gauge at y = 175 ft (row 27), in ft;
- `relief_volume_acre_ft`: the total volume of water discharged by the relief wells during the 240 h, in acre-feet (1 acre-foot = 43,560 cubic feet).

"""
TEXT += answer_paragraph([
    ("peak_head_rw4_ft", "highest head in layer 1 at RW-4, ft"),
    ("peak_relief_flow_gpm", "highest combined relief-well discharge, US gal/min"),
    ("peak_channel_stage_ft", "highest water-surface elevation in the channel reach of row 27, ft"),
    ("relief_volume_acre_ft", "volume discharged by the relief wells in 240 h, acre-ft")])


def r(n):
    return f"{traps[n]['max_shift_over_tol']:.1f}"


TRAPS = [
    ("mf6_behavior",
     "A plain SFR reach (RWID only) is solved by MF6 as a wide channel: the wetted perimeter is the width whatever the "
     "depth, so the wall friction of the 3-ft channel is ignored and the stage is 0.28 ft too low; the stated "
     f"hydraulic radius needs a cross-section table with vertical walls (shift {r(1)} tol on the stage)."),
    ("unit_conversion",
     "Manning's equation in SFR needs LENGTH_CONVERSION 3.28081 and TIME_CONVERSION 3600 for a model in feet and "
     f"hours; with the time conversion alone the stage is 0.44 ft too high ({r(2)} tol), with none it is absurd."),
    ("time_discretization",
     "The river stage must vary linearly between the hydrograph records (time series, short steps); holding it "
     "constant over each record interval (one stress period per record) changes the event volume by +13 % (start "
     f"value) or -10 % (end value), one time step per record by -10 % ({r(3)} tol)."),
    ("time_discretization",
     "MF6's adaptive time stepping is driven by solver iterations, not by accuracy: the step doubles every step up "
     "to DTMAX whatever the heads do; with DTMAX left at the period length the crest is stepped over (peak head "
     f"-1.6 ft, peak flow -15 %, {r(4)} tol)."),
    ("package_geometry",
     "The screens are open to layers 1-4 only (elevation 0 to -40 ft, half the sand); wells connected to all eight "
     f"layers discharge 76 % more and lower the head at RW-4 by 3.8 ft ({r(5)} tol)."),
    ("output_extraction",
     "The saved steps are unequal (0.25 h, later 2 h): the event volume must be accumulated with each step's own "
     f"length (or read as cumulative budget); the plain mean of the saved rates times 240 h is 2.8 times too large ({r(6)} tol)."),
    ("cell_vs_wellbore",
     "A relief well is a 0.5-ft well in a 50-ft cell; entered as a drain on the cells at the outlet level (no radial "
     f"head loss to the well bore) it discharges 67 % more ({r(7)} tol)."),
]
assert len(TRAPS) == len(traps) and all(traps[i + 1]["trap_type"] == t for i, (t, _) in enumerate(TRAPS))
assert all(tr["comfortable"] for tr in traps.values())

rec = {
    "id": TID, "tier": "H", "split": "test",
    "application": ["dam_seepage"],
    "models": ["GWF"], "couplings": ["MVR"],
    "packages": ["NPF", "STO", "CHD", "MAW", "SFR", "MVR", "ATS", "TS", "OBS"],
    "grid": ["DIS", "multilayer"],
    "category": ["transient_flow", "well_hydraulics"],
    "output": ["head", "flux_or_budget", "stage"],
    "features": ["transient", "heterogeneous", "anisotropic", "mixed_units", "input_files"],
    "trap_types": [t for t, _ in TRAPS], "traps": [s for _, s in TRAPS],
    "inputs": ["flood_hydrograph.csv", "relief_wells.csv"],
    "text": TEXT, "keys": model.KEYS, "tol": model.TOL,
    "why_unambiguous": (
        "Grid, layers, conductivities, storage, boundary cells, initial head, well radius, screen interval, outlet "
        "level and outlet loss, channel geometry, roughness, slope and the form of Manning's equation, the linear "
        "interpolation of the hydrograph and the adaptive time-step parameters are all stated; cells are given by "
        "coordinates and by index. Every key is defined as a peak over the 240 h or an accumulated volume. What is "
        "left open moves no key by more than 0.21 tol (time-series averaging LINEAR instead of LINEAREND, equal "
        "steps instead of adaptive ones, other ATS start values, one period per record, flowing-well smoothing "
        "length 0.01 to 0.25 ft, well-bore storage, solver iteration limit, well conductances computed by hand "
        "with Peaceman's effective radius); halving and quartering the maximum "
        "steps moves them by at most 0.17 tol, refining the prescribed grid (16.7-ft cells; 16 layers) by at most "
        "0.41 tol. A separate finite-difference solver that shares no code with MF6 reproduces head, flow and volume "
        "to 0.003 tol, and Manning's formula by hand reproduces the stage to 0.0001 ft."),
}
write_record(rec)

rr = ver["reference_run"]
w = ver["worst"]
c = ver["C_independent"]
verification = (
    f"Reference (MF6 6.8.1, 8 x 30 x 80 cells, ATS, {rr['nstep']} steps, no failed step, budget discrepancy 0.00 %): "
    f"peak head at RW-4 {ans['peak_head_rw4_ft']:.3f} ft at hour {rr['t_peak_head_h']:.2f} (crest of the river at hour 18), "
    f"peak relief flow {ans['peak_relief_flow_gpm']:.1f} gpm, peak stage {ans['peak_channel_stage_ft']:.4f} ft "
    f"(depth {rr['peak_depth_ft']:.3f} ft, walls 4 ft), volume {ans['relief_volume_acre_ft']:.3f} acre-ft. States: heads "
    f"of all cells at all {rr['n_saved_steps']} steps between {rr['head_range_all_cells_all_steps_ft'][0]:.2f} and "
    f"{rr['head_range_all_cells_all_steps_ft'][1]:.2f} ft (sand top at 0 ft: confined throughout), well levels at most "
    f"{max(rr['peak_well_heads_ft']):.1f} ft, channel stage {11.0 - ans['peak_channel_stage_ft']:.1f} ft below the "
    "well outlets (free discharge holds). "
    f"Time-step refinement (maximum steps halved, quartered): at most {w['A_time_step']:.2f} tol. "
    f"Grid refinement of the prescribed grid: 16 layers {ver['B_grid']['layers_16']['max_shift_over_tol']:.2f} tol "
    f"(flow +1.6 %), cells of 16.7 ft {ver['B_grid']['cells_16.7ft']['max_shift_over_tol']:.2f} tol (flow -1.3 %). "
    f"Independent checks: a separate finite-difference solver (numpy/scipy, backward Euler, wells as extra unknowns "
    f"with Thiem conductance and outlet loss) gives {c['finite_difference_solver']['values']['peak_head_rw4_ft']:.4f} ft, "
    f"{c['finite_difference_solver']['values']['peak_relief_flow_gpm']:.2f} gpm and "
    f"{c['finite_difference_solver']['values']['relief_volume_acre_ft']:.4f} acre-ft ({w['C_fd']:.4f} tol at most); "
    f"Manning's formula by hand for the rectangular section at the simulated peak flow gives a stage "
    f"{c['stage_hand_minus_mf6_ft']:+.5f} ft from MF6; the cumulative MAW budget of the listing gives the same volume "
    f"(relative difference {c['volume_listing_minus_obs_rel']:.1e}); channel outflow equals the well discharge. "
    f"Open choices (LINEAR instead of LINEAREND time series, equal steps without ATS, other ATS start values, one "
    f"period per hydrograph record, flowing-well smoothing length 0.01 to 0.25 ft, no well-bore storage, "
    f"OUTER_MAXIMUM 25, well conductances entered by hand (CONDEQN SPECIFIED) with MF6's effective radius "
    f"sqrt(A/8pi) = 9.97 ft: identical, with Peaceman's 0.14 x diagonal = 9.90 ft: "
    f"{ver['D_open_choices']['well_conductance_by_hand_peaceman_re_0.14_diagonal']['max_shift_over_tol']:.2f} tol): "
    f"at most {w['D_open_choices']:.2f} tol. "
    "Traps (shift over tol): " + ", ".join(f"{traps[i]['name']} {traps[i]['max_shift_over_tol']:.1f}" for i in sorted(traps)) + ". "
    "Evidence for the mf6_behavior trap: ref/HSS05/evidence/sfr_rectangular_reach.py; for the behaviour behind trap 4 (ATS grows the step by solver effort, not accuracy): ats_step_growth.py.")
write_key(TID, {"answer": {k: ans[k] for k in model.KEYS}, "reference_script": f"ref/{TID}/model.py",
                "verification": verification, "runtime_s": round(rr["wall_s_workflow"], 1)})
print(len(TEXT.split()), "words;", "smallest trap margin", min(t["max_shift_over_tol"] for t in traps.values()))
print(verification)

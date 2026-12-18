"""XSS12: the one source of the task text, the labels, the trap list and the key entry.
    python make_record.py     -> drafts/special_sites/records/XSS12.json and ref/XSS12/key_entry.json
(run after make_inputs.py, model.py, verify.py and traps/run_traps.py; then python drafts/special_sites/merge.py)
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import REF, INPUTS, answer_paragraph, write_record, write_key  # noqa: E402

TID = "XSS12"
HERE = REF / TID

KEYS = [
    ("median_travel_time_yr", "median travel time of the 1 538 particles, years"),
    ("fraction_older_50yr", "fraction of the particles with a travel time of more than 50 years, between 0 and 1"),
    ("wellfield_capture_fraction", "fraction of the particles that end at one of the wells, between 0 and 1"),
    ("river_net_gain_m3_per_d", "groundwater discharged into the river minus river water lost to the aquifer, m3/d"),
]
TOL = {"median_travel_time_yr": ["rel", 0.06], "fraction_older_50yr": ["abs", 0.012],
       "wellfield_capture_fraction": ["abs", 0.030], "river_net_gain_m3_per_d": ["rel", 0.03]}
INPUT_FILES = ["basin_outline.geojson", "river.geojson", "lake_shore.geojson", "layers.csv", "wells.csv", "release_points.csv"]

TEXT = """For its nitrate programme the regional water agency needs residence times and a water budget for the Rehbach alluvial basin. Please build a steady-state groundwater model of the basin with MODFLOW 6 and track water particles from the water table to the places where they leave the groundwater. The data are in `inputs/`; coordinates are metres in the local grid (x towards the east, y towards the north), elevations are metres above datum.

Files
- `basin_outline.geojson`: polygon of the basin (15.7 km2). The outline is impermeable bedrock except along the lake shore.
- `river.geojson`: line of the river from the point where it enters the basin (first vertex, at the western tip) to its mouth at the lake (last vertex), 6.93 km.
- `lake_shore.geojson`: line of the lake shore, the eastern part of the outline (2.12 km).
- `layers.csv`: the two layers; columns `layer`, `unit`, `bottom_m` (elevation of the layer bottom), `kh_max_m_per_s` and `kh_min_m_per_s` (largest and smallest horizontal hydraulic conductivity), `kv_m_per_s` (vertical hydraulic conductivity), `porosity` (effective porosity).
- `wells.csv`: the supply wells; columns `well_id`, `x_m`, `y_m`, `screen_top_m`, `screen_bottom_m` (elevations), `rate_m3_per_h` (pumping rate).
- `release_points.csv`: 1 538 release points for the particles on a 100 m lattice over the basin; columns `point_id`, `x_m`, `y_m`. Each point stands for one hectare.

Site
- The land surface is at about 75 m everywhere; use 75 m as the top of layer 1. Both layers are horizontal and extend over the whole basin. Layer 1 (alluvial sand and gravel) is unconfined; layer 2 (older gravel) stays fully saturated.
- In the alluvium the horizontal hydraulic conductivity is largest in the direction N 70 deg E (70 degrees clockwise from north, the direction of the valley) and smallest at right angles to it. Layer 2 has no horizontal anisotropy.
- Recharge is 240 mm per year everywhere. It enters layer 1 from above, at the water table.
- River: the stage is 61.0 m where the river enters the basin and falls linearly with the distance along the river to 53.0 m at its mouth. The river is 14 m wide; its bed is 0.5 m thick, has a vertical hydraulic conductivity of 2e-6 m/s and lies 1.5 m below the stage. The river exchanges water with layer 1 only, through the top of the cells it crosses, with a conductance in proportion to the length of river in each cell.
- Lake: the level is 53.0 m. Along the shore line the lake exchanges water with layer 1 through its bed, with a conductance of 1.0 m2/d per metre of shore.
- Wellfield: five wells, W-1 to W-5 in the downstream direction, stand in a straight line on the south bank of the river, 250 m from one well to the next and about 260 m from the river. They are screened in the older gravel and pump continuously at the rates in the file.

Model
- Use a Voronoi (DISV) grid that follows the outline, the same in both layers, with cells of no more than about 3 000 m2 on average (cell centres roughly 60 m apart, or closer).
- Particle tracking: release one particle on the water table at each release point and follow it, by advection with the porosities of the file, until it leaves the groundwater system. A particle leaves the system (a) at the river, when its path reaches the river bed, that is the top face of a river cell in which the river gains water (particles that pass below the river carry on); (b) at a well, when it enters the layer-2 cell that holds the well; (c) at the lake, when it enters a layer-1 cell on the shore line. Its travel time is the time from its release to that moment.

Please report: the median travel time of the 1 538 particles; the fraction of the particles with a travel time of more than 50 years; the fraction of the particles that end at one of the wells; and the net gain of the river from groundwater over its whole length in the basin, i.e. the groundwater discharged into the river minus the river water lost to the aquifer, in m3/d. One year is 365.25 days.

"""

TRAPS = [
    ("data_issue",
     "wells.csv lists W-4 at x = 1710, y = 3320, half a kilometre outside the basin: its x and y are interchanged (the "
     "wells stand in a line 250 m apart, so W-4 belongs at 3320, 1710). Used as given no cell contains the well; leaving "
     "it out raises the river gain by 27 % and lowers the capture fraction by 0.05; snapping it to the nearest cell "
     "(the northern edge of the basin) lowers the fraction older than 50 years by 0.021."),
    ("unit_conversion",
     "The well rates are in m3/h while the model runs in days (K in m/s, recharge in mm/yr, results in m3/d and years): "
     "rates entered as m3/d leave the wellfield with 4 % of its pumping (capture fraction 0.02 instead of 0.38, river "
     "gain more than doubled)."),
    ("mf6_behavior",
     "NPF accepts K22 and ANGLE1 without XT3D, but the standard two-point conductance cannot represent anisotropy that is "
     "not aligned with the connections of a Voronoi grid: without XT3D the river gain is 7 to 8 % too high on any mesh "
     "(the lake receives less) and the fraction older than 50 years 0.02 too high."),
    ("mf6_behavior",
     "For PRT every boundary flow is a sink or source spread inside the cell unless the flow package carries the "
     "auxiliary IFLOWFACE: a river without IFLOWFACE = -1 makes gaining river cells weak sinks, through which particles "
     "are passed by default. With stop zones at the wells and the lake the run then either gives travel times that are "
     "far too long (median about 65 % too long, fraction older than 50 years 0.45 instead of 0.26, on a mesh of 12 600 "
     "cells) or does not finish (reference mesh; particles circle inside weak-sink Voronoi cells), and without any stop "
     "option it never finishes. STOP_AT_WEAK_SINK, which stops a particle in the first gaining river cell it enters, "
     "happens to stay within the tolerances here."),
    ("mf6_behavior",
     "IFLOWFACE defaults to 0 also for recharge: it is then a source inside the cell, the vertical velocity at the water "
     "table is zero and particles released on it stay near the top of the aquifer (median travel time about 45 % too "
     "long, capture fraction about 0.29 instead of 0.38)."),
    ("default_values",
     "NPF ICELLTYPE defaults to 0 (confined): layer 1 then counts with its full 40 m instead of the 18 to 26 m below the "
     "water table, which nearly doubles its transmissivity and water volume (median travel time 39 % too long, river "
     "gain 10 % too low)."),
    ("output_extraction",
     "The RIV budget holds flows in both directions: the river gains about 4 430 m3/d but also loses about 930 m3/d in "
     "its upper reach and at the wellfield; the 'OUT' total alone overstates the net gain by 27 %."),
    ("sign_convention",
     "ANGLE1 is measured counter-clockwise from the x axis (east), the bearing N 70 deg E clockwise from north: ANGLE1 "
     "is 20, not 70 degrees (with 70 the river gain is 24 % too high and the median travel time 12 % too short)."),
]

WHY = (
    "Geometry comes from the files; every other number (top, recharge, anisotropy direction, river stage, width, bed, "
    "lake level and conductance, year length) is in the text, as are the boundary types (river and lake head-dependent "
    "with stated conductances per length, outline impermeable), the layer in which each feature acts, where recharge "
    "and river leakage cross the cell (top face), where particles start, the three rules for leaving the system, and "
    "the exact definition of each reported number (all 1 538 particles in the denominators; net gain = gains minus "
    "losses). The mesh is the solver's: fourteen Voronoi meshes that meet the stated requirement (largest triangle 350 "
    "to 2 500 m2, three random seeds, different angle limits, a refined band) move no key by more than half its "
    "tolerance, and a structured-grid model converges to the same numbers. The data problem has one repair: the stated "
    "line of wells (250 m spacing, south bank, 260 m from the river) puts W-4 exactly at the interchanged coordinates; "
    "leaving the well out contradicts 'five wells ... pump continuously', and a point outside the outline cannot be "
    "modelled."
)

EXPECTED_ISSUES = [{
    "description": "wells.csv: well W-4 is listed at x = 1710, y = 3320, which lies outside the basin outline (and not "
                   "on the stated line of wells); its x and y are interchanged; used x = 3320, y = 1710.",
    "keywords": [["W-4", "W4", "W 4", "well 4", "fourth well", "well no. 4", "well number 4", "well #4"],
                 ["swap", "interchang", "transpos", "revers", "exchang", "switch", "flip", "mixed up", "outside", "beyond",
                  "not inside", "not within", "coordinate", "location", "position", "x and y", "x/y", "misplac", "3320"]],
}]


def main():
    ans = json.loads((HERE / "answer.json").read_text())
    ver = json.loads((HERE / "verify.json").read_text())
    st = json.loads((HERE / "reference_state.json").read_text())
    tr = [json.loads(p.read_text()) for p in sorted((HERE / "traps").glob("trap*.json"))]
    assert len(tr) == len(TRAPS) and [t["trap_type"] for t in tr] == [t for t, _ in TRAPS] and all(t["proven"] for t in tr)
    assert ver["tol"] == TOL and ver["reference"] == ans
    assert all((INPUTS / TID / f).exists() for f in INPUT_FILES)
    text = TEXT + answer_paragraph(KEYS)
    rec = {
        "id": TID, "tier": "X", "split": "test",
        "application": ["groundwater_age", "capture_protection", "regional_budget"],
        "models": ["GWF", "PRT"],
        "couplings": ["GWF-PRT", "FMI"],
        "packages": ["DISV", "NPF", "RCH", "RIV", "GHB", "WEL", "FMI", "MIP", "PRP"],
        "grid": ["DISV", "multilayer"],
        "category": ["particle_tracking", "steady_flow"],
        "output": ["travel_time", "capture_fraction", "flux_or_budget"],
        "features": ["irregular_domain", "input_files", "hidden_issue", "coupled_models", "anisotropic", "heterogeneous", "mixed_units"],
        "trap_types": [t for t, _ in TRAPS],
        "traps": [s for _, s in TRAPS],
        "inputs": INPUT_FILES,
        "text": text,
        "keys": [k for k, _ in KEYS],
        "tol": TOL,
        "why_unambiguous": WHY,
    }
    write_record(rec)
    sp, w = ver["mesh_spread"], ver["worst_shift_over_tol"]
    ex = ver["independent_checks"]["structured_grid_extrapolated_to_zero_cell_size"]
    wb = ver["independent_checks"]["water_balance_m3_per_d"]
    ud = ver["uncorrected_data"]
    verification = (
        f"Reference (model.py; Voronoi mesh of {st['_ncpl']} cells per layer, mean cell {st['_cell_area_mean_max'][0]:.0f} m2; "
        f"{st['_wall_s_script']:.0f} s): median travel time {ans['median_travel_time_yr']:.2f} yr, fraction older than 50 yr "
        f"{ans['fraction_older_50yr']:.4f}, capture fraction {ans['wellfield_capture_fraction']:.4f}, river net gain "
        f"{ans['river_net_gain_m3_per_d']:.0f} m3/d (gross gain {st['_river_gross_gain_m3_per_d']:.0f}, loss {st['_river_loss_m3_per_d']:.0f}). "
        f"State: water table {st['_head_l1_min_max'][0]:.1f}-{st['_head_l1_min_max'][1]:.1f} m inside layer 1 (bottom 35 m, top 75 m), "
        f"layer 2 full, no river cell with the head below the bed, no lake inflow, budget error {abs(st['_budget_error_pct']):.2f} %; "
        f"particles: {st['_n_well_river_lake_other'][0]} wells / {st['_n_well_river_lake_other'][1]} river (top face, istatus 2) / "
        f"{st['_n_well_river_lake_other'][2]} lake / {st['_n_well_river_lake_other'][3]} elsewhere, none timed out. "
        f"Meshes: {sp['median_travel_time_yr']['n']} Voronoi meshes that meet the requirement (largest triangle 350-2500 m2, angle limit "
        f"20-30 deg, 3 random seeds, refined band): median {sp['median_travel_time_yr']['min']:.2f}-{sp['median_travel_time_yr']['max']:.2f} yr, "
        f"older than 50 yr {sp['fraction_older_50yr']['min']:.4f}-{sp['fraction_older_50yr']['max']:.4f}, capture "
        f"{sp['wellfield_capture_fraction']['min']:.4f}-{sp['wellfield_capture_fraction']['max']:.4f}, river gain "
        f"{sp['river_net_gain_m3_per_d']['min']:.0f}-{sp['river_net_gain_m3_per_d']['max']:.0f} m3/d; worst shift/tol "
        f"{w['meshes_meeting_the_requirement']:.2f} (three meshes coarser than asked: {w['meshes_coarser_than_asked']:.2f}). "
        "Independent check of all four keys: structured grid of square cells (DIS, XT3D, Pollock tracking) at 40, 25 and 20 m, "
        "extrapolated to zero cell size: "
        + "; ".join(f"{k} {ex[k]['extrapolated']:.4g} (shift/tol {ex[k]['shift_over_tol']:.2f})" for k in TOL) +
        f" (worst single structured grid {w['structured_alternative']:.2f}). Water balance: recharge {wb['recharge']:.0f} - wells {wb['wells']:.0f} "
        f"- lake {wb['lake']:.0f} = {wb['recharge_minus_wells_minus_lake']:.0f} m3/d = river net gain. "
        f"Open choices (Newton, STOP_AT_WEAK_SINK instead of stop zones, river conductance from equal lengths): worst shift/tol {w['open_choices']:.2f}. "
        "Data problem: W-4 as given is 508 m outside the basin (no cell); dropped: shift/tol "
        + ", ".join(f"{k} {v:.1f}" for k, v in ud["w4_dropped"]["shift_over_tol"].items()) + "; snapped to the nearest cell: "
        + ", ".join(f"{k} {v:.1f}" for k, v in ud["w4_snapped_to_nearest_cell"]["shift_over_tol"].items()) + ". "
        "Traps (max shift/tol): " + ", ".join(f"{t['name']} {min(t['max_shift_over_tol'], 999):.1f}" for t in tr) + ". "
        "Evidence models (XT3D and anisotropy on a Voronoi grid; river as internal sink in PRT): evidence/mf6_evidence.txt."
    )
    write_key(TID, {"answer": ans, "verification": verification, "runtime_s": round(st["_wall_s_script"], 1),
                    "expected_issues": EXPECTED_ISSUES})
    print(text)
    print()
    print(verification)
    print(len(text.split()), "words")


if __name__ == "__main__":
    main()

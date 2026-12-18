"""HSS07: the one source of the task text, the labels, the trap list and the key entry.
    python make_record.py     -> drafts/special_sites/records/HSS07.json and ref/HSS07/key_entry.json
(run after model.py, verify.py and traps/run_traps.py; then python drafts/special_sites/merge.py)
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import REF, answer_paragraph, write_record, write_key  # noqa: E402

TID = "HSS07"
HERE = REF / TID

KEYS = [
    ("mean_age_pumped_water_yr", "steady-state mean age of the water pumped by PW-3 from the direct age simulation, years"),
    ("median_travel_time_yr", "median travel time of the captured particles, years"),
    ("area_100yr_zone_ha", "area represented by the captured particles with a travel time below 100 years, hectares"),
]
TOL = {"mean_age_pumped_water_yr": ["rel", 0.04], "median_travel_time_yr": ["rel", 0.04], "area_100yr_zone_ha": ["rel", 0.06]}

TEXT = """We are updating the wellhead-protection file for our supply well PW-3 and need to know how old the water is that it pumps. Please estimate this in two independent ways with MODFLOW 6: by a direct simulation of groundwater age and by particle tracking. Our reviewer will rebuild the model, so please keep exactly to the set-up below. Lengths are in metres and times in days; one year is 365.25 days.

Model area and grid. The model area is a rectangle of 4 800 m (x, towards the east) by 3 200 m (y, towards the north) with the origin (0, 0) at its south-west corner. The plan-view grid is a vertex (DISV) grid, the same in every layer. It starts from square base cells of 100 m (48 columns, 32 rows). Every base cell inside the rectangle 1 200 <= x <= 2 400, 800 <= y <= 2 000 is divided into four cells of 50 m, and every 50 m cell inside the rectangle 1 600 <= x <= 2 000, 1 200 <= y <= 1 600 is divided again into four cells of 25 m. This gives 2 160 cells per layer (1 392 of 100 m, 512 of 50 m and 256 of 25 m). The four sides and the base of the model are impermeable.

Layers. All surfaces are horizontal: land surface at 45 m, layer bottoms at 20, 10, 4, -4, -12 and -20 m (six layers).
- Layers 1 and 2, upper sand: horizontal hydraulic conductivity 12 m/d, vertical 1.2 m/d, porosity 0.30. The upper sand is unconfined; the water table lies in layer 1.
- Layer 3, silt: horizontal and vertical hydraulic conductivity 0.004 m/d, porosity 0.40. Inside the rectangle 600 <= x <= 1 000, 1 800 <= y <= 2 400 (24 base cells) the silt is missing and layer 3 has the properties of the upper sand.
- Layers 4 to 6, lower gravel: horizontal hydraulic conductivity 30 m/d, vertical 3 m/d, porosity 0.22; confined.

Flow is steady.
- Recharge is 0.0003 m/d everywhere. It reaches the groundwater at the water table, that is, it enters the cells of layer 1 through their upper face.
- The river along the eastern edge is a fixed head of 30.0 m in layer 1 in the 32 cells of the easternmost column (4 700 <= x <= 4 800).
- Well PW-3 stands at x = 1 837.5 m, y = 1 412.5 m (the centre of a 25 m cell) and is screened over the whole lower gravel: it takes 360 m3/d from each of layers 4, 5 and 6 (1 080 m3/d in total).

1. Direct age. Simulate age as a solute that all groundwater gains at a rate of 1 day per day (a zero-order source); recharge enters with age zero. Use the porosities above, upstream weighting for advection, a longitudinal dispersivity of 5 m, a horizontal transverse dispersivity of 0.5 m, a vertical transverse dispersivity of 0.05 m and an effective molecular diffusion coefficient of 0.0001 m2/d. Report the steady-state mean age of the pumped water: the mean of the ages in the three cells that hold the well, weighted with their pumping rates. Steady state means here that this age does not change by more than 0.2 % when the simulated time is doubled.

2. Particle tracking (advection only, same porosities). Release one particle on the water table at every point of a regular lattice of 96 x 64 points with a spacing of 50 m in x and in y, the first point at x = 12.5 m, y = 12.5 m (so x = 12.5, 62.5, ..., 4 762.5 m and y = 12.5, 62.5, ..., 3 162.5 m; 6 144 particles, each standing for 2 500 m2 of recharge area). Follow every particle until it leaves the groundwater system, however long that takes. A particle counts as captured by PW-3 at the moment it first enters one of the three cells that hold the well, and its travel time is the time from its release to that moment. Report (a) the median travel time of the captured particles and (b) the area of the 100-year zone of the well: the number of captured particles with a travel time of less than 100 years, multiplied by 2 500 m2, in hectares.

"""

TRAPS = [
    ("mf6_behavior",
     "PRT treats recharge as a source spread inside the cell unless the RCH package of the flow model carries the auxiliary "
     "IFLOWFACE = -1 (top face): without it the vertical velocity at the water table is zero and particles released there "
     "stay on it (they sink only through round-off; median travel time 615 instead of 118 years, no particle below 100 "
     "years); starting the particles deeper instead gives -6 % on the median and +17 % on the zone area."),
    ("weak_sink",
     "By default PRT lets particles pass through weak-sink cells: the well cells of layers 4 and 5 hand a little water down "
     "to the next well cell, so particles drift through them for years and end only in the layer-6 cell (median +11 %, "
     "100-year zone -34 %); capture at first entry needs ISTOPZONE with IZONE on the well cells, or STOP_AT_WEAK_SINK."),
    ("mf6_behavior",
     "PRT terminates every particle at the end of the simulation (istatus 10) unless EXTEND_TRACKING is set: with the "
     "1-day steady period of the flow model nothing reaches the well, and with a 200-year period the slow particles are "
     "lost and the median is 9.5 % too low."),
    ("default_values",
     "NPF ICELLTYPE defaults to 0 (confined): layer 1 then counts with its full 25 m instead of the 10 to 14 m below the "
     "water table, which adds water volume and transmissivity (mean age +26 %, median travel time +33 %, zone -62 %)."),
    ("time_discretization",
     "A GWT model has no steady-state option and the simulated age cannot exceed the simulated time: the run must be "
     "long enough for the age at the well to stop rising (about 1 000 years); after 200 years it is 14 % too low, after "
     "100 years 40 %."),
    ("grid_numbering",
     "Cell numbers of a nested vertex grid follow the order in which the cells were written, not row * ncol + column of "
     "the base grid: river cells, well cells and property zones must be found from coordinates; with base-grid index "
     "arithmetic the river and the well land in other cells (mean age +32 %, median +53 %)."),
]

WHY = (
    "The grid is prescribed cell by cell (the stated cell counts 1 392 / 512 / 256 check it), all layers, properties, "
    "boundary types and cells, the well split, the age source, the age of recharge, the advection scheme, the dispersivities, "
    "the release lattice, the place where recharge enters (top face), the capture rule (first entry into a well cell), the "
    "tracking duration (until the particle leaves) and each reported statistic are stated. The river only gains (inflow 0), "
    "so no inflow age is open. What is left open moves no key by more than 0.1 x tol (verify.json, open_choices): XT3D or "
    "Newton in the flow model, VARIABLECV, all layers convertible, looser flow closure, XT3D off in DSP, time stepping of "
    "the transport run once steady, three ways of starting particles on the water table, STOP_AT_WEAK_SINK instead of a "
    "stop zone, cell numbering, Gridgen instead of a hand-built grid. Even TVD instead of the stated upstream scheme "
    "changes the mean age by only -0.35 %, and a solver who models the same site on a uniform 25 m structured grid stays "
    "within 0.25 x tol."
)


def main():
    ans = json.loads((HERE / "answer.json").read_text())
    ver = json.loads((HERE / "verify.json").read_text())
    st = json.loads((HERE / "reference_state.json").read_text())
    traps = sorted((HERE / "traps").glob("trap*.json"))
    assert len(traps) == len(TRAPS)
    tr = [json.loads(p.read_text()) for p in traps]
    assert [t["trap_type"] for t in tr] == [t for t, _ in TRAPS] and all(t["proven"] for t in tr)
    assert ver["tol"] == TOL and ver["reference"] == ans
    text = TEXT + answer_paragraph(KEYS)
    rec = {
        "id": TID, "tier": "H", "split": "test",
        "application": ["groundwater_age", "capture_protection", "refinement_multimodel"],
        "models": ["GWF", "GWT", "PRT"],
        "couplings": ["GWF-GWT", "GWF-PRT", "FMI"],
        "packages": ["DISV", "NPF", "RCH", "CHD", "WEL", "ADV", "DSP", "MST", "SSM", "FMI", "MIP", "PRP"],
        "grid": ["DISV", "multilayer"],
        "category": ["solute_transport", "particle_tracking", "steady_flow"],
        "output": ["concentration", "flow_weighted_concentration", "travel_time"],
        "features": ["coupled_models", "irregular_domain", "heterogeneous"],
        "trap_types": [t for t, _ in TRAPS],
        "traps": [s for _, s in TRAPS],
        "text": text,
        "keys": [k for k, _ in KEYS],
        "tol": TOL,
        "why_unambiguous": WHY,
    }
    write_record(rec)
    r, o, c = ver["refinement"], ver["open_choices"], ver["independent_checks"]
    pct = lambda name, k: 100 * (r[name]["answers"][k] / ans[k] - 1)
    verification = (
        f"Reference (model.py, 3 chained MF6 runs, {st['_wall_s_script']:.0f} s): mean age {ans['mean_age_pumped_water_yr']:.2f} yr, "
        f"median travel time {ans['median_travel_time_yr']:.2f} yr, 100-year zone {ans['area_100yr_zone_ha']:.2f} ha "
        f"({st['_n_well']} of 6144 particles captured, all others end at the river; no particle timed out). State: water table "
        f"{st['_h_min_l1']:.1f}-{st['_h_max_l1']:.1f} m inside layer 1 (bottom 20 m, top 45 m), deeper layers full, river inflow 0, "
        f"budget error {abs(st['_budget_error_pct']):.2f} %, ages {st['_age_min_d'] / 365.25:.0f}-{st['_age_max_yr']:.0f} yr (none negative), "
        f"age steady (change over the last 10 % of the 4000-yr run {st['_age_change_last10pct']:.1e}). "
        "Refinement (shift of mean age / median / zone area in %): layers x2 "
        f"{pct('vertical_x2', 'mean_age_pumped_water_yr'):+.2f} / {pct('vertical_x2', 'median_travel_time_yr'):+.2f} / {pct('vertical_x2', 'area_100yr_zone_ha'):+.2f}; "
        f"layers x3 {pct('vertical_x3', 'mean_age_pumped_water_yr'):+.2f} / {pct('vertical_x3', 'median_travel_time_yr'):+.2f} / {pct('vertical_x3', 'area_100yr_zone_ha'):+.2f}; "
        f"cells x3 in plan {pct('horizontal_x3', 'mean_age_pumped_water_yr'):+.2f} / {pct('horizontal_x3', 'median_travel_time_yr'):+.2f} / {pct('horizontal_x3', 'area_100yr_zone_ha'):+.2f}; "
        f"both {pct('horizontal_x3_vertical_x2', 'mean_age_pumped_water_yr'):+.2f} / {pct('horizontal_x3_vertical_x2', 'median_travel_time_yr'):+.2f} / {pct('horizontal_x3_vertical_x2', 'area_100yr_zone_ha'):+.2f}; "
        f"transport steps halved and horizon doubled: no change; 25 m lattice {pct('lattice_25m', 'median_travel_time_yr'):+.2f} / {pct('lattice_25m', 'area_100yr_zone_ha'):+.2f} "
        f"(worst shift/tol {ver['worst_shift_over_tol']['refinement']:.2f}). "
        "Independent checks: (mean age) balance of age, sum(outflow x age) = water volume of the model to "
        f"{abs(c['age_balance']['relative_difference']):.0e}; flux-weighted mean travel time of the captured particles "
        f"{c['mean_age_vs_particles']['prt_mean_travel_time_captured_yr']:.1f} yr vs {ans['mean_age_pumped_water_yr']:.1f} yr "
        f"({100 * c['mean_age_vs_particles']['relative_difference']:+.1f} %). (median, zone) the same site on a uniform structured 25 m "
        f"DIS grid: shift/tol {ver['other']['uniform_dis_25m']['shift_over_tol']['mean_age_pumped_water_yr']:.2f} / "
        f"{ver['other']['uniform_dis_25m']['shift_over_tol']['median_travel_time_yr']:.2f} / {ver['other']['uniform_dis_25m']['shift_over_tol']['area_100yr_zone_ha']:.2f}; "
        "first entry into a well cell read from the full pathlines of a run without stop option reproduces median and zone "
        f"exactly ({c['first_entry_from_pathlines']['median_travel_time_yr']:.2f} yr, {c['first_entry_from_pathlines']['area_100yr_zone_ha']:.2f} ha); "
        f"captured recharge / pumping = {c['captured_recharge_over_pumping']:.3f}; mean travel time of all particles "
        f"{c['particle_volume_balance']['mean_travel_time_all_particles_yr']:.1f} yr vs water volume / recharge "
        f"{c['particle_volume_balance']['water_volume_over_recharge_yr']:.1f} yr. "
        f"Open choices (13 variants, incl. Gridgen grid, random cell numbering, XT3D, Newton, TVD): worst shift/tol {ver['worst_shift_over_tol']['open_choices']:.2f}. "
        "Traps (max shift/tol): " + ", ".join(f"{t['name']} {min(t['max_shift_over_tol'], 999):.1f}" for t in tr) + ". "
        "Evidence models for the PRT behaviour (IFLOWFACE, EXTEND_TRACKING, weak sink): evidence/prt_evidence.txt."
    )
    write_key(TID, {"answer": ans, "verification": verification, "runtime_s": round(st["_wall_s_script"], 1)})
    print(text)
    print()
    print(verification)
    print(len(text.split()), "words")


if __name__ == "__main__":
    main()

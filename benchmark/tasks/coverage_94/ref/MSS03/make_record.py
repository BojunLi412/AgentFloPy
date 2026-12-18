"""MSS03: the one source of the task text, the record and the key entry.  python make_record.py"""
import sys, json
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import REF, answer_paragraph, write_record, write_key

TID = "MSS03"
KEYS = ["median_travel_time_well_yr", "median_travel_time_brook_yr", "travel_time_site_a_yr"]
TOL = {k: ["rel", 0.04] for k in KEYS}

TEXT = """I am a hydrogeologist with the regional water authority and I am preparing the source-protection file for the Alder valley. I need groundwater ages, as advective travel times from the water table, for our supply well and for Mill Brook. Please compute them with a steady-state MODFLOW 6 flow model and forward particle tracking (the PRT model), built as described below.

The valley fill is 2,400 m long (x, from the groundwater divide at x = 0 in the west to Mill Brook in the east) and 1,600 m wide (y, from south to north). The western end, both valley sides and the base are impermeable. Elevations are in metres above datum. From top to bottom:
- sand, from the land surface (use 60 m as the model top) down to 40 m: horizontal hydraulic conductivity 2 m/d, vertical 0.2 m/d, effective porosity 0.30. It is unconfined and holds the water table.
- silt, 40 to 35 m: horizontal hydraulic conductivity 0.05 m/d, vertical 0.005 m/d, effective porosity 0.40.
- gravel, 35 to 15 m: horizontal hydraulic conductivity 40 m/d, vertical 4 m/d, effective porosity 0.25.
Recharge of 250 mm/yr reaches the water table over the whole area. Mill Brook runs along the eastern edge and holds the water table there at 50.0 m. The supply well at (x, y) = (1225, 825) m is screened over the full thickness of the gravel and pumps 40 m3/h around the clock. Conditions are steady.

Grid: cells of 50 m by 50 m (48 columns, 32 rows; row 1 is the northernmost row, column 1 the westernmost column) and one model layer per unit, three layers in all. The brook is a fixed head of 50.0 m in the 32 top-layer cells of column 48. The well is in layer 3, row 16, column 25.

Particles: release one particle at the water table at the centre of every top-layer cell that is not a brook cell (1,504 release points) and follow it through the steady flow field until it reaches the well or the brook. A release point belongs to the well if its particle ends in the well cell, and to the brook if it ends in one of the brook cells. Its travel time runs from the release until the particle enters that cell. Take one year as 365.25 days.

Please report:
- `median_travel_time_well_yr`: the median travel time of the release points that belong to the well;
- `median_travel_time_brook_yr`: the median travel time of the release points that belong to the brook;
- `travel_time_site_a_yr`: the travel time of the release point at site A, the former fuel depot at (425, 1175) m (row 9, column 9).
A median is the ordinary sample median (as numpy.median: with an even number of values, the mean of the two middle ones).

""" + answer_paragraph([
    ("median_travel_time_well_yr", "years"),
    ("median_travel_time_brook_yr", "years"),
    ("travel_time_site_a_yr", "years")])

TRAPS = [
    ("mf6_behavior",
     "PRT takes the flow of a boundary package as a source or sink inside the cell unless that package carries an "
     "auxiliary variable named exactly IFLOWFACE (-1 = top face). Without it on the recharge package the vertical "
     "velocity at the water table is zero, the particles creep along the top of the slow sand and the travel times "
     "come out about 20 times too long (876 / 292 / 935 years), with every particle still ending normally in an "
     "outlet."),
    ("default_values",
     "By default PRT stops every particle at the end of the last time step of the simulation (status 10). With the "
     "usual single 1-day steady-state step no particle has reached an outlet; with a 50-year period 692 particles are "
     "cut off and the medians of the rest are 16 % and 63 % too low. EXTEND_TRACKING (or a period longer than the "
     "longest travel time, 164 years) is needed. The 1-day case cannot be overlooked (no key can be computed); the "
     "pitfall is silent only for a single period that is long but shorter than the longest travel time."),
    ("unit_conversion",
     "Recharge in mm/yr, pumping in m3/h, conductivity in m/d and answers in years of 365.25 d. A model in metres and "
     "days with the well rate left as 40 (m3/d) has a well that captures no particle, and site A drains to the brook "
     "after 72 years instead of to the well after 49.5 years."),
]


def main():
    ans = json.loads((REF / TID / "answer.json").read_text())
    ver = json.loads((REF / TID / "verify.json").read_text())
    rec = {
        "id": TID, "tier": "M", "split": "test",
        "application": ["groundwater_age", "capture_protection"],
        "models": ["GWF", "PRT"], "couplings": ["GWF-PRT"],
        "packages": ["NPF", "RCH", "CHD", "WEL", "PRP", "MIP"],
        "grid": ["DIS", "multilayer"],
        "category": ["particle_tracking", "steady_flow"],
        "output": ["travel_time"],
        "features": ["heterogeneous", "anisotropic", "coupled_models", "mixed_units"],
        "trap_types": [t for t, _ in TRAPS], "traps": [s for _, s in TRAPS],
        "text": TEXT, "keys": KEYS, "tol": TOL,
        "why_unambiguous": (
            "The method (forward particle tracking with PRT), the grid, the layers, all properties, the boundary cells, "
            "the release points (centre of each of the 1,504 non-brook top cells, at the water table), the rule that "
            "assigns a release point to the well or the brook, the start and the end of the travel time (entry into "
            "the end cell), the statistic (sample median) and the length of a year are all stated. In the prescribed "
            "model the well cell and the brook cells take all the water that enters them, so every particle stops "
            "the moment it enters one of them (no weak sink, no particle left over: 563 to the well, 941 to the "
            "brook). Everything left open was run (NEWTON, VARIABLECV, default solver closure, release by absolute "
            "elevation, a long period instead of EXTEND_TRACKING, several time steps, STOP_AT_WEAK_SINK, the brook "
            "flow put on the top face): no key moves by more than 0.1 of its tolerance; a 3 x 3 finer grid with 9 "
            "layers changes the keys by at most 0.4 %."),
    }
    write_record(rec)
    ind = ver["independent"]["python_pollock_tracker"]
    rf = ver["refinement"]
    pct = lambda d, k: 100 * d[k]["rel_diff"]
    verification = (
        "Reference: GWF (DIS 3 x 32 x 48, 50 m cells, top layer convertible) and PRT in one simulation; recharge "
        "with IFLOWFACE = -1, PRP with LOCAL_Z (z = 1, the water table) and EXTEND_TRACKING; tight closure; MF6 budget "
        f"discrepancy 0.00 %. Answers: well {ans[KEYS[0]]:.3f} yr, brook {ans[KEYS[1]]:.3f} yr, site A "
        f"{ans[KEYS[2]]:.3f} yr (ends in the well). State: all 1,504 particles end with status 5 (cell without exit "
        "face) in the well cell (563) or a brook cell (941); water table 50.0 to 57.1 m (model top 60 m), at least "
        "10 m of saturated sand; recharge 2628.3 m3/d = well 960 + brook 1613.6 + 54.8 m3/d of recharge on the 32 "
        "fixed-head cells that MF6 does not count. "
        "Independent check of all three keys: Pollock tracking written in Python (pollock_check.py) on the "
        f"cell-by-cell flows of the GWF run: {ind[KEYS[0]]['value']:.3f} / {ind[KEYS[1]]['value']:.3f} / "
        f"{ind[KEYS[2]]['value']:.3f} yr, same destination for all 1,504 points, 99.7 % of the single travel times "
        "within 1 %. Analytical limit: evidence/prt_strip.py (strip with uniform recharge; PRT reproduces the exact "
        "travel time 10,797 d and arrival depth when the recharge has IFLOWFACE = -1). "
        f"Refinement (grid and layers are prescribed): 16.7 m cells {pct(rf['cells_16.7m'], KEYS[0]):+.1f} / "
        f"{pct(rf['cells_16.7m'], KEYS[1]):+.1f} / {pct(rf['cells_16.7m'], KEYS[2]):+.1f} %; 9 layers "
        f"{pct(rf['9_layers'], KEYS[0]):+.1f} / {pct(rf['9_layers'], KEYS[1]):+.1f} / {pct(rf['9_layers'], KEYS[2]):+.1f} %; "
        f"both {pct(rf['cells_16.7m_and_9_layers'], KEYS[0]):+.1f} / {pct(rf['cells_16.7m_and_9_layers'], KEYS[1]):+.1f} / "
        f"{pct(rf['cells_16.7m_and_9_layers'], KEYS[2]):+.1f} % (at most "
        f"{max(d['max_diff_over_tol'] for d in rf.values()):.2f} tol). "
        f"Open choices ({len(ver['open_choices'])} runs, see verify.json): at most "
        f"{ver['open_choices_max_diff_over_tol']:.2f} tol. "
        "IMS presets as a solver might leave them (flopy default arguments, SIMPLE, MODERATE, COMPLEX): at most "
        f"{ver['solver_presets_max_diff_over_tol']:.2f} tol. "
        "Traps (traps/): recharge without IFLOWFACE 489 tol (876 / 292 / 935 yr); no EXTEND_TRACKING with a 1-day "
        "step: no key can be evaluated, with a 50-year period 15.8 tol; well rate not converted: no particle reaches "
        "the well and site A shifts by 11 tol.")
    write_key(TID, {"answer": {k: ans[k] for k in KEYS}, "verification": verification, "runtime_s": 3})
    print("record and key entry written;", len(TEXT.split()), "words")


if __name__ == "__main__":
    main()

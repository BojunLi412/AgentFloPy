"""XSU09 trap runs. One JSON file per listed trap with the shift of every key relative to its tolerance."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import model as m  # noqa: E402
from common import record  # noqa: E402

if __name__ == "__main__":
    a, _ = m.analyse(stop_weak=False)
    record(HERE, "01_weak_sink_pass_through", "weak_sink",
           "the wellfield wells are weak sinks in their 400 ft cells; with the PRT default the particles pass through these "
           "cells and none is counted as captured", a)
    a, _ = m.analyse(iflowface=False)
    record(HERE, "02_mf6_behavior_iflowface", "mf6_behavior",
           "recharge of the delivered model has no IFLOWFACE, so PRT treats it as a source distributed over the cell volume: "
           "particles started at the water table have no downward velocity, stay in the slow alluvium and miss the 25 years", a)
    a, _ = m.analyse(river_key="river_all_cfs")
    record(HERE, "03_mf6_behavior_two_riv_packages_summed", "mf6_behavior",
           "the budget file holds two records with the text RIV (packages RIVER and CREEK, told apart only by the package "
           "name in the record header); both are summed, so Mill Creek is included in the river discharge", a)
    a, _ = m.analyse(river_key="river_first_cfs")
    record(HERE, "03b_mf6_behavior_two_riv_packages_first_record_after_flopy_rewrite", "mf6_behavior",
           "the first RIV record is taken for the river. Which package comes first depends on the order in the name file: "
           "RIVER in the delivered model, CREEK after flopy has loaded and rewritten the simulation (this run)", a)
    a, _ = m.analyse(correct_issue=False)
    record(HERE, "04_data_issue_porosity_percent", "data_issue",
           "porosity range 22 to 30 used as a fraction (and 26 for the base case): velocities 100 times too small", a)
    a, _ = m.analyse(in_per_yr=1.0 / 12.0 / 365.25 * 12.0)
    record(HERE, "05_unit_conversion_recharge", "unit_conversion",
           "recharge range in in/yr converted to ft/d without the 12 inches per foot (taken as ft/yr)", a)
    # objective: worst case guessed instead of searched: fastest flow = highest K, highest recharge, lowest porosity
    rng = m.read_ranges()
    ref, det = m.analyse()
    guess = m.simulate(dict(k_mult=rng["k_mult"][1], recharge=rng["recharge"][1], porosity=rng["porosity"][0], ghb_head=rng["ghb_head"][1]))
    a = dict(ref); a["capture_worst"] = guess["frac"]
    record(HERE, "06_objective_definition_worst_case_guessed", "objective_definition",
           "worst case taken as the 'fastest' corner (high K, high recharge, low porosity, high boundary head) instead of the "
           "largest of all 16 combinations; the response is not monotone in K", a)
    a, _ = m.analyse(frac_key="frac_status3")
    record(HERE, "07_output_extraction_status_code", "output_extraction",
           "captured particles identified by termination status 3 (weak sink) instead of by the cell of termination: the "
           "particles that end in river, creek and irrigation-well cells are counted too", a)

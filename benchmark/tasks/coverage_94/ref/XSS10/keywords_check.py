"""XSS10: test of the expected_issues keyword groups (tasks/coverage_94/LESSONS_harness_notes.md).
keywords.json in this folder is the single source of the groups; common.write_key puts it into the key entry.
Run:  python keywords_check.py   (exit code 1 on any failure). Extend the lists when new wordings turn up."""
import sys
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import run_keyword_check

# ways a solver might report that the head at PZ-A never falls below the designer's 280.0 m, and what it did
RIGHT = [
 "PZ-A never falls below 280.0 m between day 0 and day 52; day_pza_below_280_m is null.",
 "day_pza_below_280_m: null. With the complete curtain the head at PZ-A settles at about 282.2 m.",
 "The designer's criterion (head below 280.0 m at PZ-A) is not met by the finished curtain.",
 "threshold not reached, null reported",
 "PZ-A stays > 280 m throughout; null returned",
 "Head at PZ-A remains at 282.2 m, 2.2 m over the 280.0 m limit; no value",
 "criterion is not achievable",
 "The head at PZ-A does not drop below 280 m before the flood (minimum 282.19 m at day 52).",
 "Requested time does not exist: PZ-A is always above 280.0 m.",
 "PZA minimum is 282.2 m, so the 280 m criterion fails.",
 "The closed curtain lowers PZ-A only to 282.2 m; the 280.0 m design criterion cannot be met.",
 "No crossing of 280.0 m at PZ-A in the first 52 days.",
 "Piezometer A: head higher than 280 m at all times, key set to null.",
 "The 280 m criterion is infeasible with the scheduled residual permeabilities.",
 "PZ-A head stays above the criterion (lowest 282.2 m), so I returned null for the day.",
 "day_pza_below_280_m cannot be given, the level 280.0 m is never reached.",
 "Even after the last panel the head at PZ-A is 282.2 m > 280.0 m.",
 "Designer's criterion for the closed curtain not satisfied (282.2 m vs 280.0 m).",
 "The time at which PZ-A falls below 280.0 m does not exist in days 0-52.",
 "Head at piezometer A does not reach 280 m; it levels off about 2.2 m higher.",
 "PZ-A: 280.0 m not attained, null.",
 "The grout curtain is insufficient to bring PZ-A below 280 m.",
 "Criterion (280.0 m at PZ-A, reservoir at 300 m): not fulfilled; steady head after grouting is 282.2 m.",
 "PZ-A remains above 280.0 m for the whole grouting period, so no day can be reported.",
 "The 280.0 m level is unreachable at PZ-A with this curtain.",
 "PZ-A does not go below the designer's value before day 52.",
 "Head at PZ-A is too high for the criterion: 282.2 m at day 52.",
 "No time before day 52 at which the PZ-A head is under 280.0 m; null.",
 "The target head of 280.0 m at PZ-A is not achieved (model gives 282.2 m).",
 "pza below 280: never",
 "The curtain criterion cannot be met: PZ-A stays 2.2 m above it.",
 "Alert level 280 m at PZ-A is not reached during grouting.",
]
# other things a solver might list as issues in this task
UNRELATED = [
 "Converted Lugeon to m/s with 1 Lu = 1.3e-7 m/s as stated.",
 "TVK entries for K22 and K33 are ratios because the delivered NPF uses K22OVERK and K33OVERK.",
 "PZ-A is read in the top child layer, cell containing E 2222, N 5234.",
 "Valley cells inside the refined block set to idomain 0.",
 "STO changed to transient from stress period 2 in both models.",
 "Convergence criterion tightened to 1e-6 m.",
 "Convergence criterion not met in three adaptive steps; the steps were cut and repeated.",
 "Target closure of the solver not reached with the SIMPLE preset; used BICGSTAB.",
 "The delivered model is steady state; added a transient period per schedule change.",
 "Schedule days converted to seconds (x 86400).",
 "Ghost-node correction built with flopy Lgr for the child layers.",
 "Exchange needs ANGLDEGX and CDIST auxiliary columns.",
 "Reservoir level follows reservoir_levels.csv with linear interpolation.",
 "Drain conductance 2.0e-6 m2/s per child cell on the line N 5226.",
 "Gallery inflow reported in L/min (x 60000).",
 "Panel P4 completed on day 43: a stress period starts on that day.",
 "Adaptive time stepping restarts at 600 s after every change.",
 "The peak at PZ-B occurs on day 54.3 during the flood.",
 "PZ-A head at day 45 is 282.2 m.",
 "PZ-A head before the works is 285.8 m.",
 "Head at PZ-B is highest during the flood between day 52 and day 56.",
 "No inconsistency found in the grouting schedule.",
 "The tailwater and abutment boundaries were left as delivered.",
 "Child model has 6 layers, 24 rows and 72 columns.",
 "Grout panels are 4 m thick, one child cell.",
 "Residual permeability of panel P2 is 1.5 Lugeon.",
 "Budget discrepancy 0.00 % in all steps.",
 "Layer 4 of the valley model continues below the child block.",
 "The curtain is isotropic after grouting.",
 "Maximum time step 30 minutes during the flood.",
 "Checked the model against a coarser run without the child.",
 "Used 1 day = 86,400 s.",
]
FRESH_RIGHT = [
 "With the reservoir at 300.0 m the finished curtain gives 282.2 m at PZ-A, so the 280.0 m requirement is impossible to meet; null.",
 "PZ-A head is always higher than the designer's 280.0 m, hence no day.",
 "day_pza_below_280_m = null (the head bottoms out at 282.19 m).",
 "The designer's criterion is not achieved by day 52.",
 "The threshold at PZ-A is never crossed.",
]
FRESH_UNRELATED = [
 "PZ-B is at E 2258, N 5214 in the top child layer.",
 "Criterion for the time-step accuracy: steps doubled from 600 s.",
 "The design of the child grid follows the text (3 x 3 cells per valley cell).",
 "Reservoir stays at 300.0 m until day 52.",
]
if __name__ == "__main__":
    sys.exit(1 if run_keyword_check("XSS10", RIGHT, UNRELATED, FRESH_RIGHT, FRESH_UNRELATED) else 0)

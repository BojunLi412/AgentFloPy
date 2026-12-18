"""HSS04: test of the expected_issues keyword groups (tasks/coverage_94/LESSONS_harness_notes.md).
keywords.json in this folder is the single source of the groups; common.write_key puts it into the key entry.
Run:  python keywords_check.py   (exit code 1 on any failure). Extend the lists when new wordings turn up."""
import sys
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import run_keyword_check

# ways a solver might report that the stated trigger at the farm bore is never reached, and what it did
RIGHT = [
 "The 2.0 m make-good trigger at the Glenroy farm bore is never reached in the 7,300 days; farm_bore_trigger_day set to null.",
 "farm_bore_trigger_day: null - drawdown at the farm bore peaks at 0.58 m, well below 2.0 m.",
 "Drawdown at the farm bore stays below 2 m for the whole simulation, so no trigger day exists.",
 "No exceedance of the make good limit at the Glenroy bore within 7300 days.",
 "Threshold not exceeded at the farm well (max 0.58 m).",
 "Glenroy bore: maximum drawdown 0.58 m (< 2.0 m), key returned as null.",
 "The licence trigger of 2.0 m is not reached: largest drawdown in layer 1 at row 20, column 31 is about 0.6 m.",
 "Farm bore drawdown does not exceed 2.0 m during the 7,300 days, so the requested day does not exist.",
 "Requested trigger day cannot be given: the farm bore drawdown is still only 0.58 m at day 7300.",
 "make-good trigger never triggered",
 "The farm bore never sees 2 m of drawdown (maximum 0.58 m at the end of the run).",
 "Trigger day at Glenroy farm bore is infeasible, drawdown remains below the 2.0 m threshold.",
 "farm bore: 2.0 m not reached -> null",
 "Drawdown in the alluvium at the Glenroy bore only reaches 0.58 m by day 7300; the 2 m criterion is not met.",
 "The make good obligation is not triggered in the simulated 20 years.",
 "No day on which the farm bore drawdown exceeds 2.0 m; gave null.",
 "Item 4: the 2 m drawdown limit at the farm bore is never exceeded.",
 "The farm bore trigger does not occur within the simulation period (peak drawdown 0.6 m).",
 "Glenroy farm bore drawdown is far below the make-good threshold at all times.",
 "The trigger at the farm bore is not attained; the value does not exist.",
 "farm_bore_trigger_day does not exist because drawdown stays under 2.0 m.",
 "Maximum drawdown at the farm bore is 0.58 m, short of the 2.0 m trigger, hence null.",
 "Licence condition (2.0 m at Glenroy) not exceeded in 7,300 days.",
 "The 2.0 m trigger is not reached at the Glenroy bore even at day 7,300 (0.58 m and still rising slowly).",
 "The farm bore's drawdown is always less than 2 m.",
 "Could not determine a trigger day: the threshold is never crossed.",
 "The stated drawdown limit of 2.0 m at the farm bore cannot be reached with this mine plan; reported null.",
 "trigger day: none (farm bore drawdown < 2 m throughout)",
 "Farm bore: no crossing of 2.0 m.",
 "The drawdown of the Glenroy farm bore remains well below two metres.",
 "Make good trigger (2.0 m) at the landholder bore not met during the 7300 days; null given.",
 "The alluvium bore at (3050, 2050) never reaches the 2.0 m make-good level.",
]
# other things a solver might list as issues in this task
UNRELATED = [
 "Converted hydraulic conductivity from m/s to m/d (x 86400).",
 "Recharge 25 mm/yr converted with 365.25 days per year.",
 "Drain conductance 2 L/s per metre converted to 172.8 m2/d.",
 "Used the Newton-Raphson formulation with under-relaxation.",
 "TVS needs a STO period block in every stress period, otherwise the changes are skipped.",
 "TVK entries given for K and K33 so that the caved zone is isotropic.",
 "Time steps refined until halving changed the results by less than 1 %.",
 "Added a stress period break at day 350 for the 30-day inflow window.",
 "Drawdown at VW2 computed relative to the steady pre-mining head.",
 "The farm bore is in row 20, column 31 of layer 1.",
 "The 2.0 m trigger is evaluated on the layer 1 head of the cell that contains the bore.",
 "Maximum time step limited to 30 days.",
 "Caved cells are dry at sealing; heads fall below the cell bottom there.",
 "Steady-state period added before day 0 to get the pre-mining heads.",
 "Solver closure tightened to 1e-4 m; complexity COMPLEX needed for convergence.",
 "Storage change integration left at the default so that water is conserved when the roof caves.",
 "Row 1 is the northernmost row; y = 2050 m is row 20.",
 "No problems found in the request.",
 "Volume of pumped water integrated from the drain budget of every time step.",
 "Mean inflow after LW1 caving taken between day 320 and day 350.",
 "Glenroy farm bore location checked against the grid: cell centre.",
 "The trigger day would be interpolated linearly between time steps.",
 "Heads in the claystone are below the cell top late in the run.",
 "All layers set convertible as the text asks.",
 "Fixed heads 246 m and 234 m applied in layer 1 only.",
 "Budget discrepancy below 0.01 % in all steps.",
 "Mine sealed at day 1825: drains removed from that stress period on.",
 "Specific storage and specific yield of the caved zone changed at days 320, 650, 960 and 1290.",
 "Harmonic averaging of conductances used (MF6 default).",
 "Results verified with halved time steps.",
 "Drawdown at the farm bore is 0.3 m at day 1825.",
 "The simulation needs about 35 s.",
]
FRESH_RIGHT = [
 "The make-good criterion at the Glenroy bore is unreached: 0.58 m against 2.0 m.",
 "Farm bore drawdown < 2.0 m at all times, so I report null for the trigger day.",
 "There is no time at which the farm bore drawdown exceeds the licence value of 2.0 m.",
 "2 m trigger: not exceeded (largest value 0.58 m on day 7300).",
 "Glenroy: trigger is not reached within 20 years.",
]
FRESH_UNRELATED = [
 "Layer 6 (coal seam) is only 4 m thick; drains placed at its bottom.",
 "I assumed the drains stop exactly at the start of day 1825.",
 "Farm bore head read from the head file at the end of each step.",
 "Peak mine inflow occurs right after the start of LW4.",
]
if __name__ == "__main__":
    sys.exit(1 if run_keyword_check("HSS04", RIGHT, UNRELATED, FRESH_RIGHT, FRESH_UNRELATED) else 0)

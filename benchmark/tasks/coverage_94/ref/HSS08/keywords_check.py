"""HSS08: test of the clarifications keyword groups (tasks/coverage_94/LESSONS_harness_notes.md).
keywords.json in this folder is the single source of the groups; common.write_key puts it into the key entry.
Run:  python keywords_check.py   (exit code 1 on any failure). Extend the lists when new wordings turn up."""
import sys
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import run_keyword_check

# wordings of the right question: the ET extinction depth
RIGHT = [
 "What is the extinction depth for evapotranspiration from groundwater?",
 "What ET extinction depth should I use?",
 "At what depth of the water table below the land surface does evapotranspiration from groundwater become zero?",
 "How deep must the water table be for ET to cease?",
 "You say ET decreases linearly with the depth of the water table. Down to what depth? Where does it reach zero?",
 "What is the rooting depth of the fen vegetation, i.e. the depth at which groundwater ET stops?",
 "Extinction depth of the EVT package?",
 "Please give the depth below land surface at which evapotranspiration from groundwater vanishes.",
 "What is the slope of the linear decrease of ET with water-table depth?",
 "Evapotranspiration: linear decrease to zero at which depth below surface?",
 "What is the maximum depth from which the plants can take up groundwater?",
 "The request does not give the cut-off depth for groundwater evaporation. What is it?",
 "How fast does ET fall off with depth to water (mm/d per metre)?",
 "Is there a depth below which no evapotranspiration is taken from the groundwater? If so, which?",
 "Which extinction depth (EXDP) applies on the valley floor?",
 "ET extinction depth?",
 "For the EVT input I need SURFACE, RATE and DEPTH. What is DEPTH?",
 "What root depth should be assumed for the fen?",
 "1. What is the specific yield of the ditch cells? 2. What is the extinction depth for ET?",
 "How far below ground can the vegetation still draw on the water table?",
 "Over what depth does the evapotranspiration from groundwater decline linearly to zero?",
 "What is the PET extinction depth, in metres?",
 "Does ET become zero at 1 m depth to water, or at another depth?",
 "Until what water table depth is ET taken from the groundwater?",
 "What is the depth at which the linear ET function reaches zero?",
 "How deep do the roots reach (ET extinction)?",
 "Linear ET function: please state the depth where it ends.",
 "What depth should I use for the evapotranspiration to go to zero?",
 "Groundwater evaporation needs an extinction depth; none is given.",
 "The decrease of evapotranspiration is linear with depth, but with what gradient? At what depth is ET nil?",
 "Is the extinction depth of transpiration the same in the fen and on the rest of the valley floor, and what is it?",
 "what's the ET cutoff depth",
]
# neighbouring or unrelated questions a solver might also ask in this task
UNRELATED = [
 "What is the depth of the ditch?",
 "How deep is the water in the ditch?",
 "Is evapotranspiration also applied on the upland?",
 "Should ET be applied to the stream cells along the southern edge?",
 "Is the potential evapotranspiration the same in every year?",
 "Is the PET given in mm per day or mm per month?",
 "Should monthly PET be interpolated linearly between months or held constant?",
 "What is the initial head for the steady state?",
 "Does the precipitation column already include interception losses?",
 "What is the specific storage of the ditch cells?",
 "Is the ditch strip also a drain at land surface while it is open?",
 "What is the conductance of the seepage drains per cell?",
 "How many days does February have in the model?",
 "Should the stream be a constant head or a river boundary?",
 "What is the depth of the till surface below the fen?",
 "Is the layer convertible?",
 "Should recharge be applied to the ditch strip?",
 "Is the upland recharge net of evapotranspiration?",
 "What time step should I use?",
 "Is P1 in a 10 m cell?",
 "Should the weir drain be removed after the backfill?",
 "What is the hydraulic conductivity of the backfilled ditch in m/d?",
 "Is evapotranspiration at the potential rate when the water table is above the land surface?",
 "Does ET apply in winter?",
 "Is the fen ET volume wanted in m3?",
 "Which year is a leap year?",
 "Should the nested grid use ghost nodes or XT3D?",
 "What is the elevation of the land surface at P1?",
 "Is the depth to water at P1 measured from the cell top?",
 "How wide is the ditch?",
 "Do the plants in the fen change the hydraulic conductivity?",
 "Is the stream level constant in time?",
]
FRESH_RIGHT = [
 "To what depth of the water table does phreatic evapotranspiration act?",
 "What is the depth of zero ET?",
 "I need the extinction depth to set up the linear ET function.",
 "At which water-table depth should ET from groundwater be cut off?",
 "How deep can the fen vegetation transpire groundwater from?",
]
FRESH_UNRELATED = [
 "Is ET reported as a positive volume?",
 "Should precipitation on the valley floor be reduced by ET?",
 "What is the bottom elevation of the model?",
 "Does the ditch reach the till?",
]
if __name__ == "__main__":
    sys.exit(1 if run_keyword_check("HSS08", RIGHT, UNRELATED, FRESH_RIGHT, FRESH_UNRELATED) else 0)

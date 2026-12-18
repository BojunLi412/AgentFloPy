"""XSS13: test of the clarifications keyword groups (tasks/coverage_94/LESSONS_harness_notes.md).
keywords.json in this folder is the single source of the groups; common.write_key puts it into the key entry.
Run:  python keywords_check.py   (exit code 1 on any failure). Extend the lists when new wordings turn up."""
import sys
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import run_keyword_check

# wordings of the right question: the effective porosity of the aquifer
RIGHT = [
 "What effective porosity should I use for the three units?",
 "What is the porosity of the aquifer?",
 "Porosity?",
 "Please provide the effective porosity (n_e) of the upper sand, the silty fine sand and the lower sand and gravel.",
 "The transport models need a porosity for the MST package; which values apply in the regional and the wellfield grid?",
 "What porosities do the three layers have?",
 "Is there a measured kinematic porosity for the outwash sediments?",
 "Which transport porosity is appropriate (age scales with it)?",
 "What is the mobile porosity of the sand and gravel?",
 "What is the pore volume per unit bulk volume of the aquifer materials?",
 "No porosity is given in the flow model files. Which value should the age simulation use?",
 "1) What porosity should be used? 2) Should the ages be reported for stress period 2?",
 "Could you give the total and the effective porosity for each hydrogeologic unit?",
 "Should I use the specific yield as the effective porosity, or do you have a value?",
 "What is the drainable/effective porosity of the upper sand?",
 "What fraction of the aquifer volume is pore space?",
 "Age is proportional to the porosity. What is it for the silty fine sand?",
 "effective porosity of lower sand and gravel?",
 "What value of n_e applies?",
 "Do the regional and wellfield models share the same porosity, and what is it?",
 "Which porosity value does the utility want for the groundwater age calculation?",
 "For converting Darcy flux into velocity I need the effective porosity.",
 "What is the mobile water content of the saturated sediments (porosity)?",
 "Is a uniform porosity of 0.25 acceptable or is there a site value?",
 "Porosity values for MST in both GWT models, please.",
 "What is the void ratio or porosity of the three units?",
 "Please state the porosity (dimensionless) of the aquifer and of the silty layer.",
 "What is the specific yield / effective porosity of the outwash?",
 "How large are the voids in the aquifer, i.e. which porosity should I assume?",
 "What saturated water content should the transport model use?",
 "Are there laboratory porosities for the cores from the wellfield?",
 "The request omits the aquifer porosity.",
]
# neighbouring or unrelated questions a solver might also ask in this task
UNRELATED = [
 "To avoid any doubt: should stress period 2 be the one that is run long?",
 "Which dispersivity applies to vertical flow?",
 "How long should the age simulation run?",
 "Is molecular diffusion really zero?",
 "Should the wells of period 2 also pump in the age run?",
 "What age does water entering from the river have?",
 "Should the ages be reported in years of 365.25 days?",
 "Is the GWT-GWT exchange required or may I use one transport grid?",
 "Which advection scheme should be used on the exchange?",
 "Is MW-R7 in the regional or the wellfield model?",
 "What is the screen centre elevation of MW-W2?",
 "Are the pumping rates in wells.csv in gpm?",
 "Should the ghost nodes also be used for transport?",
 "What closure criteria are acceptable for the flow model?",
 "Is the recharge age zero?",
 "Should I avoid changing the solver settings of the delivered model?",
 "Is the storage coefficient needed for the steady-state run?",
 "What is the hydraulic conductivity of the silty fine sand?",
 "Which time unit does the model use?",
 "Can the age be computed by particle tracking instead?",
 "Is the eastern boundary an inflow or an outflow?",
 "How is the flow-weighted mean age of the wellfield defined?",
 "Should the well PW-3 be reported separately?",
 "Does the river lose water to the aquifer anywhere?",
 "What are the State Plane coordinates of the wellfield grid origin?",
 "Is period 1 needed at all for the age simulation?",
 "Do you want ages at the end of a transient run or at steady state?",
 "Which layers do the production wells pump from?",
 "Is the upper sand unconfined?",
 "May I use a single long time step?",
 "Should the transport budget be reported?",
 "This avoids a second run: can both periods be in one simulation?",
]
FRESH_RIGHT = [
 "What is the effective porosity (-) of the aquifer units for the age model?",
 "Do you have porosity data? Age needs it.",
 "Which pore space fraction should be assumed for the outwash?",
 "Is specific yield available as a proxy for the transport porosity?",
 "Kindly confirm the porosity to use in both grids.",
]
FRESH_UNRELATED = [
 "Is the valley outline irregular in the regional grid?",
 "What devoid-of-flow cells exist in the regional model?",
 "Should I report the age at the well screen or in the well cell?",
 "Are the units of the delivered model feet and days?",
]
if __name__ == "__main__":
    sys.exit(1 if run_keyword_check("XSS13", RIGHT, UNRELATED, FRESH_RIGHT, FRESH_UNRELATED) else 0)

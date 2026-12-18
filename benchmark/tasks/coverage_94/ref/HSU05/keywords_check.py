"""HSU05: test of the keyword list of the needed question (hydraulic gradient / boundary heads).

The harness rule (LESSONS_harness_notes.md): a string matches when it contains at least one keyword of every keyword
group; substring matching, case-insensitive; newlines and tabs become single blanks and the string is padded with one
blank at each end; keywords are used exactly as stored (blanks are significant).

RIGHT and WRONG were written before the list was run on anything; FRESH_RIGHT and FRESH_WRONG were added after the
list had been fixed. Run:  python keywords_check.py   (exit code 1 if a right wording misses or a wrong one matches)

Known limit: the one-word question 'Gradient?' is not matched, because substring matching cannot tell it from
'What is the geothermal gradient?'; 'What is the gradient?' and every wording with a hydraulic context are matched.
"""
import json
import re
import sys
from pathlib import Path

TID = "HSU05"
FIELD = "clarifications"
KEYFILE = Path(__file__).resolve().parents[2] / "key" / "sens_uncert.json"

RIGHT = [
    'What is the regional hydraulic gradient?',
    'What heads should I assign at the west and east boundaries?',
    'What are the fixed head values on the west and east edges?',
    'Please provide the hydraulic head difference across the model.',
    'What is the groundwater flow velocity (Darcy flux) in the aquifer?',
    'What is the Darcy velocity?',
    'What is the specific discharge of the regional flow?',
    'The request does not give the CHD values for the first and last column. What are they?',
    'How strong is the regional groundwater flow?',
    'What is the slope of the water table (piezometric gradient)?',
    'What is the head drop from west to east?',
    'What is the seepage velocity of the groundwater?',
    'What is the groundwater flux through the site?',
    'Which constant-head values apply at the upstream and downstream boundaries?',
    'What is the gradient?',
    "what's the slope of the potentiometric surface",
    'Boundary heads?',
    'What is the groundwater velocity in m/d?',
    'How fast does groundwater move from west to east?',
    'What is the difference in water level between the western and the eastern boundary?',
    'What head should the western boundary have, and what head the eastern boundary?',
    'What is the magnitude of the regional flow (gradient or Darcy flux)?',
    'Is there a measured hydraulic gradient for the sand aquifer?',
    'What head difference drives the flow through the model?',
    'Can you give the piezometric levels at the two edges of the model?',
    'What are the groundwater levels at the west and east edges?',
    'What is the flow rate of groundwater through the aquifer?',
    'No gradient or boundary heads are specified. Which values should I use?',
    'What is the hydraulic gradient across the 400 m domain?',
    'What is the ambient groundwater flow per unit width of aquifer?',
    'What is the average linear velocity of the groundwater?',
    'What constant heads do the first and the last column get?',
    'Head at the west edge? Head at the east edge?',
    'What is the pore velocity in the sand?',
    '1) What is i, the hydraulic gradient, of the aquifer?',
    'The fixed-head boundaries have no values: please give the head on the west and on the east side.',
]

WRONG = [
    'What is the undisturbed ground temperature?',
    'What is the volumetric heat capacity of the sand?',
    'What is the thermal conductivity of the grout in the boreholes?',
    'Should I use upstream or TVD advection?',
    'How deep are the boreholes?',
    'What is the length of each borehole heat exchanger?',
    'What is the porosity of the sand?',
    'How is the heat load distributed among the 16 boreholes?',
    'Is the aquifer confined or unconfined?',
    'Which time step should I use?',
    'What is the temperature of the water that enters at the west edge?',
    'What is the specific heat of water?',
    'What is the flow rate of the heat-carrier fluid in the loops?',
    'What is the velocity of the brine in the U-tubes?',
    'Does the brewery well pump, and at what rate?',
    'What is the pumping rate of the brewery well?',
    'What is the density of the sand grains?',
    'Is the heat load in the CSV for the whole field or per borehole?',
    'Are the heat load values in kWh per month?',
    "What does the column header 'days' in heat_load.csv mean?",
    'Should heat conduction to the layers above and below be included?',
    'What is the longitudinal dispersivity?',
    'Do the years have 365 or 365.25 days?',
    'Which cells form the school parcel?',
    'What is the thickness of the aquifer?',
    'Is the hydraulic conductivity isotropic?',
    'What is the hydraulic conductivity of the aquifer?',
    'Should the transverse dispersivity change with the longitudinal one?',
    'What is the heat flux per metre of borehole?',
    'Is the sign of heat_extracted_kWh positive for extraction?',
    'What is the initial temperature of the model?',
    'What tolerance is expected for the answers?',
    'Should the sensitivity use a forward or a central difference?',
    'What is the thermal conductivity of water?',
    'Is the load year starting in October?',
    'How many time steps per month?',
    'What is the geothermal gradient?',
    'Is the fixed-head boundary also a fixed-temperature boundary?',
]

FRESH_RIGHT = [
    'What is the natural groundwater flow rate at the site?',
    'Could you tell me the hydraulic head at x = 0 and at x = 400 m?',
    'What are the upgradient and downgradient heads?',
    'What Darcy flux should the model have?',
    'Please specify the potentiometric head on both fixed-head edges.',
    'How large is the water-table gradient in the aquifer?',
    'Which head values belong to the two CHD boundaries?',
    'What is the head on the western edge and on the eastern edge?',
    'Is the gradient 0.001, 0.005 or something else?',
    'what gradient drives the regional groundwater flow',
    'What are the heads?',
    'What is the head?',
    'Which heads apply, and where?',
]

FRESH_WRONG = [
    'What is the heat extraction rate in W per borehole in January?',
    'Is the flow in the model steady state?',
    'What is the temperature gradient in the ground with depth?',
    'Is the east edge an outflow boundary for heat?',
    'What level of accuracy do you need for the temperatures?',
    'Do the boreholes extend below the aquifer?',
    'Is the aquifer thickness constant at the east and west edges?',
    'Should the upstream weighting scheme be avoided?',
]

# third batch, written after the interruption and tested before any further change of the list
FRESH2_RIGHT = [
    'What is the hydraulic head at the western and eastern model boundaries?',
    'What boundary conditions (head values) should be used on the west and east sides?',
    'Please provide the regional groundwater gradient.',
    'What is the magnitude of the natural hydraulic gradient (dh/dx)?',
    'What is dh/dx?',
    'Which heads at x=0 and x=400?',
    'What is the groundwater flow speed?',
    'How much water flows through the aquifer per day?',
    'What is the Darcian flux?',
    'Is the groundwater moving, and if so how quickly?',
    'What drives the flow - what are the constant head values?',
    'what is the water table elevation at the two ends',
    'What is the difference in head between the inflow and the outflow boundary?',
    'Fixed heads: which values?',
    'What is the value of the fixed head on the west side?',
    'What is the groundwater discharge per unit area?',
    'What is the regional head gradient?',
]

FRESH2_WRONG = [
    'What is the temperature at the fixed-head boundaries?',
    'What is the slope of the land surface?',
    'Is the aquifer hydraulic conductivity uniform?',
    'What is the groundwater temperature?',
    'What is the hydraulic conductivity at the east edge?',
    'Is there regional recharge?',
    'Does the brewery well pump (flow rate)?',
    'What is the pumping rate and the drawdown of the brewery well?',
    'At what speed does the circulation pump of the heat pump run?',
    'Is the west edge a no-flow boundary for heat?',
    'How quickly do you need the results?',
    'What is the level of confidence required?',
]

# fourth batch: written after the lists were extended for the third batch; run without further change
FRESH3_RIGHT = [
    'What hydraulic gradient should I assume for the regional flow from west to east?',
    'The text says groundwater flows west to east but gives no heads. What are the boundary head values?',
    'Please give the fixed head (m) for column 1 and column 100.',
    "What's the natural flow velocity in the aquifer?",
    'Do you have water levels from wells upstream and downstream of the site?',
    "What is the aquifer's piezometric slope?",
]

FRESH3_WRONG = [
    'What is the thermal diffusivity of the aquifer?',
    "Is the brewery's cooling water returned to the aquifer?",
    'Are the boreholes grouted over the full depth?',
    'What time zone are the load data in?',
    'Should I include a head-dependent boundary for heat loss to the surface?',
]


def matches(text: str, groups) -> bool:
    q = " " + re.sub(r"[\n\t]+", " ", text).lower() + " "
    return all(any(k.lower() in q for k in g) for g in groups)


def main() -> int:
    item = json.loads(KEYFILE.read_text())[TID][FIELD][0]
    groups = item["keywords"]
    bad = 0
    for name, items, want in (("RIGHT", RIGHT, True), ("WRONG", WRONG, False), ("FRESH_RIGHT", FRESH_RIGHT, True),
                              ("FRESH_WRONG", FRESH_WRONG, False),
                              ("FRESH2_RIGHT", FRESH2_RIGHT, True), ("FRESH2_WRONG", FRESH2_WRONG, False),
                              ("FRESH3_RIGHT", FRESH3_RIGHT, True), ("FRESH3_WRONG", FRESH3_WRONG, False)):
        for s in items:
            if matches(s, groups) != want:
                bad += 1
                print(f"[{name}] {'missed' if want else 'matched'}: {s}")
    print(f"{TID}: {len(RIGHT) + len(FRESH_RIGHT) + len(FRESH2_RIGHT) + len(FRESH3_RIGHT)} right and {len(WRONG) + len(FRESH_WRONG) + len(FRESH2_WRONG) + len(FRESH3_WRONG)} unrelated wordings, {bad} failures")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())

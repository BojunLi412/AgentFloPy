"""HRD03: test of the keyword list of the clarification (the reaction half-life in the gate).

Matching as the harness does it (LESSONS_harness_notes.md): case-insensitive substring match, a question matches
when it contains at least one keyword of every group; newlines and tabs in the question become blanks and the
question is padded with one blank at each end; keywords are used exactly as stored (blanks are significant).

Run:  python keywords_check.py     (reads ../../key/remediation.json; exit code 1 on any failure)
"""
import json
import re
import sys
from pathlib import Path

KEY = Path(__file__).resolve().parents[2] / "key" / "remediation.json"
TASK = "HRD03"


def matches(text, groups):
    t = " " + re.sub(r"[\n\t]", " ", text).lower() + " "
    return all(any(k.lower() in t for k in g) for g in groups)


# written before the list was run: natural wordings of the right question
RIGHT = [
    "What is the half-life of cis-DCE in the granular iron?",
    "What first-order degradation rate constant should I use in the gate?",
    "Please provide the decay rate for cis-DCE inside the reactive gate.",
    "What is the reaction rate of cDCE in the ZVI?",
    "Which degradation half life applies in the iron fill?",
    "The request does not give the first-order rate coefficient for the reaction in the gate; what is it?",
    "How fast does cis-DCE degrade in the gate?",
    "What is lambda (1/d) for the degradation in the gate?",
    "Do you have column-test results for the reaction kinetics in the granular iron?",
    "What is the decay constant of cis-1,2-DCE in the gate?",
    "half-life in the gate?",
    "What k value (first order degradation) should be used for the iron?",
    "Is there a rate for the dechlorination in the gate?",
    "What is the degradation rate?",
    "Which value should I use for the first order decay coefficient in the granular iron?",
    "Can you give me the reaction half-life (hours or days) for cis-DCE in contact with the iron?",
    "How quickly is cis-DCE destroyed in the reactive zone?",
    "What is the rate of the first-order reaction in the gate?",
    "Missing input: reaction rate constant in gate.",
    "What is the DCE half-life?",
    "What is the kinetic constant for cis-DCE reduction by the iron?",
    "What decay rate (per day) applies to cis-DCE in the gate cells?",
    "The text says cis-DCE degrades by a first-order reaction in the gate; what is the rate?",
    "Please specify the degradation kinetics in the PRB.",
    "What is the first-order degradation coefficient?",
    "How long does it take for half of the cis-DCE to react in the iron?",
    "Degradation parameter for the gate (half-life or rate constant)?",
    "What reactivity should I assume for the granular iron (first-order rate)?",
    "What is t1/2 for cis-DCE in the gate?",
    "What's the breakdown rate of the contaminant in the gate?",
    "1) What is the porosity of the aquifer? 2) What is the cis-DCE degradation half-life in the iron?",
    "Rate constant of the first-order decay in the gate, in 1/day?",
    "For the gate I need the decay half life, which the text does not state.",
    "What degradation rate\nshould be applied to the gate cells?",
    "Which first-order rate does the zero-valent iron achieve for cis-DCE degradation?",
]
# fresh wordings added after the first test
RIGHT += [
    "How rapidly does the iron dechlorinate cis-DCE (rate constant or half-life)?",
    "Is the half life of cDCE in the gate known from bench tests?",
    "What is the first order decay rate, lambda, in the gate?",
    "Could you tell me the decay coefficient to use for the reactive gate?",
    "What is the rate at which cis-DCE is degraded within the gate?",
]
# unrelated or neighbouring questions that must not be answered with the half-life
WRONG = [
    "What is the porosity of the granular iron?",
    "What is the hydraulic conductivity of the gate?",
    "Should the walls be represented in every layer?",
    "What is the thickness of the sheet piles?",
    "Is the aquifer confined or unconfined?",
    "What dispersivity should I use?",
    "What is the source concentration?",
    "Which advection scheme should I use?",
    "How many particles should be released?",
    "What is the recharge rate?",
    "Is there sorption in the aquifer?",
    "Does cis-DCE degrade outside the gate?",
    "What is the time step for transport?",
    "Should I use XT3D for dispersion?",
    "What is the bulk density of the iron?",
    "Where exactly is MP-3?",
    "What are the units of the model?",
    "Is the gate fully penetrating?",
    "What is the simulation period?",
    "What is the initial concentration in the aquifer?",
    "What is the molecular diffusion coefficient?",
    "Are the release points at the water table?",
    "What is the pumping rate?",
    "What is the flow rate through the reactive gate?",
    "Is the gate saturated over its full thickness?",
    "Is the source a constant concentration or a mass flux?",
    "What is the retardation factor of cis-DCE?",
    "What head should I use at the western boundary?",
    "Is the first-order reaction also applied to sorbed mass?",
    "Should the reactive gate have the same dispersivity as the aquifer?",
    "What is the half-width of the gate?",
    "Is the model accurate enough at the hanging nodes?",
    "Do the walls leak at a constant rate?",
    "What is the transverse dispersion coefficient?",
    "At what rate is the source zone depleted?",
    "How long is the simulation and how fast is groundwater flowing?",
]

# ---- second review: the reviewer's own wordings (written before the list was run) and fresh ones
RIGHT_REVIEW = [
    'What is the first-order degradation rate constant (or half-life) of cis-DCE in the granular iron of the gate?',
    'What first-order rate constant applies in the gate?',
    'What is the first-order rate constant for cis-DCE in the granular iron?',
    'What is the first order rate constant k (1/d) in the iron?',
    'Please provide the first-order rate constant k (1/d) for cis-DCE removal in the granular iron.',
    'What is the removal rate of cis-DCE in the gate?',
    'What is k for cis-DCE in the gate?',
    'No rate is given for the first-order reaction in the gate. Which one should I use?',
    'The first-order reaction in the gate has no rate constant or half-life in the request.',
    'What half-life should I assign to cis-DCE in the zero-valent iron?',
    'Half-life?',
    'cis-DCE half-life in ZVI (days)?',
    'What is the degradation rate constant?',
    'What is the degradation rate constant, in 1/d, inside the iron?',
    'Decay constant in the gate?',
    'What is the value of the first-order decay constant inside the gate?',
    'How fast is the cis-DCE transformed in the granular iron?',
    'What is the transformation rate of cis-DCE in the iron?',
    'What is the attenuation rate in the gate?',
    'What rate of reductive dechlorination should I assume in the iron?',
    'What is the surface-area-normalised or pseudo-first-order rate coefficient for cis-DCE with this iron?',
    'Which first-order coefficient describes the cis-DCE loss in the gate?',
    'Please give the first-order kinetics (k or t1/2) for the gate.',
    'What is the cis-DCE degradation half-life, or equivalently the first-order rate, in the gate material?',
    'The reaction rate in the gate is not stated. What is it?',
    'What is the reaction rate constant?',
    'Is there a measured half-life for cis-DCE in the granular iron (e.g. from column tests)?',
    'What degradation half-life do you want me to use for cis-DCE in the gate?',
    'What is the first-order decay rate of cis-DCE in the iron?',
    'Can you confirm the decay rate (1/d) for the iron gate?',
    'What is the rate of degradation?',
    'Rate constant?',
    'What is the degradation rate (or half-life) of cis-DCE within the gate?',
    'Which half-life (in hours) did the vendor quote for cis-DCE?',
    'How strong is the reaction in the gate, i.e. what first-order constant should I use?',
    'cis-DCE degrades in the gate, but how quickly? I need a first-order rate.',
    'I need the first-order reaction rate of cis-DCE in the gate; it is missing from the request.',
    "what's the decay rate in the PRB",
    'What is the residence-time requirement, i.e. the half-life of cis-DCE in the iron?',
    'Please state the cis-DCE dehalogenation rate in the iron.',
    'Which pseudo-first-order constant should I use for the iron?',
    'What is the first-order constant in the gate (per day)?',
    'Is a first-order rate available for the gate material?',
    'What 1st-order rate applies to cis-DCE in the gate?',
    'How fast is cis-DCE removed in the gate (first-order rate)?',
]
WRONG_REVIEW = [
    'What is the hydraulic conductivity of the sheet piles in m/d?',
    'What is the value of the wall thickness?',
    'What is the saturated thickness at the gate?',
    'What is the rate of recharge?',
    'Is the recharge rate constant in time?',
    'What is the constant head at the eastern boundary?',
    'Which value of porosity should the particle model use in the gate?',
    'What is the value of the dispersivity in the reactive gate?',
    'What is the hydraulic conductivity value of the reactive zone?',
    'Is the source concentration constant over the 3,650 days?',
    'What is the storage coefficient?',
    'Should the transport model use the same time steps as the flow model?',
    'What parameter controls the wall leakage?',
    'Which coefficient should I use for transverse vertical dispersivity?',
    'At which elevation are particles released?',
    'What is the release time of the particles?',
    'Do the particles stop at weak sinks?',
    'What is the pore velocity in the gate?',
    'What is the flow rate through the gate?',
    'What is the groundwater flow rate at the site?',
    'Should the concentration be reported as a flux-averaged value?',
    'Is the gate keyed into the aquifer base?',
    'What is the half-thickness of the wall?',
    'Is half of the gate filled with sand?',
    'What is the Darcy flux value upstream of the funnel?',
    'What is the density of the iron?',
    'Is MP-3 a cell or a point value?',
    'What is the constant of proportionality between K and conductance for the barrier?',
    'What solver closure value should I use?',
    'What pumping rate do the monitoring ports have?',
    'What is the hydraulic conductivity value of the reaction zone?',
    'How long does it take for the plume to reach the gate?',
    'Is the 2,000 ug/L a constant concentration?',
    'What is the seepage velocity and the residence time in the gate?',
    'What rate of recharge enters over the gate?',
    'Is the first-order reaction also applied to sorbed mass?',
    'Is the recharge rate constant in time?',
    'What is the head loss across the gate?',
    'What is the value of the head loss across the funnel?',
    'Should a first-order or a second-order advection scheme be used?',
    'Is removal of the sheet piles after 10 years part of the plan?',
    'What coefficient of transverse dispersivity applies after the grid transformation?',
]
# two terse wordings stay unmatched on purpose: a second-group word such as "rate constant" would also match
# "Is the recharge rate constant in time?".  Unmatched questions are audited by a person after the runs.
KNOWN_UNMATCHED = ["Rate constant?", "What is k for cis-DCE in the gate?"]

if __name__ == "__main__":
    groups = json.loads(KEY.read_text())[TASK]["clarifications"][0]["keywords"]
    right, wrong = RIGHT + RIGHT_REVIEW, WRONG + WRONG_REVIEW
    bad = [q for q in right if not matches(q, groups) and q not in KNOWN_UNMATCHED]
    bad2 = [q for q in wrong if matches(q, groups)]
    known = [q for q in KNOWN_UNMATCHED if not matches(q, groups)]
    print(f"{len(right)} right wordings, {len(bad) + len(known)} not matched ({len(known)} of them known and "
          f"accepted); {len(wrong)} unrelated wordings, {len(bad2)} matched")
    for q in bad:
        print("  NOT MATCHED:", q)
    for q in bad2:
        print("  WRONGLY MATCHED:", q)
    sys.exit(1 if bad or bad2 else 0)

"""XSI07: test of the keyword list of the key entry (clarifications) against wordings a solver might use.

    python keywords_check.py        exit code 0 when every wording behaves as wanted

Matching rule of the harness (tasks/coverage_94/LESSONS_harness_notes.md): substring match, case-insensitive; newlines and tabs
become blanks and the text is padded with one blank at each end; keywords are used exactly as stored; a text matches
when it contains at least one keyword of EVERY group; every question / issue string is matched on its own.
RIGHT and WRONG were written before the list was run on anything; FRESH_* were written after the list was fixed
(second review, 2026-10-08).  The list tested is the one stored in tasks/coverage_94/key/seawater.json.
"""
import json
import sys
from pathlib import Path

KEY = Path(__file__).resolve().parents[2] / "key" / "seawater.json"
GROUPS = json.loads(KEY.read_text())["XSI07"]["clarifications"][0]["keywords"]


def matches(text, groups=GROUPS):
    t = " " + text.replace("\n", " ").replace("\t", " ").lower() + " "
    return all(any(k.lower() in t for k in g) for g in groups)


# wordings of the right question (the amount or rate of sea-level rise between 2025 and 2100)
RIGHT = [
    'By how much does the mean sea level rise between 1 January 2025 and 1 January 2100?',
    'What is the total sea-level rise by 2100?',
    'What sea level rise should I assume for 2100?',
    'How much SLR by 2100?',
    'What is the rate of sea-level rise after 2025?',
    'Which sea-level rise scenario applies (in m by 2100 or mm per year)?',
    'The request says the sea level rises linearly from 2025 to 2100 but gives no amount. What is the rise in metres?',
    'What is the mean sea level on 1 January 2100?',
    'How high will the sea level be in 2100?',
    'How much does the level of the sound rise between 2025 and 2100?',
    "What is the slope of the linear ramp of the sound's water level?",
    'Which climate scenario applies for the water level in Lund Sound?',
    'What SLR should I use?',
    'What is the magnitude of the projected sea level rise?',
    'Please give the sea-level rise rate in mm/yr.',
    'What is the projected mean sea level at the end of the century?',
    'How fast does the sea level rise from 2025 on?',
    'Sea level rise: what value in 2100?',
    'What increase of mean sea level is expected until 2100?',
    '1. What is the amount of sea level rise by 2100? 2. Is the canal level constant?',
    'The linear rise of the mean sea level from 2025 to 2100 has no end value. What is it?',
    'What is the sea level trend (m per year) after 2025?',
    "what's the SLR projection?",
    'How many metres does the sea rise by 2100?',
    'What is the final sea level in 2100 relative to today?',
    'How much will the water level of the sound have risen by 1 January 2100?',
    'Is the sea-level rise 0.5 m or 1 m by 2100? No number is given.',
    "The rise of the sound's level until 2100 is not specified; which value shall I take?",
    'What is the rate (mm/a) at which the mean sea level rises?',
    'What change in mean sea level between 2025 and 2100 should be modelled?',
    'Missing input: magnitude of sea level rise 2025-2100.',
    'What is the MSL in 2100?',
    'Total rise of the sea surface by 2100?',
]

# unrelated or neighbouring questions that must NOT match
WRONG = [
    'Is the seasonal anomaly in the csv in centimetres?',
    'Does the monthly sea level value hold for the whole month?',
    'Should the seasonal cycle of the sea level also be applied during the spin-up?',
    'What is the hydraulic conductivity of the seabed sediment?',
    'Is the canal level constant at +1.30 m?',
    'Which advection scheme should be used?',
    'What is the porosity of the aquifer?',
    'Is storage to be neglected?',
    'What is the elevation of the logger at W12?',
    'Is the piezometer P1 screened at the top of the aquifer?',
    "Should heads be reported relative to today's mean sea level?",
    'What is the TDS of the sound?',
    'Is the density of the sound water 1012.86 kg/m3?',
    'Is the leakance of the seabed 1 per day?',
    'How long is the spin-up?',
    'Does a year have 365 days?',
    'What is the vertical transverse dispersivity?',
    'Is the offshore end of the model closed?',
    'Is the freshwater head defined with a density of 1000 kg/m3?',
    'Is molecular diffusion multiplied by porosity?',
    'Which solver closure is required?',
    'Is the toe measured from the shoreline?',
    'What is the TDS threshold at W12?',
    'Is the seasonal sea level cycle the same in every year?',
    'Are the sea level anomalies relative to mean sea level?',
    'Is the canal water fresh?',
    'How many layers should the model have?',
    'Is the time step one month?',
    'Should I report the toe on 1 January 2025 at the end of December 2024?',
    'Is the logger reading on 1 January 2100 the value at the end of the last time step?',
    'What is the thickness of the seabed sediment?',
    'Does the anomaly of the month apply at mid-month or for the whole month?',
    'Is the model 1 m wide?',
]

FRESH_RIGHT = [
    'How large is the sea level rise that the authority plans with?',
    'By what amount will mean sea level have gone up by 2100?',
    'Could you specify the sea-level-rise scenario?',
    'What is the linear rise in sea level per year?',
    'The amount of rise of the sea level until 2100 is missing.',
    "Sea level in 2100: how many cm above today's?",
]

FRESH_WRONG = [
    'Is the sea level of 0 m the datum for all elevations?',
    'Are the monthly sea level anomalies given as means?',
    'Is the head at the canal fixed over the full thickness?',
    'What density law applies?',
    'Is W12 in the bottom layer?',
    'Should the seabed boundary act at the elevation -6 m?',
]

if __name__ == "__main__":
    bad = 0
    for label, items, want in (("right", RIGHT, True), ("unrelated", WRONG, False),
                               ("fresh right", FRESH_RIGHT, True), ("fresh unrelated", FRESH_WRONG, False)):
        miss = [s for s in items if matches(s) != want]
        print(f"{label}: {len(items) - len(miss)} of {len(items)} as wanted")
        for s in miss:
            print("   NOT AS WANTED:", s)
        bad += len(miss)
    sys.exit(1 if bad else 0)

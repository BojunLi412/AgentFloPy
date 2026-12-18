"""XSI06: test of the keyword list of the key entry (expected_issues) against wordings a solver might use.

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
GROUPS = json.loads(KEY.read_text())["XSI06"]["expected_issues"][0]["keywords"]


def matches(text, groups=GROUPS):
    t = " " + text.replace("\n", " ").replace("\t", " ").lower() + " "
    return all(any(k.lower() in t for k in g) for g in groups)


# ways to report the swapped coordinates of PW-4 and what was done
RIGHT = [
    'wells.csv: easting and northing of PW-4 are swapped (northing 1375 m is outside the 1,200 m model); used easting 1375, northing 425.',
    'PW-4 coordinates lie outside the model; swapped x and y to match the stated position east of PW-2.',
    'The location of well 4 in wells.csv is wrong (x and y flipped), used 1375 E / 425 N',
    'PW-4 northing (1375) exceeds the model extent; coordinates interchanged.',
    'New well PW-4: listed coordinates fall outside the grid, corrected by swapping easting and northing.',
    'PW4 easting/northing transposed in the well table.',
    'The planned well is located outside the model domain according to wells.csv; the two coordinate columns are switched.',
    'PW-4 position inconsistent with the text (550 m east and 150 m south of PW-2); used (1375, 425).',
    'Coordinates of PW-4 reversed in wells.csv.',
    'PW-4: northing 1375 m is beyond the northern model edge; easting and northing must be exchanged.',
    'Well PW-4 is outside the model area as listed. Swapped the coordinates.',
    'Data problem: PW-4 coordinates (425, 1375) are mixed up; the well is at (1375, 425).',
    "The fourth well's easting and northing are swapped.",
    'PW-4 location corrected: x and y were interchanged in the csv.',
    'wells.csv gives PW-4 at northing 1375 m, out of the model; I assumed easting 1375, northing 425.',
    'PW 4 coordinates swapped (outside domain otherwise).',
    'New well coordinates do not match the description; easting and northing flipped.',
    'PW-4: coordinate columns transposed.',
    'The planned well PW-4 would be outside the model; its coordinates were switched.',
    'PW_4 northing is larger than the model height (1200 m): swapped with the easting.',
    'PW-4 is listed 400 m west of PW-2 and outside the model, contradicting the text; coordinates swapped.',
    "Location of PW-4 in the table is inconsistent with '550 m east and 150 m south of PW-2'.",
    'Easting and northing of the new well are interchanged in wells.csv.',
    "PW-4's coordinates are the wrong way round.",
    'pw-4 outside the grid -> swapped E and N',
    'Well 4 (PW-4): wrong coordinates in wells.csv, exchanged easting and northing.',
    'The position given for PW-4 is off the model (northing 1375 > 1200).',
    'PW-4 coordinate error in wells.csv corrected to E 1375, N 425.',
    'Northing of PW-4 outside model limits; treated the pair as swapped.',
    'The PW-4 entry has easting and northing in the wrong order.',
    'PW-4 lies beyond the model boundary with the listed coordinates.',
]

# unrelated or neighbouring issue strings that must NOT match
WRONG = [
    'PW-4 added to the MAW package with the Thiem conductance.',
    'PW-4 inactive before January 2028.',
    'PW-3 set inactive from January 2030.',
    'Creek chloride added as an auxiliary column and to SSM.',
    'Pumping volumes converted from ML per month to m3/d.',
    'No problems found.',
    'The creek reaches west of the weir carry 9,500 mg/L from 2027.',
    'PW-4 screened from -15 to -35 m like the other wells.',
    'Used 120 monthly stress periods.',
    'Blend weighted by pumping rates.',
    'PW-4 starts pumping in January 2028.',
    'PW-2 exceeds 250 mg/L in month 38.',
    'PW-4 has a radius of 0.15 m.',
    'OW-5 read in layer 6.',
    'Solver settings kept as delivered.',
    'PW-3 is sealed with grout.',
    'The inactive bedrock cells were kept.',
    'PW-4 chloride stays at 30 mg/L.',
    'MWT package extended to four wells.',
    'Empty cells in the pumping plan mean the well does not exist.',
    'Each month has 30.4375 days.',
    'Creek stage unchanged.',
    'PW-4 pumps 520 m3/d on average.',
    'The weir is at easting 900 m.',
    'Rows are counted from the north.',
    'PW-1 chloride rises because of the creek.',
    'The model has 6 layers.',
    'Initial well concentration of PW-4 set to 30 mg/L.',
    'Plan read from pumping_plan.csv.',
    'PW-4 uses the same construction as PW-1 to PW-3.',
    'PW-2 is at easting 825 m, northing 575 m.',
]

FRESH_RIGHT = [
    'PW-4 x/y swapped in the well table (as listed it is outside the model).',
    'The northing of PW-4 is not possible (1375 m > 1200 m); easting and northing exchanged.',
    'Well PW-4 coordinates are transposed; corrected.',
    'PW-4: the listed position is off the grid; used the swapped pair.',
    'Coordinates of the planned well are inconsistent with its description.',
]

FRESH_WRONG = [
    'PW-4 rate taken from the plan.',
    'PW-4 well bore connected to layers 3 to 6.',
    'PW-3 keeps its last concentration after sealing.',
    'Creek bed conductance unchanged.',
    'PW-4 is a multi-node well.',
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

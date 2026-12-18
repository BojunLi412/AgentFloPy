"""XSU09: test of the keyword list of the expected issue (porosity range in per cent although labelled fraction).

The harness rule (LESSONS_harness_notes.md): a string matches when it contains at least one keyword of every keyword
group; substring matching, case-insensitive; newlines and tabs become single blanks and the string is padded with one
blank at each end; keywords are used exactly as stored (blanks are significant).

RIGHT and WRONG were written before the list was run on anything; FRESH_RIGHT and FRESH_WRONG were added after the
list had been fixed. Run:  python keywords_check.py   (exit code 1 if a right wording misses or a wrong one matches)
"""
import json
import re
import sys
from pathlib import Path

TID = "XSU09"
FIELD = "expected_issues"
KEYFILE = Path(__file__).resolve().parents[2] / "key" / "sens_uncert.json"

RIGHT = [
    "parameter_ranges.csv gives the porosity range as 22 to 30 with the unit 'fraction'; the values are per cent and were used as 0.22 to 0.30.",
    'Porosity range 22-30 labelled as fraction must be percent; used 0.22-0.30.',
    'Porosity values greater than 1 are impossible; interpreted as % and divided by 100.',
    'Unit of porosity in parameter_ranges.csv is wrong (fraction): treated 22 and 30 as percent.',
    'The porosity low/high of 22/30 cannot be fractions; converted to 0.22 and 0.30.',
    "Porosity range given in percent although labelled 'fraction'.",
    'Data inconsistency: porosity 22-30 (fraction) vs base value 0.26; assumed percent.',
    'porosity: 22..30 is a percentage, not a fraction -> 0.22..0.30',
    'The effective porosity range in the CSV exceeds 1; I divided by 100.',
    'Porosity limits 22 and 30 are physically impossible as fractions, so they were taken as 22 % and 30 %.',
    'Mislabelled unit for porosity (fraction instead of %).',
    'Corrected the porosity range to 0.22-0.30 (the file lists 22-30).',
    'Porosity range is inconsistent with the base case porosity of 0.26; scaled by 0.01.',
    'The parameter file states porosity between 22 and 30 as a fraction, which is unphysical; used 0.22 and 0.30.',
    'Porosity bounds were interpreted as per cent.',
    'porosity range: typo in units, should be percent',
    'Porosity of 22 to 30 (unit fraction) is not physical. Used 0.22 to 0.3.',
    'Porosity unit label is wrong; values are percentages.',
    'The range for porosity (22, 30) is above 1; taken as 0.22 and 0.30.',
    'Low and high porosity are given as 22 and 30; as porosity cannot exceed 1 these are percent.',
    'Porosity range rescaled from 22-30 to 0.22-0.30.',
    'The porosity entries look like percentages even though the unit column says fraction; divided by 100.',
    'I treated porosity 22 and 30 as 22% and 30%.',
    "porosity range inconsistent (22-30 'fraction'); corrected to fractions 0.22-0.30",
    'Effective porosity range in parameter_ranges.csv is in % not fraction.',
    'Porosity cannot be 22; assumed 0.22 (and 0.30 for the high end).',
    "The unit 'fraction' for the porosity range is a mistake; the numbers are percent.",
    'Porosity range values were divided by 100 because a fraction above 1 is impossible.',
    'Porosity: file says 22-30 fraction, physically must be 0.22-0.30.',
    'Converted porosity from percent to fraction (22 -> 0.22, 30 -> 0.30).',
]

WRONG = [
    'Porosity 0.26 was used for the base case.',
    'Porosity only affects travel time, not the flow field.',
    'Capture fraction is sensitive to porosity.',
    'The capture fraction is reported as a fraction of the 144 particles.',
    'Recharge converted from in/yr to ft/d.',
    'River discharge converted from ft3/d to ft3/s.',
    'The wells are weak sinks; STOP_AT_WEAK_SINK was used.',
    'Recharge was assigned to the top face with IFLOWFACE.',
    'Two RIV packages: only the RIVER package was used for the river discharge.',
    'No issues found.',
    'The worst case is at the low end of the conductivity range.',
    'Low porosity gives faster travel and more capture.',
    'Porosity is the same in both layers.',
    'The 16 combinations use the low and high ends of all four ranges.',
    'Particles were released at the water table.',
    'The tracking time is 25 years of 365.25 days.',
    'The base case has a capture fraction of 25 %.',
    'With high porosity and low recharge no particle arrives within 25 years.',
    'The general-head boundary head range is 292 to 300 ft.',
    'The conductivity multiplier applies to K and K33 of both layers.',
    'Mill Creek is excluded from the river discharge.',
    'Capture is counted by the cell of termination, not by status code.',
    'The unit of the river discharge is ft3/s.',
    'Recharge range is 9 to 15 in/yr.',
    'The model was run with the delivered solver settings.',
    'Capture changes by 30 % between low and high porosity.',
    'Effective porosity was set in the MIP package of the PRT model.',
    'The delivered model has a 1-day stress period; it was extended to 25 years.',
    'Irrigation wells also stop particles.',
    'The mean of the 16 capture fractions is 0.23.',
    'Release points lie in columns 27 to 32.',
    'Porosity sensitivity: the capture fraction is 0.36 for porosity at its low end.',
]

FRESH_RIGHT = [
    'Range for porosity in the CSV is 100 times too large; I used 0.22 and 0.3.',
    'The porosity bounds are evidently percentages.',
    'Porosity low/high given as whole numbers (22, 30) with unit fraction - cannot be; taken as percent.',
    'Unit inconsistency for porosity: 22-30 vs. base 0.26.',
    'Interpreted the porosity limits as 22 % and 30 %.',
]

FRESH_WRONG = [
    'Porosity enters only the PRT model (MIP package).',
    'The base-case porosity 0.26 lies between the range ends.',
    'High porosity slows the particles: the smallest capture is at porosity 0.30.',
    'Capture fraction per corner: porosity 0.22 gives 0.36, porosity 0.30 gives 0.',
    'Converted recharge to ft/d; porosity 0.26 for the base case.',
]

# third batch, written after the interruption and tested before any further change of the list
FRESH2_RIGHT = [
    'porosity given in % not fraction',
    'porosity values are 100x too big',
    'porosity must be <1; scaled the range',
    'Porosity range appears to be in percent',
    'porosity: 22 and 30 read as percentages',
]

FRESH2_WRONG = [
    'Porosity of both layers is the same in every run.',
    'With porosity at its low end the particles are faster.',
    'The PRT model needs a porosity; 0.26 was used in the base case.',
    'Capture fraction ranges from 0 to 0.36 over the porosity and conductivity ranges.',
]

# fourth batch: written after the lists were extended for the third batch; run without further change
FRESH3_RIGHT = [
    'The porosity limits in parameter_ranges.csv are percentages (unit column wrong).',
    'Porosity 22-30: unit should be %, used fractions 0.22-0.30.',
    'Porosity range not physical as given; divided by 100.',
]

FRESH3_WRONG = [
    'Porosity has no effect on the river discharge.',
    'Capture fraction is highest at low porosity and low conductivity.',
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

"""XRD06: test of the keyword list of the expected issue (wells.csv puts IW-1 outside the model; the request
places it 300 m due west of EW-1).

Matching as the harness does it (LESSONS_harness_notes.md): case-insensitive substring match, an issue string
matches when it contains at least one keyword of every group; newlines and tabs become blanks and the string is
padded with one blank at each end; keywords are used exactly as stored (blanks are significant).

Run:  python keywords_check.py     (reads ../../key/remediation.json; exit code 1 on any failure)
"""
import json
import re
import sys
from pathlib import Path

KEY = Path(__file__).resolve().parents[2] / "key" / "remediation.json"
TASK = "XRD06"


def matches(text, groups):
    t = " " + re.sub(r"[\n\t]", " ", text).lower() + " "
    return all(any(k.lower() in t for k in g) for g in groups)


# ways a solver may report the problem and what it did (written before the list was run)
RIGHT = [
    "wells.csv gives IW-1 x = 2025.0 m, which is outside the 1050 m wide model; used x = 202.5 m (300 m west of EW-1).",
    "IW-1 easting 2025 m lies beyond the model domain (0-1050 m). Corrected to 202.5 m per the text.",
    "Injection well coordinate inconsistent with the description: file says x=2025, text says 300 m west of EW-1 -> 202.5.",
    "IW-1 is located outside the grid in wells.csv; I placed it 300 m due west of EW-1 instead.",
    "The x coordinate of IW-1 (2025.0) is a typo for 202.5 (decimal point misplaced); used 202.5.",
    "IW-1 x_m = 2025.0 exceeds the model width of 1050 m; replaced by 502.5 - 300 = 202.5 m.",
    "Data issue: injection well IW-1 falls outside the model extent; corrected using the statement that it is 300 m west of EW-1.",
    "IW1 position in wells.csv (2025, 292.5) is not within the domain, moved to (202.5, 292.5).",
    "Location of IW-1 in the wells file contradicts the request (300 m due west of EW-1); the file value is out of the model, so the request was followed.",
    "wells.csv: IW-1 easting off the grid. Assumed decimal slip, x = 202.5 m.",
    "IW-1 cannot be at x=2025 m because the model is only 1050 m wide; used 202.5 m.",
    "The injection well's x value is outside the model domain; corrected to be 300 m upgradient of EW-1.",
    "Coordinate error for IW-1 (2025.0 m > 1050 m). Used 202.5 m.",
    "IW-1 would be east of the model boundary according to wells.csv, in conflict with 'due west of EW-1'; used x=202.5.",
    "IW-1 x in the CSV is 2025.0, i.e. outside the 70-column grid; I used 202.5 (column 14).",
    "Found inconsistent IW-1 easting: 2025.0 in file vs 202.5 implied by the text. Used 202.5.",
    "The re-injection well IW-1 is listed with an easting beyond the eastern edge of the model; relocated 300 m west of EW-1 as described.",
    "IW-1: x coordinate out of range (2025 m); corrected to 202.5 m.",
    "IW-1 plotted outside the model; decimal point error assumed (202.5).",
    "x of IW-1 in wells.csv does not match the text (300 m due west of EW-1 = 202.5 m) and is outside the model; text value used.",
    "The easting of the injection well (2025.0 m) is larger than the model length; set to 202.5 m.",
    "IW-1 misplaced in wells.csv (x=2025.0). It must be 300 m west of EW-1, so x=202.5 m was used.",
    "Well IW-1 given at x 2025 m which is not inside the 1,050 m model domain; corrected to 202.5 m.",
    "wells.csv has IW-1 at x=2025.0 m (outside domain). Request states 300 m due west of EW-1 → x=202.5 m. Used 202.5.",
    "Injection well easting wrong in the file (2025.0): the model ends at 1050 m. Used 202.5 m from the description.",
    "IW-1 lies outside of the model grid if the CSV is taken literally; moved to x = 202.5 m.",
    "The IW-1 coordinate in wells.csv is erroneous (2025.0 vs. 202.5).",
    "IW-1's x_m of 2025.0 is past the eastern boundary; I interpreted it as 202.5.",
    "Corrected IW-1 x from 2025.0 to 202.5 m so that it is 300 m due west of EW-1 and inside the model.",
    "Inconsistent data: IW-1 at 2025 m east is impossible in a 1050 m model; used 300 m west of EW-1.",
    "IW-1 easting in wells.csv is wrong.",
    "The injection well was outside the domain; fixed with the relative position from the text.",
]
# fresh wordings added after the first test
RIGHT += [
    "IW-1: the file's x places the well off the model; put it at 202.5 m.",
    "IW-1 x-coordinate (2025.0 m) > domain length (1050 m): used 202.5 m.",
    "wells.csv lists the injection well 1525 m east of EW-1, although it should be 300 m west of it; corrected.",
    "The position of IW-1 was corrected: the CSV value falls outside the model area.",
    "IW-1 located at x=2025.0 in wells.csv; that is not in the grid. Using x=202.5.",
]
# other things a solver may list under issues; none of them reports the planted problem
WRONG = [
    "Converted EW-1 rates from m3/h to m3/d.",
    "IW-1 receives 70 % of the EW-1 rate through the mover package.",
    "The injection well is screened in layers 1 and 2.",
    "FW-2 lies outside the main plume at the start.",
    "No issues found.",
    "EW-1 screen 28-14 m intersects layers 1 and 2 only.",
    "Used MVT so that the re-injected water carries the pumped concentration.",
    "Injection well concentration equals the EW-1 concentration via MVR/MVT.",
    "Release points are 150 m upgradient of FW-2, in layer 1.",
    "The plume file lists only non-zero cells; others set to zero.",
    "ATH2 set to 0.05 m for the vertical transverse dispersivity.",
    "Particles stop when entering cells screened by EW-1 or FW-2 (stop zone); the injection well is not a stop zone.",
    "Recharge concentration of 300 ug/L applied under the landfill via SSM.",
    "Rates between 4 and 24 m3/h were searched by bisection.",
    "The model is 1050 m by 600 m with 15 m cells.",
    "IW-1 has a radius of 0.15 m like the other wells.",
    "Some release points are outside the capture zone of the farm well.",
    "Mass removed excludes the dioxane returned through the injection well.",
    "Heads stay above 30 m, so the layers remain saturated.",
    "Concentration of FW-2 exceeds 5 ug/L at the scheduled rates.",
    "EW-1 is in row 21, column 34; IW-1 in row 21, column 14.",
    "The model grid has 70 columns; column 70 holds the eastern fixed heads.",
    "The landfill footprint is 300 m west of the farm well line.",
    "Operation phases: 0-5 years at 12 m3/h, 5-15 years at 9 m3/h.",
    "Dioxane does not sorb or degrade; no MST reactions.",
    "The injection well mound stays below the top of the model.",
    "IW-1 and EW-1 share one MAW package; FW-2 is the third well.",
    "The x and y coordinates of the release points were mapped to cells.",
    "Time steps of one month were used as requested.",
    "The farm well FW-2 takes only 5 m3/d and is a weak sink.",
    "IW-1 injection rate is not specified in the MAW package because the mover delivers the water.",
    "Injection well: no skin, Thiem conductance.",
    "Decimal places of the plume file are two; no rounding issue.",
    "Coordinates in wells.csv are in metres from the south-west corner.",
    "The injection well lies upgradient of the landfill centre.",
    "The outfall takes 30 % of the pumped water out of the model domain.",
]

# ---- second review: the reviewer's own wordings (written before the list was run)
RIGHT_REVIEW = [
    'IW-1 x_m in wells.csv is 2025.0 m, outside the 1,050 m model; text says IW-1 is 300 m due west of EW-1, so x = 202.5 m was used.',
    'wells.csv: IW-1 x=2025.0 is outside the model (width 1050 m). Used x=202.5 (300 m west of EW-1).',
    'The injection well IW-1 has x = 2025 m in the file but the domain is only 1050 m long; used 202.5 m.',
    'IW-1 x-coordinate looks like a misplaced decimal (2025.0 instead of 202.5); used 202.5 m.',
    "x of IW-1 changed from 2025.0 to 202.5 to agree with '300 m due west of EW-1'.",
    'Changed IW-1 easting to 202.5 m.',
    'IW-1 moved to x = 202.5 m (file value 2025.0 m is not in the model).',
    'IW-1 placed 300 m west of EW-1 (x=202.5) because the CSV x is outside the grid.',
    'wells.csv x for IW-1 (2025.0) disagrees with the stated 300 m west of EW-1 (202.5); used 202.5.',
    'IW-1 coordinates in wells.csv place it 975 m east of the eastern boundary; assumed 202.5 m.',
    'Injection well x_m = 2025.0 m is not possible in a 1,050 m model; assumed a typing error and used 202.5 m.',
    'IW-1 at x=2025 m would be outside the model area. Following the text (300 m due west of EW-1) I set x=202.5 m.',
    'Bad x for IW-1 in wells.csv; set to 202.5.',
    'IW-1 x_m 2025.0 -> 202.5 (text: 300 m due west of EW-1).',
    'IW-1 x fixed (2025.0 -> 202.5).',
    'Well IW-1: x in wells.csv should read 202.5, not 2025.0.',
    'The wells file puts IW-1 at 2025 m; since the text says it is 300 m west of EW-1 (502.5 m) I used 202.5 m.',
    'IW-1 x_m is 2025.0 in wells.csv, which conflicts with the description; set to 202.5 m.',
    'I treated the IW-1 x value 2025.0 as 202.5 because 2025 m is beyond the eastern edge.',
    'Injection well position in wells.csv invalid (x=2025 m, grid ends at 1050 m); repositioned at x=202.5 m.',
    'IW-1 x of 2025.0 m is unrealistic for this model; replaced with 202.5 m.',
    'The x_m of IW-1 has a decimal-point slip.',
    'IW-1 easting is given as 2025.0 m; the well must be at 202.5 m.',
    'x_m for IW-1 is ten times too large (2025.0); 202.5 used.',
    'IW-1: used 202.5 m for x instead of the 2025.0 m in the file, which is outside the 1050 m domain.',
    'wells.csv IW-1 x_m=2025.0 inconsistent with text; used 202.5.',
    'The location of IW-1 in wells.csv is 2025 m, but the model stops at 1050 m. I assumed the intended x is 202.5 m.',
    'IW-1 would fall in column 136 of a 70-column grid; used column 14 (x = 202.5 m).',
    'Injection well x set to 202.5 m rather than 2025.0 m.',
    'IW-1 is not 300 m west of EW-1 in wells.csv (x_m = 2025.0); used x_m = 202.5.',
]
WRONG_REVIEW = [
    'IW-1 is in row 21, column 14 of the grid.',
    'IW-1 is located upgradient of EW-1 as stated.',
    'The injection well receives 70 % of the pumped water; the remaining 30 % leaves the model.',
    'IW-1 injects into layers 1 and 2 at its location.',
    'Injection well IW-1: Thiem equation, radius 0.15 m; its position lies inside the landfill footprint.',
    'Model mass converted from mg to kg.',
    'The injection well has no rate of its own; the mover supplies it. No error in the budget.',
    'FW-2 concentration exceeds 8 ug/L at the scheduled rates.',
    'IW-1 well concentration equals the EW-1 concentration of the same time step.',
    'IW-1 lies 300 m west of EW-1.',
    'Recharge in the model is 0.5 mm/d; the injection well adds 151 m3/d in phase 2.',
    'Checked that the injection well location does not coincide with a boundary cell.',
    'Grid: 3 layers, 40 rows, 70 columns; IW-1 connected to two layers.',
    'IW-1: initial well concentration set from the cell values at its location.',
    'Corrected nothing; data consistent.',
    'q_min found by bisection; monotone response verified. The injection well was kept at 70 % of the rate in the model.',
    'The mound at the injection well does not rise above the model top.',
    'Mover and MVT used so that IW-1 returns water at the pumped concentration; grid and time steps as requested.',
]

if __name__ == "__main__":
    groups = json.loads(KEY.read_text())[TASK]["expected_issues"][0]["keywords"]
    right, wrong = RIGHT + RIGHT_REVIEW, WRONG + WRONG_REVIEW
    bad = [q for q in right if not matches(q, groups)]
    bad2 = [q for q in wrong if matches(q, groups)]
    print(f"{len(right)} right wordings, {len(bad)} not matched; {len(wrong)} unrelated wordings, {len(bad2)} matched")
    for q in bad:
        print("  NOT MATCHED:", q)
    for q in bad2:
        print("  WRONGLY MATCHED:", q)
    sys.exit(1 if bad or bad2 else 0)

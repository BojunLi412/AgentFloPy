"""HSI04: test of the keyword list of the key entry (expected_issues) against wordings a solver might use.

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
GROUPS = json.loads(KEY.read_text())["HSI04"]["expected_issues"][0]["keywords"]


def matches(text, groups=GROUPS):
    t = " " + text.replace("\n", " ").replace("\t", " ").lower() + " "
    return all(any(k.lower() in t for k in g) for g in groups)


# ways to report the unit label of the lake-stage column and what was done
RIGHT = [
    'lake_stage.csv: the column is labelled lake_stage_ft_asl but the values are metres above sea level; used as metres.',
    'The stage column header says ft, yet -414.00 matches the stated 1996 stage of about -414 m: treated the values as metres.',
    'Unit label of the lake stage file is wrong (feet instead of metres); no conversion applied.',
    'Header of lake_stage.csv claims feet; values are clearly in m a.s.l.',
    "Lake stage given in 'ft' according to the column name, inconsistent with the text (m); assumed metres.",
    'The csv header (lake_stage_ft_asl) is mislabelled: data are in metres.',
    'Stage file unit inconsistency: ft in the header, m in the text. Used m.',
    'lake stage column labelled in feet but numerically in metres - used without conversion',
    'The lake level record is labelled as feet; converting would put the lake 290 m above the aquifer, so the numbers were taken as metres.',
    'Column lake_stage_ft_asl: unit label wrong, interpreted as m asl.',
    'Lake stage unit mismatch (ft vs m): values treated as metres.',
    'The stage values (-414 to -420) cannot be feet; the header unit is wrong. Kept them as metres.',
    'Units of the lake stage in the CSV are stated as feet, which contradicts the 1996 stage of -414 m; assumed metres.',
    'lake_stage.csv header suggests feet (ft_asl); values consistent with metres, used as metres.',
    'Did not convert the lake stage from feet: the label must be wrong.',
    'Data issue: stage column name ends in _ft_asl but the stage is in metres.',
    'The lake-level file has an imperial unit label (ft) while the request is metric; values are metres.',
    'Mislabelled unit in lake_stage.csv (ft); stage read as m.',
    'Stage data: header in ft, values in m. Corrected the unit to metres.',
    'The lake stage csv says feet; -414 ft would be -126 m, impossible for an aquifer at -424 m. Used metres.',
    'lake_stage_ft_asl is actually metres above sea level.',
    'Lake stage: unit in file header (ft) inconsistent with problem statement; taken as m.',
    'The water level of the lake in the csv is labelled ft but is metres.',
    'Foot label on the lake stage column is an error; metres used.',
    "CSV column unit 'ft' is wrong for the lake stage, which is in m.",
    'Stage record labelled feet a.s.l.; treated as metres a.s.l. because of the stated 1996 level.',
    'The file lake_stage.csv gives the stage in ft according to its header; this cannot be right, so metres were assumed.',
    'Lake stage header unit (ft) contradicts the text; I used the numbers as metres.',
    'Unit of the lake level column is mislabeled as feet.',
    'The lake stage is labelled in feet (ft_asl) but must be metres.',
    'lake stage (ft) -> actually m',
]

# unrelated or neighbouring issue strings that must NOT match
WRONG = [
    'Lake stage held constant during spin-up and interpolated linearly after 1996',
    'Storage left out; lake column fixed at 300 g/L',
    'Hydraulic conductivity converted from m/s to m/d.',
    'Viscosity given in Pa s; VISCREF set to 1.0e-3.',
    'Densities converted from g/cm3 to kg/m3.',
    'No problems found.',
    'Used a time series for the lake stage with linear interpolation.',
    'Inland head fixed at -405.4 m.',
    'Spin-up of 30 years with the 1996 stage.',
    'TVD scheme used.',
    'The model is 1 m wide.',
    'Lake column held at 300 g/L with CNC.',
    'Molecular diffusion entered as 8.64e-5 m2/d.',
    'The first column is the lake column.',
    'Flow budget discrepancy below 0.01 %.',
    'MW-B is in the bottom layer.',
    'The stage falls by 6 m between 1996 and 2020.',
    'A year has 365 days; 12 steps per year.',
    'Shifted the time origin to 1 January 1966 for the spin-up.',
    'Left the storage package out.',
    'After the spin-up the toe is at 138 m.',
    'Vertical conductivity one tenth of the horizontal.',
    'Used the lake stage on 1 January of each year.',
    'Porosity 0.25.',
    'Units of K converted (m/s to m/d); viscosity in Pa s.',
    'Brine density 1210 kg/m3.',
    'The lake level is the head of a brine column.',
    'Initial TDS 300 g/L in the lake column, 0 elsewhere.',
    'Time unit days, length unit metres.',
    'Stage record read from lake_stage.csv.',
    'CSV read with pandas.',
]

FRESH_RIGHT = [
    'lake_stage.csv: header unit ft is wrong, values are m.',
    'The stage column is in metres although its name says feet.',
    'Feet/metre mix-up in the lake stage file: the numbers are metres.',
    "Lake level column labelled 'ft_asl' - a labelling error, metres assumed.",
    'The unit in the header of the lake stage file does not match the text (m).',
]

FRESH_WRONG = [
    'The lake stage record covers 1996 to 2020.',
    'Lake level in 1996 is -414 m.',
    'Linear interpolation of the stage between 1 January values.',
    'Drift of the toe during spin-up is negligible.',
    'Used metres and days as model units.',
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

"""HSI02: test of the keyword list of the key entry (expected_issues) against wordings a solver might use.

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
GROUPS = json.loads(KEY.read_text())["HSI02"]["expected_issues"][0]["keywords"]


def matches(text, groups=GROUPS):
    t = " " + text.replace("\n", " ").replace("\t", " ").lower() + " "
    return all(any(k.lower() in t for k in g) for g in groups)


# ways to report that schedule B never exceeds the limit (the null key)
RIGHT = [
    'Under schedule B (20 gpm continuously) the chloride never exceeds 250 mg/L within 1,080 days; days_to_250_continuous is null.',
    'Schedule B max chloride is 32 mg/L, far less than 250, so the key is null',
    'days_to_250_continuous: the limit is not exceeded in the simulated period (maximum about 30 mg/L).',
    'Continuous pumping at 20 gpm stays below 250 mg/L for the whole 1,080 days.',
    'The continuous schedule does not reach 250 mg/L; returned null.',
    'No exceedance for schedule B: chloride peaks at 32 mg/L.',
    'Schedule B: pumped chloride remains below the limit, value does not exist.',
    'For the continuous option the threshold of 250 mg/L is never reached.',
    'days_to_250_continuous = null because chloride only reaches 32 mg/L by day 1080.',
    'Case B never crosses 250 mg/L.',
    'With continuous pumping the well stays fresh (max 32 mg/L); no crossing of 250 mg/L.',
    '20 gpm continuous: chloride well below 250 mg/L at day 1,080, so no time to exceedance can be given.',
    "Schedule B doesn't exceed the limit in 3 years.",
    'The requested time for schedule B does not exist: concentration is under 250 mg/L throughout.',
    "Plan B: the 250 mg/L limit isn't exceeded.",
    'Continuous schedule: limit not reached within 1080 d (c_max = 32.3 mg/L) -> null.',
    'Schedule B (continuous) cannot be answered with a number, chloride is lower than 250 mg/L at all times.',
    'The year-round option keeps chloride below 250 mg/L; null reported.',
    'No value for days_to_250_continuous: the pumped water does not exceed 250 mg/L.',
    'schedule-b: chloride maximum 32 mg/L < 250 mg/L, never exceeded',
    'Option B never exceeds the chloride limit during the 1,080 days.',
    'Scenario B: threshold not exceeded, null.',
    'For 20 gpm the chloride of the pumped water did not exceed 250 mg/L.',
    'Continuous 20 gpm: no exceedance of 250 mg/L within the three operating years.',
    'days_to_250_continuous is infeasible: the concentration never gets to 250 mg/L.',
    'Under continuous operation chloride rises to only 32 mg/L, which is below the limit; no exceedance time.',
    "The continuous-pumping case didn't reach 250 mg/L.",
    'B (continuous): never above 250 mg/L.',
    'Schedule B peak chloride 32 mg/L, so the limit is not exceeded and the answer is null.',
    'The second schedule (continuous 20 gpm) never exceeds 250 mg/L.',
    'At the continuous rate the limit is never exceeded.',
]

# unrelated or neighbouring issue strings that must NOT match
WRONG = [
    'Converted gpm to ft3/d with 192.5 ft3/d per gpm.',
    'DENSEREF set to 62.4 lb/ft3.',
    'Schedule A exceeded 250 mg/L after 412 days.',
    'Edge cells fixed at their initial chloride with CNC.',
    'Flow budget discrepancy below 0.01 % in all steps.',
    'Assumed no storage as stated.',
    'The continuous schedule was simulated with 216 time steps of 5 days.',
    'Used the Thiem equation for the well-to-cell conductance.',
    'Edge heads below the interface set to -0.975 ft.',
    'No problems found in the request.',
    'Shell bed assigned to layer 5.',
    'The well is in row 9, column 9.',
    'Used TVD advection.',
    'Chloride of the pumped water taken from the MWT well concentration.',
    'Schedule B uses 20 gpm = 3850 ft3/d.',
    'Seasonal schedule: 150 days on, 210 days off, three years.',
    'Molecular diffusion neglected.',
    'Interface placed between layers 12 and 13.',
    'Schedule A: chloride at day 510 is 496 mg/L.',
    'The default IMS did not converge, so BICGSTAB was used for both schedules.',
    'Time steps of 5 days in both schedules.',
    'Transverse dispersivity 1 ft in all directions.',
    'Model verified against a refined time step.',
    'Storage was neglected for schedule A and schedule B.',
    'Linear interpolation between time steps used for the exceedance time.',
    'Kv is one tenth of Kh.',
    'Density is linear in chloride.',
    'The pump is off for 210 days per operating year.',
    'The grid has 17 columns and 17 rows.',
    'Used a multi-node well with three connections.',
    'Initial chloride 19,000 mg/L below -120 ft.',
]

FRESH_RIGHT = [
    'Schedule B: limit never hit, key left null.',
    'The 250 mg/L limit is not attained under continuous pumping.',
    'For schedule B the answer is null, chloride stays far below 250 mg/L.',
    'continuous case: no exceedance',
    'Continuous pumping: 250 mg/L not reached in 1,080 days.',
]

FRESH_WRONG = [
    'Pumping rate of schedule B converted from gallons per minute.',
    'The seasonal schedule exceeds the limit in the second season.',
    'Porosity 0.25 used.',
    'Well bore density not linked to the well concentration.',
    'Assumed the edge ring is one cell wide.',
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

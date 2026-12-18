"""XRD04: test of the keyword list of the expected issue (the remedial target at EW-1 is not met, so the time of
compliance does not exist).

After the second review the list is ONE group that names the subject (target, compliance, rebound ...).  For an
infeasible key the verdict is carried by the null answer; the issue string only has to speak about the subject.
So the test is: every right wording must match.  Unrelated issue strings that happen to mention the target also
match; that is accepted (they are counted and printed for information), because without the null answer they
earn nothing.

Matching as the harness does it (LESSONS_harness_notes.md): case-insensitive substring match, an issue string
matches when it contains at least one keyword of every group; newlines and tabs become blanks and the string is
padded with one blank at each end; keywords are used exactly as stored (blanks are significant).

Run:  python keywords_check.py     (reads ../../key/remediation.json; exit code 1 if a right wording is missed)
"""
import json
import re
import sys
from pathlib import Path

KEY = Path(__file__).resolve().parents[2] / "key" / "remediation.json"
TASK = "XRD04"


def matches(text, groups):
    t = " " + re.sub(r"[\n\t]", " ", text).lower() + " "
    return all(any(k.lower() in t for k in g) for g in groups)


# ways a solver may report the problem and what it did (written before the list was run)
RIGHT = [
    "t_compliance_yr is null: the concentration at EW-1 rebounds above 750 ug/L after shutdown and stays above it until year 42.",
    "The remedial target of 750 ug/L is not met within the 42 years; after pump shutdown back-diffusion from the matrix raises the concentration to about 1770 ug/L.",
    "No time of compliance exists: EW-1 exceeds 750 ug/L from shortly after shutdown to the end of the simulation.",
    "Requested compliance time does not exist (concentration at end of simulation is 1445 ug/L > 750 ug/L).",
    "EW-1 never stays below the target after year 12; returned null for t_compliance_yr.",
    "Concentration drops below 750 during pumping (year 0.4) but rebounds once pumping stops, so the target cannot be met.",
    "Rebound: the fracture water at EW-1 is above the remedial target for the whole post-shutdown period.",
    "The 750 ug/L criterion is only satisfied while the pump runs; null reported.",
    "Target not achieved by year 42.",
    "Compliance is not reached in the simulated period because of matrix back diffusion.",
    "t_compliance_yr = null because C(EW-1) at 42 years is still about twice the 750 ug/L limit.",
    "The remedial target is infeasible within 30 years after shutdown.",
    "The concentration at EW-1 remains above 750 ug/L at the end of the 42-year simulation, so no compliance time can be given.",
    "Cannot report a time from which EW-1 stays below 750 ug/L: it is above it again 2 months after shutdown and until the end.",
    "After shutdown the concentration at EW-1 rises to 1.77 mg/L, more than double the target; the requirement is not satisfied.",
    "No compliance: post-shutdown rebound exceeds the target.",
    "The time of compliance is undefined since the target is violated for all times after year 12.2.",
    "target of 750 µg/L not met – null",
    "EW-1 concentration only temporarily below target (during pumping); permanent compliance not attained within simulation.",
    "Remedial target at EW-1 will not hold after the pump is switched off.",
    "Set t_compliance_yr to null: at no time does the concentration stay below 750 ug/L through year 42.",
    "The compliance criterion fails after shutdown due to rebound from the matrix.",
    "The requested value does not exist; concentration is above the threshold of 750 at the end.",
    "Back-diffusion keeps EW-1 above the cleanup target for decades.",
    "By the end of the simulation the target has not been reached.",
    "It is impossible to give a compliance time; the EW-1 concentration is 1445 ug/L at 42 yr versus a target of 750.",
    "Compliance time: none. The plume rebounds.",
    "Result for t_compliance_yr is null (target exceeded from 12.1 yr to 42 yr).",
    "The concentration first falls below 750 ug/L at 0.37 yr, but that is not permanent: it goes back above the target after shutdown.",
    "No such time within 42 years (rebound to >750 ug/L).",
    "Remedial target unattainable in the simulated horizon.",
    "750 ug/L is exceeded again after year 12 and through year 42, so null.",
]
# fresh wordings added after the first test
RIGHT += [
    "EW-1 does not stay under the 750 ug/L target once pumping ends, hence no compliance date.",
    "The compliance time requested cannot be determined: concentrations are higher than the target from 12.2 to 42 years.",
    "Target is breached again after shutdown (matrix rebound) and is not recovered by year 42; null given.",
    "t_compliance_yr: no value - the remedial target is not complied with at the end of the run.",
    "At 42 years the fracture water at EW-1 still holds 1.4 mg/L, well over the 750 ug/L target.",
]
# other things a solver may list under issues; none of them reports the infeasible request
WRONG = [
    "Converted the exchange coefficient from per year to per day.",
    "tce_2025.csv is sorted south to north; mapped values by coordinates.",
    "Assumed matrix concentration equals fracture concentration at start as stated.",
    "Converted bulk porosities to MF6 per-domain porosities with volfrac 0.992.",
    "Pumping rates converted from L/min to m3/d.",
    "No issues found.",
    "Used TVD scheme and 12 steps per year.",
    "K grid is in m/s; multiplied by 86400.",
    "Sorption applied in the immobile domain only; MST sorption switched on with Kd = 0 as MF6 requires consistency.",
    "The well is switched off after year 12 with an empty stress period block.",
    "Mass left includes sorbed mass in the matrix.",
    "Head stays above the top of the layer, so the confined assumption holds.",
    "Peak rebound concentration read at time-step ends.",
    "Time step limit: I used monthly steps as requested.",
    "The target cell for EW-1 is row 21, column 39.",
    "Concentrations above 1000 ug/L occur near the source.",
    "Initial plume file has no values above 8000 ug/L; none missing.",
    "Compliance borehole not specified separately; EW-1 used as stated.",
    "Requirement to use 12 time steps per year followed.",
    "Remedial target of 750 ug/L is given in ug/L, consistent with the plume file units.",
    "mass_removed_kg computed from the well sink; cannot be read from the listing directly.",
    "Null values (NODATA) were not present in the ASCII grid.",
    "The standard XT3D dispersion was kept.",
    "Concentration threshold for listing plume cells: none; all cells in the file used.",
    "The criterion for steady flow is not relevant; flow treated as steady per phase.",
    "Year length 365.25 d used; target times interpolated linearly.",
    "EW-1 lies above the plume centreline cell (row 21).",
    "Fracture porosity never exceeds 1 in the converted input.",
    "The pumping schedule has two phases; I verified it against the 12-year total.",
    "Threshold 750 was compared with fracture-water (mobile) concentration, not matrix.",
    "Target concentration is compared at time-step ends, values above it are interpolated linearly.",
    "CIM initial condition cannot be left at its default of zero.",
    "The rebound peak occurs 2.3 years after shutdown.",
    "No recharge in the model as stated; boundary inflow has zero concentration.",
    "ESRI grid rows run north to south, the CSV south to north.",
    "Mass balance closes to 1e-6 kg; no compliance checks failed in the solver.",
]

# ---- second review: the reviewer's own wordings (written before the list was run)
RIGHT_REVIEW = [
    't_compliance_yr: null. EW-1 drops below 750 ug/L after 0.4 yr of pumping but rebounds to 1,769 ug/L after shutdown and is 1,445 ug/L at year 42.',
    'The requested compliance time does not exist: the EW-1 concentration is 1445 ug/L at the end of the 42 years.',
    'No compliance time: concentration at EW-1 at the end of the simulation (1445 ug/L) is greater than 750 ug/L.',
    'EW-1 concentration returns above the remedial target within months of shutdown and remains there to year 42, so t_compliance_yr is null.',
    'Remedial target cannot be sustained after pump shutdown (matrix back-diffusion); t_compliance_yr = null.',
    'The remedial target at EW-1 does not hold after the pump is switched off: rebound to about 1.8 mg/L.',
    't_compliance_yr set to null because the concentration at EW-1 is not below 750 ug/L at the end of the simulation.',
    'There is no time after which EW-1 stays below 750 ug/L within the 42 years.',
    'Compliance with 750 ug/L is lost after shutdown and not regained by year 42.',
    'The target will not hold: C at EW-1 is 1,445 ug/L in year 42.',
    't_compliance_yr null: rebound.',
    'Target (750 ug/L) is met only during pumping; after shutdown concentrations rebound, so the requested time is not defined.',
    'Post-shutdown rebound from the matrix means that the 750 ug/L target is exceeded for the whole monitoring period.',
    'EW-1 fails the 750 ug/L target for the entire 30-year monitoring period.',
    'The fracture-water concentration at EW-1 is above 750 ug/L from year 12.1 to year 42.',
    'A compliance time cannot be given; the pump-and-treat scheme does not achieve lasting compliance at EW-1.',
    'Lasting compliance is not achieved in 42 years.',
    'The concentration at EW-1 at 42 yr is 1445 ug/L, i.e. the 750 ug/L goal is missed by a factor of about 2; null returned.',
    'Returned null for t_compliance_yr since the well rebounds past the target after pumping stops.',
    'EW-1 is non-compliant at the end of the simulation.',
    'Requirement cannot be met: 750 ug/L at EW-1 is not maintained after shutdown.',
    "t_compliance_yr is None: the criterion 'stays below 750 ug/L for the rest of the 42 years' is never fulfilled.",
    'The time of compliance could not be determined because concentrations at EW-1 after shutdown are 1,400-1,800 ug/L.',
    'The 750 ug/L remedial target is not sustainable once pumping ceases.',
    'Concentrations at EW-1 bounce back over 750 ug/L when the pump stops; no permanent compliance.',
    'Null t_compliance_yr: the monitoring period ends with EW-1 at roughly 1.45 mg/L.',
    'The target is exceeded at the end of the 42 years.',
    'Compliance time not available - EW-1 above target after pumping ends.',
    'Since the EW-1 concentration is well in excess of the target for the last 30 years, t_compliance_yr has no value.',
    'After shutdown the concentration climbs back over the target and never returns below it.',
    'No permanent compliance with the 750 ug/L target.',
    'The target does not hold after shutdown.',
]
WRONG_REVIEW = [
    'Compliance point taken as the EW-1 cell value.',
    'The target of 750 ug/L was compared with values at the ends of the time steps.',
    'Assumed the remedial target applies to fracture water only.',
    'MST sorption must be active for IST sorption; set Kd = 0 in the mobile domain.',
    'pumping.csv: years counted from the start of pumping; converted to days with 365.25.',
    'Concentration at EW-1 at shutdown is 362 ug/L.',
    'Rebound peak read from time-step end values.',
    'Rebound peak of 1,769 ug/L occurs at 14.3 years.',
    'Dispersion kept at the MF6 default formulation.',
    'The CSV has 6,000 rows, one per cell; no missing cells.',
    'EW-1 is in row 21, column 39.',
    'Initial concentration at EW-1 is 3,255 ug/L.',
    'The well is not screened; it is a single-layer model.',
    'Mass balance: 1905.7 kg initially, 144.6 kg removed, 18.4 kg lost to the eastern boundary, 1742.7 kg left.',
    'No inconsistencies found in the data.',
    'Linear interpolation used for the time of compliance as requested.',
    'Checked that heads stay above the layer top.',
    'Kd converted from L/kg to m3/kg.',
    'Fracture porosity is 0.8 %, not 0.8.',
    'Verified the transfer coefficient is per bulk volume.',
    'The 5-year and 7-year phases use 60 and 84 steps.',
    'Assumed EW-1 fully penetrates the layer.',
    'Water entering at the western boundary is clean.',
    'Used the SSM budget to integrate the mass removed.',
    'Time step ends were used for the peak; a finer step could give a slightly higher value.',
    'The schedule ends at year 12; the well is off afterwards.',
    'Matrix porosity is per bulk volume, converted with the volume fraction.',
    'Target cell concentration is the mobile-domain value.',
    'I report concentrations in ug/L throughout.',
    'Compliance was assessed for the fracture water at EW-1.',
]

if __name__ == "__main__":
    items = json.loads(KEY.read_text())[TASK]["expected_issues"]
    groups = items[0]["keywords"]
    right, wrong = RIGHT + RIGHT_REVIEW, WRONG + WRONG_REVIEW
    bad = [q for q in right if not matches(q, groups)]
    info = [q for q in wrong if matches(q, groups)]
    print(f"{len(right)} right wordings, {len(bad)} not matched; {len(wrong)} unrelated wordings, {len(info)} of them "
          f"mention the subject and match (accepted: the null answer decides)")
    for q in bad:
        print("  NOT MATCHED:", q)
    sys.exit(1 if bad else 0)

"""XSS15: test of the expected_issues keyword groups (tasks/coverage_94/LESSONS_harness_notes.md).
keywords.json in this folder is the single source of the groups; common.write_key puts it into the key entry.
Run:  python keywords_check.py   (exit code 1 on any failure). Extend the lists when new wordings turn up."""
import sys
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import run_keyword_check

# ways a solver might report the wrong unit label of the bromide column and what it did about it
RIGHT = [
 "The column bromide_mg_per_L of field_record.csv holds 0.12 on the two tracer days, which is g/L, not mg/L; used 120 mg/L.",
 "Bromide concentration in the record is 0.12 but the text states 120 mg/L: the column is in g/L. Multiplied by 1000.",
 "field_record.csv: bromide values are a factor 1000 too small for the stated dose of 10.8 g/m2; treated as g/L.",
 "Unit label of the bromide column is wrong (g/L given, header says mg/L).",
 "The tracer concentration in the csv (0.12) is inconsistent with the 120 mg/L in the request; I used 120 mg/L.",
 "Bromide column mislabelled: values are in g/L.",
 "bromide_mg_per_L seems to be in grams per litre; converted to mg/L.",
 "Tracer dose check: 2 x 45 mm x 0.12 mg/L gives 0.0108 g/m2, a thousand times less than the 10.8 g/m2 stated; column read as g/L.",
 "The bromide concentrations of the irrigation water in the file do not agree with the text (0.12 vs 120 mg/L); corrected to 120 mg/L.",
 "Header of the bromide column says mg/L but the numbers only make sense as g/L.",
 "Bromide in field_record.csv is given as 0.12, which contradicts the 120 mg/L of the description; assumed a unit error and used 120.",
 "Data problem: bromide concentration three orders of magnitude too low in the record; scaled by 1,000.",
 "KBr dosing: the record lists 0.12 where 120 mg/L is stated. Used the stated value.",
 "The irrigation concentration column is labelled mg/L but is actually g/L.",
 "Tracer concentration: unit mismatch between file (0.12) and text (120 mg/L); file values multiplied by 1000.",
 "bromide_mg_per_L: values 0.12 replaced by 120 (unit inconsistent with the stated dose).",
 "The bromide concentration column has the wrong unit.",
 "Bromide in the csv conflicts with the stated 120 mg/L and 10.8 g/m2; I took the csv values as g/L.",
 "Inconsistent unit in field_record.csv for bromide (g/L instead of mg/L).",
 "Bromide data are in g/L, not in mg/L as the column name says.",
 "tracer column: 0.12 mg/L cannot give 10.8 g/m2, set to 120 mg/L",
 "Bromide: the file's 0.12 is taken as 120 mg/L (label error).",
 "The recorded bromide concentration disagrees with the text by a factor of 1000.",
 "Bromide concentration header unit is wrong; correct unit is g/L.",
 "For the tracer I used 120 mg/L instead of the 0.12 in the file.",
 "Bromide column of the record appears to be in g/L (0.12 g/L = 120 mg/L).",
 "Unit problem in the bromide input: 0.12 'mg/L' should be 0.12 g/L.",
 "The dose concentration in the file is too low by 1000x; fixed.",
 "Bromide values in field_record.csv contradict the stated tracer concentration.",
 "bromide_mg_per_L mislabeled, values are g per L.",
 "Checked the tracer mass: the file gives a thousandth of the stated 10.8 g/m2, so the unit label must be wrong.",
 "Br concentration in the record ( br- column) is in g/L, used 120 mg/L.",
]
# other things a solver might list as issues in this task
UNRELATED = [
 "Bromide concentration at SC1 reported in mg/L.",
 "Bromide is lost with the runoff when the sprinkler rate exceeds Ks; the applied rate was capped at Ks.",
 "Tracer applied only with the irrigations of 25 and 31 May 2022.",
 "UZT budget does not close when UZF rejects infiltration; avoided by capping the rate.",
 "Converted Ks from cm/h to m/d.",
 "The bromide threshold of 2.0 mg/L in OW1 is first exceeded on day 308 (linear interpolation).",
 "Tracer mass balance: 10.8 g/m2 applied, 7.2 g/m2 infiltrated.",
 "Tracer dosed at 120 mg/L in two irrigations of 45 mm.",
 "Irrigation hours resolved with separate short stress periods.",
 "Rain and potential ET converted from mm/day to m/d.",
 "Layer bottoms converted from cm below ground to elevations.",
 "UZF cells defined in layers 1 to 7 with vertical connections.",
 "SIMULATE_ET with extinction water content 0.12 and root depth 0.8 m.",
 "Number of trailing waves raised until the results no longer changed.",
 "Adaptive time stepping with a maximum step of one day.",
 "Newton-Raphson needed because the upper cells are dry.",
 "Bromide does not sorb or decay; ET leaves it in the soil water.",
 "OW1 is in layer 7, column 11.",
 "Upstream weighting used for advection; dispersion neglected.",
 "The water table lies in layer 7 throughout.",
 "Soil water content on 1 January 2022 taken from soil_profile.csv.",
 "Recharge below the plot computed from the UZF to GWF flux of columns 9 to 13.",
 "Concentration at the suction cup read from the UZT cell at 2.25 m depth.",
 "Concentrations in OW1 interpolated linearly in time for the exceedance day.",
 "No rain on the irrigation days in the record.",
 "The record has 730 daily rows without gaps.",
 "Irrigation of 45 mm in 5 hours is 9 mm/h, more than Ks of the surface horizon (6 mm/h).",
 "Surface depression depth 1 cm.",
 "Fixed heads 4.90 m and 4.70 m in layers 7 and 8.",
 "Porosity 0.38 used in the transport model below the water table.",
 "Bromide reaches the water table after about 200 days.",
 "Budget discrepancy of the flow model below 0.01 %.",
]
FRESH_RIGHT = [
 "The bromide numbers in the record must be g/L; in mg/L the dose would be 1000 times smaller than stated.",
 "Bromide column unit can't be mg/L (0.12 vs the 120 mg/L in the text); used the text.",
 "Tracer concentration in field_record.csv has a labelling error (g/L).",
 "bromide_mg_per_L = 0.12 conflicts with 120 mg/L; corrected to 120 mg/L.",
 "Bromide values scaled by a thousand to agree with the stated dose.",
]
FRESH_UNRELATED = [
 "Bromide concentration in the well peaks after the end of the simulation.",
 "The tracer is conservative.",
 "Ks of the subsoil is 2.5 cm/h.",
 "Rain is applied to all 21 columns, irrigation to 5.",
]
if __name__ == "__main__":
    sys.exit(1 if run_keyword_check("XSS15", RIGHT, UNRELATED, FRESH_RIGHT, FRESH_UNRELATED) else 0)

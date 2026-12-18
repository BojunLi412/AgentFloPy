"""XSU07: test of the keyword list of the expected issue (error of candidate C listed as 0.04 ug/L instead of 40 ug/L).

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

TID = "XSU07"
FIELD = "expected_issues"
KEYFILE = Path(__file__).resolve().parents[2] / "key" / "sens_uncert.json"

RIGHT = [
    'candidate_measurements.csv: the error of candidate C is given as 0.04 ug/L, inconsistent with the 40 ug/L stated in the request; 40 ug/L was used.',
    'MW-9 measurement error listed as 0.04 ug/L; treated as 0.04 mg/L = 40 ug/L.',
    'Unit error in row C of the candidate table: error_sd 0.04 should be 40 ug/L.',
    'The error for measurement C appears to be in mg/L rather than ug/L; corrected to 40 ug/L.',
    'Measurement C: error_sd inconsistent with the request (0.04 vs 40 ug/L); used 40.',
    "C's standard deviation is a factor of 1000 too small; assumed 40 ug/L as stated for all TCE samples.",
    'error_sd of candidate C (0.04 ug/L) is implausible given the 40 ug/L total error; replaced by 40 ug/L.',
    'The TCE error of the new well MW-9 is mislabelled: 0.04 is in mg/L, not ug/L.',
    'Candidate C error 0.04 ug/L conflicts with the text (40 ug/L) and with candidate B; corrected.',
    'Data issue: third candidate has error_sd = 0.04 ug/L, a typo for 40 ug/L (0.04 mg/L).',
    'The measurement error of C was corrected from 0.04 to 40 ug/L.',
    'Inconsistent error for MW-9 (0.04 ug/L in the file, 40 ug/L in the request); the request value was used.',
    'One TCE measurement error in candidate_measurements.csv is listed as 0.04 ug/L instead of 40 ug/L.',
    'candidate C: unit label wrong, the 0.04 is mg/L',
    'Error_sd for C looks like it was entered in mg/L (0.04) while the unit column says ug/L; used 40 ug/L.',
    'The file gives 0.04 ug/L for MW-9 but the request says 40 ug/L for TCE samples; I used 40 ug/L.',
    "Candidate C's error (0.04 ug/L) is 1000x smaller than B's (40 ug/L) for the same kind of sample: treated as a unit mistake.",
    'Corrected the error standard deviation of measurement C to 40 ug/L (file says 0.04).',
    'The 0.04 ug/L error of the MW-9 sample cannot be right (total sampling error is 40 ug/L); set to 40 ug/L.',
    'Row C error_sd=0.04 ug/L does not match the stated 40 ug/L; assumed a mg/L vs ug/L mix-up.',
    'MW-9: error 0.04 ug/L is unrealistic, should be 40 ug/L like MW-4.',
    'The error of the third measurement was given in the wrong unit (0.04 mg/L written as ug/L).',
    'Candidate C error_sd changed to 40 ug/L because 0.04 ug/L contradicts the request.',
    'Error for C is three orders of magnitude too small in the CSV; used the 40 ug/L from the text.',
    'Found an inconsistency: candidate C has error_sd 0.04 with unit ug/L, whereas the text and candidate B give 40 ug/L.',
    'Assumed error_sd of C is 0.04 mg/L, i.e. 40 ug/L.',
    'The CSV entry for MW-9 (0.04 ug/L) was replaced by 40 ug/L.',
    'The error listed for measurement C is too small by 1,000 (unit error); corrected.',
    'TCE error of candidate C set to 40 ug/L; the 0.04 in the file is a unit slip.',
    'C: 0.04 ug/L is suspicious; the stated total error for TCE samples is 40 ug/L, which I applied.',
]

WRONG = [
    'Converted the measurement errors of B and C from ug/L to mg/L to match the model.',
    "Converted C's error 0.04 ug/L to 4e-5 mg/L.",
    'The model works in mg/L; results are reported in ug/L.',
    'Head error of candidate A is 0.03 m.',
    'No issues found.',
    'The solver closure of the delivered model was tightened.',
    'Output control saves concentrations only at the end of the stress periods; observations were added.',
    'PW-2 is a MAW well; the MWT concentration was used.',
    'Both DECAY and DECAY_SORBED were perturbed for the half-life.',
    'Sensitivities are per log10 cycle.',
    'Candidate A is nearly worthless because heads do not inform transport parameters.',
    'Candidate C reduces the standard deviation most.',
    'Measurement B is at MW-4 in layer 2.',
    'The prior covariance is diagonal.',
    'The sampling date is the end of step 44 of period 2.',
    'The peak occurs in 2028.',
    'Zone 2 of layer 2 was identified from zones_layer2.txt.',
    'Posterior variance formula applied to each candidate on its own.',
    'error_sd squared was used as the error variance r.',
    'The dispersivity ratios were kept when alpha_L was perturbed.',
    'The source concentration is the auxiliary variable of the LEAK package.',
    'Time step halving changes the peak by 1.6 %.',
    'The concentration of the layer-2 cell differs from the well concentration by 12 %.',
    'A year is 365.25 days.',
    'The error of B is 40 ug/L = 0.04 mg/L in model units.',
    'The prior standard deviation of the peak is 75 ug/L.',
    'MW-9 is a new well in layer 2, row 14, column 43.',
    'The unit of the head error is metres.',
    'K and K33 of the channel zone were multiplied together.',
    'Used a forward difference with factor 1.02.',
    'Concentrations in candidate_measurements.csv are in ug/L and were converted.',
    'The half-life sensitivity is 337 ug/L per log10 cycle.',
]

FRESH_RIGHT = [
    'The CSV lists an error of 0.04 ug/L for the MW-9 sample, which must be a units slip for 0.04 mg/L.',
    'Used 40 ug/L for candidate C instead of the tabulated value, which is 1000 times smaller.',
    'error_sd for measurement C corrected (ug/L vs mg/L confusion).',
    'Candidate C: the listed standard deviation is not plausible for a TCE sample; replaced with the stated 40 ug/L.',
    'Third row of candidate_measurements.csv: error inconsistent with the request.',
]

FRESH_WRONG = [
    'Measurement C is taken at the end of 2026, which is the end of a time step.',
    'For C the posterior standard deviation is 29 ug/L.',
    'The label of the parameter column model_input was used to map parameters; candidate C is in layer 2.',
    'The measurement error of B (40 ug/L) and the head error of A (0.03 m) were squared; C likewise.',
    "Converted C's error 0.04 ug/L to 4e-5 mg/L for use with the model output.",
]

# third batch, written after the interruption and tested before any further change of the list
FRESH2_RIGHT = [
    'MW-9 sd looks wrong (0.04); assumed 40',
    'candidate C error should read 40',
    'C error_sd units inconsistent with the request',
    'Error of C in the csv is wrong by a factor 1000',
    'Used 40 ug/L, not the listed 0.04 ug/L, for the new well MW-9.',
]

FRESH2_WRONG = [
    'Specific error variances r were computed in ug/L squared.',
    'The new well MW-9 is the most valuable measurement.',
    'C error variance r = 1600 (ug/L)^2.',
    'The half-life of 14 years is the same in both phases.',
    'B and C are both in layer 2; A is a head.',
]

# fourth batch: written after the lists were extended for the third batch; run without further change
FRESH3_RIGHT = [
    'Inconsistent measurement error for candidate C (0.04 ug/L in file vs 40 ug/L in text).',
    'Fixed the error of MW-9: mg/L mislabelled as ug/L.',
    "The third candidate's error is 1000 times smaller than stated in the request; used the request value.",
]

FRESH3_WRONG = [
    'The time of the peak shifts when K changes.',
    'Candidate B reduces the standard deviation by 26 %.',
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

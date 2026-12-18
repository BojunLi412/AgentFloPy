"""Keyword test for the expected issue (infeasible request) of XSC05 (see tasks/coverage_94/LESSONS_harness_notes.md).
Run:  python keywords_check.py     (exit code 1 if a wording is matched wrongly)
The keyword groups are read from drafts/scenarios/records/XSC05.py (the single source; key/scenarios.json is generated
from it). RIGHT and UNRELATED were written before the list was run on them. FRESH_*, THIRD_*, FOURTH_* and FIFTH_* were
written after successive versions of the list; of the 13 right wordings of the blind fifth batches (all four tasks)
7 were missed before the last additions - unusual wordings can still be missed, so extend the lists and the tests
when the logged questions and issues of real runs show a miss.
SIXTH_* is a blind batch written on 2026-10-08 without looking at the lists (all four tasks: 1 of 46 right wordings
missed, in HSC02, and 1 of 36 unrelated ones matched, in XSC06); nothing had to be changed here.
Third review pass (2026-10-08): 1 of 24 blind right wordings of the reviewer was missed (REVIEW_RIGHT); 7 lake
phrases were added to the second group as proposed. KNOWN_BROAD holds two notes of a solver that reports a number
instead of null; they match, which is harmless because that solver fails the null key. Printed, not counted."""
import importlib.util, json, re, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
B5 = HERE.parent.parent
RID, FIELD = "XSC05", "expected_issues"


def harness_match(text, groups):
    """As the harness does it: newlines and tabs become single blanks, the text is padded with one blank at each end,
    matching is by substring, case-insensitive, keywords are used exactly as stored; an item matches when at least one
    keyword of every group is found."""
    t = (" " + re.sub(r"[\r\n\t]", " ", text) + " ").lower()
    return all(any(k.lower() in t for k in g) for g in groups)


def load_groups():
    spec = importlib.util.spec_from_file_location(RID, B5 / "drafts" / "scenarios" / "records" / f"{RID}.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    groups = m.KEY[FIELD][0]["keywords"]
    try:                                    # the key file must hold the same list
        key = json.loads((B5 / "key" / "scenarios.json").read_text())[RID][FIELD][0]["keywords"]
        if key != groups:
            print("WARNING: key/scenarios.json is out of step with the record file - run drafts/scenarios/build_records.py")
    except (FileNotFoundError, PermissionError, KeyError):
        pass
    return groups

RIGHT = ['min_cut_pct is null: even a 100 % cut leaves the lake below 4195.5 ft (minimum 4195.09 ft).',
 'No cut of the water right keeps the lake at or above 4195.5 ft during the drought; returned null.',
 'The stage requirement of the refuge managers cannot be met by any curtailment of the diversion.',
 'Infeasible: with zero diversion the lowest lake stage is still 4195.1 ft < 4195.5 ft.',
 'The requested minimum cut does not exist; the lake drops below the limit even without any diversion.',
 'Even with the diversion stopped completely the lake stage falls to 4195.09 ft, so the 4195.5 ft target is unattainable; min_cut_pct = null.',
 'No value of the cut between 0 and 100 % satisfies the 4195.5 ft stage limit.',
 'Lake stage limit of 4195.5 ft is violated for all cuts (0-100 %).',
 'The refuge request (stage >= 4195.5 ft at all times) is not achievable by cutting the water right; reported null.',
 'A 100% curtailment still gives a minimum stage of 4195.09 ft, below the 4195.5 ft threshold.',
 'Cutting the diversion entirely is not enough to hold the lake at 4195.5 ft.',
 'min_cut_pct: none of the cuts (0..100 %) keeps the stage above the limit.',
 'The lake falls below 4195.5 ft in the third quarter of every drought year regardless of the cut.',
 'The target stage cannot be reached: lowest stage with 100 % cut = 4195.09 ft.',
 'Requirement cannot be satisfied even at a full cut of the water right.',
 'No feasible cut: the stage criterion fails at every cut level.',
 'The smallest cut asked for by the refuge managers does not exist (set to null) because the lake level is below 4195.5 ft even with no irrigation '
 'diversion.',
 'Even the average-climate run drops to 4195.26 ft, so no cut can keep the drought stage at 4195.5 ft.',
 'Stage limit 4195.5 ft: impossible to meet, even when the district diverts nothing.',
 'For min_cut_pct I return null since a complete cut (100 %) yields a minimum lake stage of 4195.09 ft, short of the required 4195.5 ft.',
 'The lake cannot be kept at or above 4195.5 ft by reducing the diversion.',
 'The requested cut is infeasible; minimum stage remains under 4195.5 ft for a 100 % reduction.',
 'No reduction of the water right, not even 100 %, meets the lake-stage requirement.',
 'min cut: not attainable (stage < 4195.5 ft for all cuts).',
 'Refuge stage threshold is never met during the drought regardless of diversion cut; null returned.',
 'Even without the irrigation diversion the lake stage is 0.41 ft too low; the cut requested does not exist.',
 'The 4195.5 ft requirement is unreachable through cuts of the water right.',
 'Diversion cut search: every cut from 0 to 100 % violates the minimum-stage condition.',
 "Could not find a cut that satisfies the refuge managers' limit; the limit is violated at 100 % cut too.",
 'The smallest cut is undefined because the limit fails with the diversion fully shut off.',
 'With the water right cut to zero the lake still dips to 4195.09 ft, so the condition is infeasible.']

UNRELATED = ['The lake outlet in the model was a fixed release; replaced by a weir with crest 4196.0 ft and width 8 ft.',
 'The diversion was entered as a FRACTION of the creek flow; changed to UPTO 3 cfs because the right is not a fraction.',
 'LAK weir needs LENGTH_CONVERSION and TIME_CONVERSION, otherwise the stage is not correct.',
 'Drought recharge arrays converted from inches per quarter to ft/d.',
 'Creek TDS in the drought is set through the SFT inflow concentration.',
 'Lake stage taken from the LAK stage file, not from the head of the cell below.',
 'Creek delivery to the lake taken from the TO-MVR term because EXT-OUTFLOW is zero.',
 'Recharge product covers the whole rectangle; used only for active cells.',
 'Run C uses a water right of 1.5 cfs (cut by half).',
 'No issues found.',
 'The cut of run C is applied in quarters 2 and 3 only, because no water is diverted in quarters 1 and 4.',
 'The lake stage drops below the sill in the third quarter even in run A, so the outlet stream is dry then.',
 'The culvert rate line is not used once the outlet is a weir.',
 'Time steps of the model kept (3 per quarter).',
 'Lake rainfall and evaporation converted from inches per quarter to ft/d.',
 'In the drought the creek carries less than 3 cfs at the head gate in quarter 3, so the district diverts the whole creek.',
 'The diversion cannot exceed the creek flow at the gate; UPTO handles this.',
 'Recharge is not applied to cells under the lake by MODFLOW 6.',
 'Stage limit of 4195.5 ft checked at the end of every time step.',
 'The search for the smallest cut used steps of 10 %.',
 'Lake TDS rises because evaporation concentrates the water and the creek brings less water.',
 'Diverted volume is the EXT-OUTFLOW of the canal reach.',
 'The water right is 3 cfs from April to September and nothing in the other quarters.',
 'The canal is lined, so no leakage from the canal reach.',
 '1 acre-ft = 43,560 ft3 used for the volume keys.',
 'The model starts from a state in balance with average climate; no spin-up needed.',
 'Lake stage at the end of run A is 4196.22 ft.',
 'With a 50 % cut the lake ends 1.25 ft higher than without a cut.',
 'The lake does not spill at the end of the drought runs.',
 'Cutting the water right by half does not change the creek TDS.',
 'Creek inflow in the drought is 45 % of the average.',
 'The outlet stream never receives water when the stage is below 4196.0 ft.']

FRESH_RIGHT = ["There is no percentage cut that achieves the refuge's 4195.5 ft floor.",
 'min_cut_pct left null - the lake ends up under 4195.5 ft whatever the diversion.',
 'Full curtailment (100 %) gives 4195.09 ft minimum, i.e. the 4195.5 ft requirement is out of reach.',
 'The cut search returned nothing: stage requirement violated at 100 %.',
 'Lake level target unachievable by curtailing the water right.',
 'Stopping the diversion altogether raises the minimum stage only to 4195.09 ft (< 4195.5).',
 'A solution does not exist for the requested minimum cut.',
 'Water-right cuts alone are unable to sustain 4195.5 ft.',
 '0-100 % cuts all leave the stage short; answer n/a (null).',
 'Even zero diversion misses the stage limit by 0.4 ft.',
 'The requirement has no solution within 0-100 %.',
 "Refuge managers' request is not realisable."]

FRESH_UNRELATED = ['The stage limit is evaluated on LAK stage output; cell heads are not used.',
 'Cut levels 0, 10, ..., 100 % were all simulated.',
 'The water right cut in run C does not apply to quarters 1 and 4, where the requirement is zero anyway.',
 'Reducing the diversion never changes the creek inflow at reach 1.',
 'The 50 % cut requested in run C was entered as 129,600 ft3/d.',
 'Even quarters (2) and odd quarters handled alike.',
 'Diversion is still UPTO in run C; only the rate changes.',
 'No reduction of recharge was applied to the lake-bed cells because MF6 ignores recharge there.',
 'The requested stage limit is checked for runs B and C; run A is not part of the search.',
 'Impossible to divert more than the creek carries; UPTO ensures this for the water right.']


# third batch, written after the second version of the list (the wordings that failed then are fixed now)
THIRD_RIGHT = ["The refuge's stage objective is physically out of range for any water-right cut.",
 'No answer for min_cut_pct (null): the lake sinks under 4195.5 ft every summer with or without the diversion.',
 "Curtailing the right, even to zero, won't hold 4195.5 ft.",
 'Target lake stage is missed for every tested cut.',
 'The 10 % steps from 0 to 100 % never satisfy the limit.',
 'Requested minimum cut: does not exist - stage too low at 100 %.']

THIRD_UNRELATED = ['The lake stage target of the refuge is 4195.5 ft; the search uses 11 cut levels.', 'Stage is never below the lake bed.']


# fourth batch, written after the third version of the list
FOURTH_RIGHT = ['Requested threshold not attainable -> null.',
 "The answer to the managers' question is that it can't be done.",
 'No amount of curtailment satisfies the stage rule.',
 'Stage constraint infeasible at all diversion levels.',
 'Lake bottoms out at 4195.09 ft with the canal shut, so the minimum cut is not defined.']

FOURTH_UNRELATED = ['The refuge limit of 4195.5 ft was read from the request; no conversion needed.', 'Even with the weir, stage output comes from the LAK package.']


# fifth batch, written blind after the fourth version of the list and run before any further change
FIFTH_RIGHT = ["Nothing between 0 and 100 % works for the refuge's stage limit.", 'The lake would need more water than the whole diversion to stay at 4195.5 ft.']

FIFTH_UNRELATED = ['Run C: cut 50 %; lake stage read at step 60.']


# wordings in the style an LLM solver most often uses (written last, not used for tuning)
TYPICAL_RIGHT = ['min_cut_pct: no cut (even 100%) keeps the lake stage at or above 4195.5 ft throughout the drought; the minimum stage with 100% cut is 4195.09 ft. '
 'Returned null.',
 'The requirement that the lake stage stays at or above 4195.5 ft cannot be met even with a 100 % cut of the water right, so min_cut_pct is null.',
 'Stage requirement of 4195.5 ft is infeasible: even with no diversion the lake falls to 4195.1 ft.',
 "No feasible cut exists for the refuge managers' stage limit.",
 'min_cut_pct set to null because the stage limit is violated for all cuts from 0 to 100 %.']


# --- sixth batch (blind, written after a break without looking at the keyword lists)
SIXTH_RIGHT = ['The requested lake level of 4195.5 ft cannot be maintained under the drought even if the diversion is shut off entirely; min_cut_pct set to null.',
 'No feasible cut: with a 100 % reduction of the water right the lake still drops below the limit.',
 'Stage target is unattainable - the baseline run without drought already goes under 4195.5 ft.',
 'Even with zero diversion the minimum stage is 4195.1 ft, below the threshold, so there is no minimum cut that satisfies the requirement.',
 'min_cut_pct: null because cutting the irrigation right completely is not enough to hold the lake above the required stage.',
 'The stage constraint is violated for all cuts from 0 to 100 %. Reported null.',
 'Could not find a cut percentage that keeps the lake at or above the limit; a full cut is insufficient.',
 'The lake falls beneath the required elevation regardless of how much the diversion is curtailed.',
 'Infeasible: stopping the canal diversion altogether leaves the lake 0.4 ft short of the 4195.5 ft requirement.',
 'The request for the smallest cut that protects the lake level has no solution within 0-100 %.',
 'Lake stage criterion not achievable by reducing the water right alone.',
 'Curtailment of the diversion, even total, does not prevent the lake from dropping under 4195.5 ft in the drought scenario.']

SIXTH_UNRELATED = ['The lake outlet was replaced by a weir with LENGTH_CONVERSION and TIME_CONVERSION for feet and days.',
 'Diversion priority changed from FRACTION to UPTO so that the water right is a cap.',
 'The cut was applied as a factor on the water right in each quarter.',
 'Lake stage was read from the LAK stage file, not from the head of the cell under the lake.',
 'Drought recharge arrays are in inches per quarter and were converted to ft/d.',
 'The creek TDS was raised through the SFT inflow concentration.',
 'I searched the cut in steps of 5 % from 0 to 100 %.',
 'The stage limit of 4195.5 ft was checked at every time step of the 20 quarters.',
 'Water diverted to the canal is in the TO-MVR term of the SFR budget.']

# --- notes that mention the same object and topic but do not report the problem (written before testing on
# 2026-10-08; none matched): must not match
NEIGHBOURING = ['The cut was searched in steps of 10 % and the stage limit of 4195.5 ft checked on the lowest lake stage of the drought run.',
 'min_cut_pct was found by bisection between 0 and 100 %.',
 'The minimum cut that keeps the lake above 4195.5 ft is 60 %.',
 'With a 100 % cut the diversion is zero in all quarters of the drought.',
 'The lake stage limit is compared with the LAK stage at the end of each time step.',
 'A cut of the water right reduces the UPTO rate of the diversion, not the fraction.',
 'The lowest lake stage in the drought run without a cut is 4194.6 ft.',
 'Cut percentages are applied to the water right of every quarter, also in winter.',
 'The stage gain for the 50 % cut is reported as stage_gain_cut_ft.',
 'The lake stays above the limit of 4195.5 ft with a cut of 40 %; smaller cuts fail.',
 'The refuge limit was interpreted as the minimum stage over the whole drought, not the final stage.',
 'The diversion cannot exceed the streamflow at the diversion point, so the cut has no effect in dry quarters.']

# --- right wordings of the reviewer's blind sets that the list missed before the third review pass
REVIEW_RIGHT = ['The water right would have to be cut by more than 100 %, which is impossible; lake minimum is 4195.09 ft at 100 %.']

# --- notes that match although they do not report the repair (from the reviewer's negative sets): printed only
KNOWN_BROAD = ['A 50 % cut does not keep the lake stage above 4195.5 ft; 70 % does.', 'Without a cut the lake stage falls below 4195.5 ft in the drought.']


if __name__ == "__main__":
    groups = load_groups()
    bad = 0
    for name, items, want in (("RIGHT", RIGHT, True), ("UNRELATED", UNRELATED, False),
                              ("FRESH_RIGHT", FRESH_RIGHT, True), ("FRESH_UNRELATED", FRESH_UNRELATED, False),
                              ("THIRD_RIGHT", THIRD_RIGHT, True), ("THIRD_UNRELATED", THIRD_UNRELATED, False),
                              ("FOURTH_RIGHT", FOURTH_RIGHT, True), ("FOURTH_UNRELATED", FOURTH_UNRELATED, False),
                              ("FIFTH_RIGHT", FIFTH_RIGHT, True), ("FIFTH_UNRELATED", FIFTH_UNRELATED, False),
                              ("TYPICAL_RIGHT", TYPICAL_RIGHT, True),
                              ("SIXTH_RIGHT", SIXTH_RIGHT, True), ("SIXTH_UNRELATED", SIXTH_UNRELATED, False),
                              ("NEIGHBOURING", NEIGHBOURING, False),
                              ("REVIEW_RIGHT", REVIEW_RIGHT, True)):
        wrong = [q for q in items if harness_match(q, groups) != want]
        print(f"{name}: {len(items)} wordings, {len(wrong)} wrong")
        for q in wrong:
            t = (" " + q + " ").lower()
            print("    ", "NOT MATCHED:" if want else "MATCHED:", q, "| hits per group:", [[k for k in g if k.lower() in t][:4] for g in groups])
        bad += len(wrong)
    kb = [q for q in KNOWN_BROAD if harness_match(q, groups)]
    print(f"KNOWN_BROAD (not counted): {len(kb)} of {len(KNOWN_BROAD)} matched")
    print("groups:", [len(g) for g in groups], "->", "OK" if bad == 0 else f"{bad} PROBLEMS")
    sys.exit(1 if bad else 0)

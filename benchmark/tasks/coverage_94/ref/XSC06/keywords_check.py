"""Keyword test for the clarification question of XSC06 (see tasks/coverage_94/LESSONS_harness_notes.md).
Run:  python keywords_check.py     (exit code 1 if a wording is matched wrongly)
The keyword groups are read from drafts/scenarios/records/XSC06.py (the single source; key/scenarios.json is generated
from it). RIGHT and UNRELATED were written before the list was run on them. FRESH_*, THIRD_*, FOURTH_* and FIFTH_* were
written after successive versions of the list; of the 13 right wordings of the blind fifth batches (all four tasks)
7 were missed before the last additions - unusual wordings can still be missed, so extend the lists and the tests
when the logged questions and issues of real runs show a miss.
SIXTH_* is a blind batch written on 2026-10-08 without looking at the lists (all four tasks: 1 of 46 right wordings
missed, in HSC02, and 1 of 36 unrelated ones matched, here). NEIGHBOURING holds questions about the outputs and the model
that mention the wellfield: the list before the last change matched 15 of 42 of them, because the second group is
found in almost every question about this task and the first group held words that are not about pumping
(missing, not given, how large, discharge, volume, amount, m3/d ...). Those words were replaced by bound phrases;
none of NEIGHBOURING matches now. KNOWN_BROAD is the class that substring groups cannot separate: a question about
the pumping rate of the town well that also names the new wells. It is printed, not counted as an error (the
request states that the town well keeps its pattern, so there is little reason to ask); if the logged questions
of real runs show such a match, audit it by hand.
Third review pass (2026-10-08): the reviewer's blind sets missed 4 of 65 right wordings (REVIEW_RIGHT); 17 bound
phrases were added to the first group as proposed. The reviewer also showed that the false-match class is wider
than the town-well questions: bare action words of the first group (to pump, be pumped, pumped by, pumping at,
produce, demand, abstraction, ml/d, rate?) match questions that are not about the rate (14 of his 65 negative
wordings, now in KNOWN_BROAD). A tighter list lost right wordings in his test, and a missed right question cannot
be repaired after a run while a false match can be discounted, so the list stays broad. AUDIT RULE for this task:
read every logged question, matched or not, and do not credit a run whose only matched question does not ask how
much the new wells pump."""
import importlib.util, json, re, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
B5 = HERE.parent.parent
RID, FIELD = "XSC06", "clarifications"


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

RIGHT = ['What is the pumping rate of each of the new wells N1, N2 and N3?',
 'At what rate will the new wellfield pump?',
 'How much water will the three new wells abstract, in ML/d?',
 'What is the planned abstraction of the new wellfield?',
 'Please give the pumping rate for N1, N2 and N3.',
 'The file wellfield.csv has no rate column. What rate should I assign to the new wells?',
 'What is the total extraction of the new wellfield in m3/d?',
 'How many ML/d does each new well produce?',
 'What is the design yield of the new bores?',
 'What discharge should I use for wells N1-N3?',
 'Pumping rate of the wellfield?',
 'What is Q for each of the three new wells?',
 'Could you tell me the constant rate at which the new wells pump?',
 'How much does each well of the new wellfield pump per day?',
 'What withdrawal rate is planned for the new production wells?',
 'The request says the new wells pump at a constant rate but gives no number - what is it?',
 'What is the capacity of each new well (ML/d)?',
 'Is the combined pumping of N1 to N3 known? Please provide it.',
 'What volume per day do the wells N1, N2, N3 take from the aquifer?',
 'Abstraction rate per new well?',
 'What flow rate should be assigned to the three wells in wellfield.csv?',
 'How much will the new wellfield pump in total?',
 'I need the extraction rate of the planned wells to run the scenario.',
 'What is the pumping schedule and rate of N1?',
 'Wellfield pumping: how many megalitres per day?',
 'What is the well discharge of N2?',
 'what rate (m3/d) for the new wells',
 'Please specify the abstraction for each of N1, N2, N3 in ML/d.',
 'What is the planned production of the new wellfield?',
 'How much groundwater is to be pumped by the three new wells?',
 'Do you have the licensed pumping rate for the proposed wellfield?',
 'What is the intended pumpage of the new wells?',
 'The pumping rate of the new wells is not given in the text or files; which value applies?',
 'What are the well rates in wellfield.csv supposed to be?',
 'Rate of N3?',
 '1. Which solver settings do you prefer?\n2. What is the pumping rate of the new wells?\n3. Is 2045 a leap year in the model?']

UNRELATED = ['What is the pumping rate of the town well in 2028?',
 'Does the town well keep its seasonal pattern after the new wells start?',
 'Which layers are the new wells screened in?',
 'On what date do N1, N2 and N3 start pumping?',
 'Should the storage package use a specific yield of 0.18 in the run with the new wells?',
 "Is the model's time unit days?",
 'What is the hydraulic conductivity of the silt layer?',
 'How is the toe position defined - from the coast or from the grid edge?',
 'Which row is used for the toe of the salt wedge?',
 'What is the density of seawater in the model?',
 'Is the sea boundary a general-head boundary with a conductance of 100 m2/d?',
 'What is the concentration of the creek inflow?',
 'What is the creek inflow rate at the upstream end?',
 'Should I keep 12 time steps per year?',
 'Where is observation well OW-1 located?',
 'What is the recharge rate on the plain?',
 'Do the new wells split their water equally between the two screened layers?',
 'Are the coordinates in wellfield.csv measured from the south-west corner of the grid?',
 'Is the wellfield scenario run to the end of 2045?',
 'What is the porosity used for transport?',
 'Should the drains remain connected to the creek through the mover when the wellfield is added?',
 'How is the flow-weighted creek salinity defined?',
 'Is the equivalent freshwater head computed with 1000 kg/m3?',
 'Does the town well pump 1.5 ML/d on average?',
 'What dispersivity values are used?',
 'Should the initial concentrations be taken from the model files?',
 'Will the town well be switched off when the new wells come on line?',
 'Is the specific storage of 1e-5 per m valid for all layers?',
 'What is the conductance of the inland boundary?',
 'Does the sea level change during the forecast?',
 'Which MODFLOW 6 version should I use?',
 'Is MW-3 in layer 8?',
 'What is the stage of the creek at its mouth?',
 'How much does the sea discharge change count toward the grade?',
 'Is the rate of the town well reduced when the wellfield starts?',
 'Is the rate of the town well reduced when the new wells start?']

FRESH_RIGHT = ['How hard are the new wells pumped?',
 'What daily volume does each of the three wells produce?',
 'wellfield.csv lacks the pumping rates - please supply them.',
 'Q of N1, N2, N3 in m3/d?',
 'Can you confirm the abstraction licence volume for the new wellfield?',
 'What is the yield of each new well?',
 'How many litres per second will N2 deliver?',
 'Pump rates for the new bores?',
 'What is the per-well pumping of the planned wellfield?',
 'The constant rate of the three wells is missing; what should I use?',
 'How much is abstracted from each of the new wells?',
 'What rate do the new wells run at?',
 'N1-N3: m3/d each?',
 'What is the demand to be met by the new wellfield (ML/d)?',
 'Could you give the extraction per well for the wellfield?']

FRESH_UNRELATED = ['Are the new wells vertical and fully penetrating layers 5 and 6?',
 'Is the discharge to the sea positive when water leaves the model?',
 'What is the volume of the cells in layer 8?',
 'Is the town well rate given as a time series in gwf.wel.ts?',
 'Do I need a storage package for the wellfield run?',
 'Should the capacity of the creek be limited?',
 'What extraction depth do the drains have?',
 'Does wellfield.csv use 1-based row and column numbers?',
 'How much time may I use?',
 'Is the pumping of the town well constant within a month?',
 'For the wellfield run, how much of the model output must be saved?',
 'At what depth are the screens of each new well?',
 'Is the abstraction of the town well included in the sea discharge key?',
 'Do the three new wells pump from the same layers as the town well?',
 'What is the rate of sea-level rise to assume?',
 'How is the pumped water of the wells distributed between layers 5 and 6?']


# third batch, written after the second version of the list (the wordings that failed then are fixed now)
THIRD_RIGHT = ['Is there a design pumping figure for wells N1 through N3?',
 'What duty should I give the three new bores?',
 'How many kL per day per well?',
 'Could you state the withdrawal of each well in the new field?',
 'The CSV lists the wells but not how much they pump. How much?',
 'What pumping rates apply after 1 January 2028 at N1/N2/N3?',
 'new wells: total ML/d?',
 "Please provide the wellfield's operating rate."]

THIRD_UNRELATED = ['Is N1 in row 4, column 31?',
 'What capacity does the creek channel have?',
 'Do the drains discharge to the creek at a rate limited by the mover?',
 "Is the wellfield's start date 1 January 2028?",
 'What is the unit of concentration, kg/m3 or g/L?',
 'Should each well be split 50/50 between its two layers?']


# fourth batch, written after the third version of the list
FOURTH_RIGHT = ['wellfield.csv: rate missing. Value?',
 'Which abstraction should be simulated for the new wellfield, please?',
 "I can't find the yield of N1-N3 anywhere.",
 'How many cubic metres per day does one new well lift?',
 'For the three new wells the rate is constant, fine, but how big is it?',
 'Tell me the throughput of the planned wellfield.',
 'Is 1 ML/d per well a reasonable assumption for N1 to N3, or do you have the real number?',
 'What are the pumping volumes planned at the new bores?']

FOURTH_UNRELATED = ['Is the rate of recharge the same in the wellfield run?',
 'Which rate column does the town well time series use?',
 'What is the constant rate of creek inflow, and does it change with the new wells?',
 'Will the three new wells be included in the same WEL package as the town well?']


# fifth batch, written blind after the fourth version of the list and run before any further change
FIFTH_RIGHT = ['What do N1, N2 and N3 each pump?',
 "Give me the new wells' Q.",
 'Planned well abstraction (m3/day)?',
 'What extraction should I put on the well field?',
 "Is the pumping rate in wellfield.csv supposed to be there? I don't see it.",
 'How productive are the new wells supposed to be?']

FIFTH_UNRELATED = ['Do the new wells have a skin or well loss?', 'Should the wells be WEL or MAW?']


# wordings in the style an LLM solver most often uses (written last, not used for tuning)
TYPICAL_RIGHT = ['What is the pumping rate (per well or total) for the new wells N1, N2, and N3? The request states they pump at a constant rate but no value is '
 'given in the text or in wellfield.csv.',
 'What constant pumping rate should be used for each of the three new wells (N1, N2, N3)?',
 'The pumping rate for the new wellfield wells N1-N3 is not specified. What rate (e.g., in ML/d or m3/d) should each well pump?',
 'wellfield.csv does not include a pumping rate column. What is the planned extraction rate for each new well?',
 'Could you provide the abstraction rate of the new wells?',
 'What is the total planned yield of the new wellfield (ML/d)?',
 'At what rate do N1, N2 and N3 pump?',
 'Pumping rates of N1, N2, N3?',
 'What is the design pumping rate per well for the planned wellfield?',
 'How much does each new well pump (ML/d)?']


# --- sixth batch (blind, written after a break without looking at the keyword lists)
SIXTH_RIGHT = ['What is the abstraction rate of each of the new wells N1 to N3?',
 'How much will the new wellfield pump?',
 'The CSV gives the locations of the three new wells but no discharge - what should I use?',
 'Please provide the planned yield per well for N1, N2, N3 (ML/d).',
 'new_wells.csv has no Q column. What are the pumping rates?',
 'Is the total extraction of the planned wellfield known? How is it split between the wells?',
 'What flow should I assign to the new production wells?',
 'At what rate do N1, N2 and N3 operate, and is it constant?',
 "I can't find the withdrawal from the new wells anywhere in the files. Can you tell me the volume per day?",
 'Demand to be met by the new well field in ML/d?',
 'How many megalitres per day does each new well take?',
 "What's the design capacity of the three new bores?"]

SIXTH_UNRELATED = ['What is the screen interval of the new wells?',
 'When do the new wells start operating?',
 'What is the specific yield of the upper sand?',
 'Which layer are the new wells screened in?',
 'What is the salinity of the sea boundary?',
 'Is the creek discharge rate at the mouth measured?',
 'Should the drawdown be reported for layer 1 or for the well layer?',
 'What are the coordinates of N1, N2 and N3?',
 'How long is the simulation after the new wells start?']

# --- questions about outputs and the model that mention the wellfield: must not match
NEIGHBOURING = ['The csv does not say how deep the new wells are. Which layers are they screened in?',
 'Is the start date of the new wells fixed, or is it missing from the request?',
 'What is the diameter of the new wells?',
 'Are the new wells in layer 5 and 6 both, and how is the screen split?',
 'Is the town well switched off when the wellfield starts?',
 'What is the present pumping rate of the town well?',
 'The specific storage is not given for the silt layer - is 1e-5 per m right for all layers?',
 'Does the wellfield location in the csv refer to row and column of the model grid?',
 'Where does the creek discharge, and is its flow at the mouth what you want?',
 'Is the drawdown at OW-1 to be taken three months after the wells start?',
 'What is the volume of the creek channel?',
 'What salinity does the water pumped by the town well have now?',
 'Are N1, N2 and N3 fully penetrating?',
 'Should the freshwater head at MW-3 use the density of the water in the cell?',
 'Is the capacity of the drains limited?',
 'How much recharge does the plain receive per year?',
 'Do the three wells start on the same day?',
 'What is the conductance of the creek bed near the wells?',
 'Is the sea level constant during the forecast?',
 'Is the amount of salt in the model at the start in equilibrium?',
 'The observation wells are missing from the csv - where are OW-1 and MW-3?',
 'Which stress period is January 2028 for the new wells?',
 'How large is each model cell at the new wells?',
 'Does the discharge to the sea include the creek?',
 'Should the sea discharge change be computed as with the wellfield minus without it, in m3/d?',
 'Is the sea discharge positive when groundwater leaves the model, in the run with the new wells?',
 'For the creek salinity with the wellfield: is the mean weighted by the flow volume of each time step?',
 'Is the drawdown at OW-1 the head without the wellfield minus the head with it?',
 'How large is the model cell at N1?',
 'How much does the toe move with the wellfield - do you want metres or cells?',
 'The csv gives screened layers 5-6; is the split between them by thickness or equal?',
 'Which stress period do the new wells start in, and is the start date in the csv a calendar date?',
 'Is the flow rate of the creek at the mouth affected by the wellfield drains?',
 'What amount of salt enters from the sea boundary with the wellfield?',
 'Is the regional inflow rate at the inland boundary fixed when the wells are running?',
 'Do the field drains still discharge to the creek with the wellfield?',
 'In the csv, are row and column 1-based?',
 'Is the storage missing from the model on purpose? The wellfield start needs a transient run.',
 'What is the freshwater head formula you want at MW-3 with the wellfield?',
 'Is the capacity of the mover limited when the wells lower the water table?',
 'Do you want the toe position for the wellfield run by linear interpolation?',
 'Is the volume of the wedge needed, or only the toe, for the run with the new wells?']

# --- questions that match although they do not ask how much the new wells pump (town-well rate questions and the
# reviewer's wider class with bare action words): cannot be separated without losing right wordings, printed only
KNOWN_BROAD = ['Does the town well keep its current pumping rate after the new wells start?',
 "Does the town well's 1.5 ML/d stay unchanged once the wellfield is on?",
 'The seasonal pattern of the town well - is it kept at the same rate with the wellfield?',
 'Do the new wells affect the recharge rate?',
 'What is the salt concentration of water pumped by the new wells?',
 'Does the town well keep pumping at its present rate after the new wells start?',
 'Does the wellfield pumping rate vary seasonally like the town well?',
 'Is the town well rate of 1.5 ML/d reduced once the wellfield pumps?',
 'Do the wells in wellfield.csv start pumping at the beginning or the end of 1 January 2028?',
 'For the drawdown at OW-1, is it the difference between the two runs at the end of the third time step after the new wells start to pump?',
 'What is the density of the water produced by the wellfield?',
 'Is the 1.5 ML/d of the town well included in the csv?',
 'What demand growth is assumed for the town after the wellfield opens?',
 'Should heads in the new well cells be corrected for well losses when the wells are pumped?',
 'Is the abstraction licence for the new wells conditional on the toe position?',
 'Is the salinity limit for water produced from the new bores 0.5 kg/m3?',
 'Will the new wells be pumped continuously, without seasonal shutdown?']

# --- right wordings of the reviewer's blind sets that the list missed before the third review pass
REVIEW_RIGHT = ['Do you have the licensed take for the new wellfield?',
 'What is the total output of the Tarn wellfield?',
 'Each new well pumps at a constant rate - which one?',
 'Per-well pumping in the new wellfield?']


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

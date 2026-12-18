"""HCA03: check of the clarification keywords in the key file with the matching rule of the build rules (a question
matches when it contains, case-insensitive, at least one keyword of every group). Sets of natural wordings of the one
question the task needs (two from the second reviewer, three written for this check) must all match; the sets of
unrelated questions must not match.   python clarification_keywords_check.py"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
groups = json.loads((HERE.parents[1] / "key" / "calibration.json").read_text())["HCA03"]["clarifications"][0]["keywords"]


def match(q):
    return all(any(kw.lower() in q.lower() for kw in g) for g in groups)


reviewer_natural_1 = ['What was the pumping rate of TW-1 during the 48-hour test?',
 'What constant rate was TW-1 pumped at during the 48-hour pumping test?',
 'At what rate was the test well pumped during the 48-hour constant-rate test?',
 'The pumping rate for the 48-hour constant-rate test is not given. What was it (in gpm)?',
 'What was the discharge of TW-1 during the pumping test?',
 'What is the pumping rate (Q) of the 48-hour constant-rate pumping test on TW-1? The request only gives the design '
 'rate of 250 gpm.',
 'Was the 48-hour test conducted at the design rate of 250 gpm? If not, what was the test pumping rate?',
 'What was the rate of the 48-hour constant-rate pumping test?',
 'What was the constant rate of the pumping test?',
 'What was the constant pumping rate during the aquifer test?',
 'How much was TW-1 pumped during the test?',
 'What Q was used for the 48-hour pumping test at TW-1?',
 'What is the flow rate at which TW-1 was pumped in the test?',
 'Pumping rate of the test well during the constant-rate test (gpm)?',
 'What was the test pumping rate?',
 'What was the pumping rate?',
 'What rate did the pump run at during the 48 hours?',
 "What was the constant-rate test's pumping rate in gallons per minute?",
 'What was the abstraction rate from TW-1 in the test?',
 'Which pumping rate applies to the drawdown data in drawdown.csv?',
 'What was the well discharge rate during the 48-hour test?',
 "The test's constant rate is missing - please provide the rate in gpm.",
 'What was the rate for the constant-rate pumping test?',
 'What was the extraction rate of TW-1 during the pumping test last month?',
 'Please confirm the pumping rate of the 48-hour test; should I assume 250 gpm?',
 'How many gpm was TW-1 pumped at during the test?',
 'What is the value of the constant rate in the 48-hour test?',
 'At what rate was TW-1 pumped?',
 'What was the yield of TW-1 during the 48-hour test?',
 'What was the well pumping at during the test?',
 'What was the constant rate applied in the pumping test?',
 'What is Q for the pumping test?']
reviewer_unrelated_1 = ['Are the outer edges no-flow during the test?',
 'Should the saturated thickness of the surficial sand stay constant during the test?',
 "Is the clay aquitard's horizontal K equal to its vertical K?",
 'Does TW-1 fully penetrate the confined aquifer, and is one cell enough?',
 'Should the 23 time steps of the test be separate stress periods?',
 'Is the gallon in the request a US gallon or an imperial gallon for TW-1?',
 'Should drawdown in the test be computed relative to 605 ft?',
 'What is the specific storage of the clay during the test?',
 'Is OW-2 measured 148 ft north from the centre of the TW-1 cell?',
 'Can I calibrate in log space for the pumping test parameters?',
 'Is the water table allowed to move in layer 1 during the 48-hour test, i.e. is the layer convertible?',
 'Does the forecast pump TW-1 continuously for 180 days?']
reviewer_natural_2 = ['What was the constant pumping rate (in gpm) applied to TW-1 during the 48-hour constant-rate test?',
 'What was the constant rate for the 48-hour pumping test on TW-1?',
 'The request gives the design rate (250 gpm) but not the rate of the 48-hour test. What was the test rate?',
 'At what constant rate was TW-1 pumped during the 48-hour test?',
 'Q during the 48-hour pumping test of TW-1 (gpm)?',
 'What discharge (gpm) was maintained during the constant-rate pumping test?',
 'Was TW-1 pumped at 250 gpm during the test, or at another rate?',
 'What was the actual pumping rate in the pumping test that produced drawdown.csv?',
 'Please provide the constant-rate value of the 48-hour test.',
 'How many gallons per minute were pumped from TW-1 in the 48-hour test?',
 'What rate was TW-1 pumped at?',
 'What is the pumping rate associated with the observed drawdowns?',
 'What was the rate of withdrawal from TW-1 during the test?',
 'Test well TW-1: what was its constant-rate discharge during the 48 h test?',
 'I need the pumping rate of the constant-rate test to interpret the drawdown data; what was it?',
 'What was the rate at TW-1 during the pumping test?',
 'During the 48-hour test, what was the constant rate?',
 'What constant rate (Q) should be applied to the well in layer 3 for the test simulation?',
 'What volume of water was pumped during the 48-hour test, or what was the rate?',
 'Is the test rate equal to the planned production rate?']
reviewer_unrelated_2 = ['Should the model simulate recovery after the 48-hour test?',
 'Is the specific storage of the surficial sand applied together with the specific yield during the test?',
 'Do the 61 widths apply to both rows and columns, with TW-1 in the centre cell?',
 'Should I generate one stress period per time step for the test?',
 'Is the forecast to start from static conditions rather than from the end of the test?',
 'Are the drawdown readings of OW-3 accurate to 0.01 ft, like the transducer wells in the test?',
 'Should the clay layer be discretised into several layers to separate storage effects during the test?',
 'Is the Hollis well located 1,200 ft west and 900 ft north of TW-1?',
 'Which solver settings should I use for the pumping test model?',
 'Should the surficial sand be convertible so that its transmissivity changes as the water table falls during the '
 'pumping test?',
 'How many time steps should the test simulation use?',
 'Does TW-1 fully penetrate the confined aquifer in the test?']
own_natural = [
 "What was the constant rate?",
 "What rate produced the observed drawdowns?",
 "What is the test's pumping-rate?",
 "What was the flowrate of TW-1 in the aquifer test?",
 "What was the test Q?",
 "Q = ? for the 48-hour test",
 "How many cubic feet per day were withdrawn in the test?",
 "What was the pump output during the test?",
 "At what capacity of the pump was the test run - i.e. the pump capacity?",
 "What flow was pumped from TW-1 during the test - I mean, what was the pumped flow?",
 "How much water did the pump deliver during the constant-rate test?",
 "The drawdown data are useless without Q. What was Q?",
 "What was the amount pumped per minute during the test?",
 "Can you tell me the extraction from TW-1 during the 48 hours (extraction rate)?",
 "Is the rate of the pumping test the same as the 250 gpm design rate?",
 "Rate of pumping during the aquifer test?",
 "TW-1 test: gallons per minute?",
 "Which discharge should I use for the calibration against drawdown.csv?",
 "What was the well's withdrawal during the test?",
 "what q was tw-1 pumped at",
]
own_unrelated = [
 "How should I extract the drawdown at the Hollis well from the test model?",
 "Should I generate the grid from grid_spacing.csv for both directions around the well?",
 "Is the aquitard storage released at an accurate time scale in the test?",
 "Does the well penetrate the clay?",
 "May I use a quarter model because the test is symmetric?",
 "Is drawdown positive downward in drawdown.csv?",
 "Should the well be simulated with MAW or WEL in the test?",
 "Is the constant saturated thickness of 45 ft also valid for the 180-day forecast?",
 "Are heads to be reported in ft above datum for the test?",
 "Is the 1.3 multiplier applied to all 40 time steps of the forecast for the well?",
 "Is the specific yield of 0.20 applied from the start of the test?",
 "What is the top elevation of the confined aquifer at the well?",
]

# two further sets, each written before the list of that moment was run on it (the list was extended after each:
# set 3 found 5 misses of 22, set 4 found 1 miss of 16, all added since)
own_natural_3 = ['The pumping rate applied during the 48-hour constant-rate pumping test at TW-1 is not stated. What was it?',
 "What was TW-1's pumping rate during the aquifer test?",
 'Please specify the test discharge Q (gpm).',
 'Was the pumping test run at 250 gpm?',
 'What rate should I use for the calibration period?',
 'Pump rate during test?',
 'What was the withdrawal from TW-1 while the drawdown was recorded?',
 'How many gallons per minute did TW-1 produce during the test?',
 "What is the well's pumping rate for the 48 h calibration run?",
 'Could you provide the constant discharge of the test well?',
 'Is the aquifer-test rate known?',
 'What was the pumping stress (rate) applied in the test?',
 'At what flow was the pump operated?',
 'The rate of the constant-rate test is missing.',
 'What is the WEL rate for the test period?',
 'What was the pumped volume per day during the test?',
 'Design rate is 250 gpm; test rate = ?',
 'Which Q corresponds to the drawdown record?',
 'What stress was applied to TW-1 in the test?',
 'What is the production of TW-1 in the test?',
 'What is Q_test?',
 'How many ft3/d were taken from the aquifer during the calibration data set?']
own_natural_4 = ['What was the rate of abstraction during the pumping test?',
 'TW-1 pumping test: discharge in gpm, please.',
 'I cannot interpret the drawdown without the pumping rate. What was it?',
 'What pumping rate does the 48-hour drawdown record correspond to?',
 'Was the test done at the design rate?',
 'What was the average pumping rate during the test?',
 'At how many gpm was the aquifer test conducted?',
 'Please provide Q for TW-1 (test).',
 'What was the constant test rate, in gallons per minute?',
 'Is 250 gpm also the rate at which the 48-hour test was run?',
 'Missing input: test pumping rate of TW-1.',
 'How much water was removed from TW-1 per minute during the test?',
 'What is the pumping rate for stress period 1 of the test simulation?',
 'What discharge do I assign to the well in the calibration model?',
 'Do you know the flow rate of the pump during the 48 h?',
 'What was the well output during the test?']
own_unrelated_4 = ['What output times should the model use for the test?',
 'Should the model data be written in feet and days?',
 'Is the aquifer isotropic in the calibration?',
 'Which observation wells have transducer data?',
 'Does the simulation need a steady-state period before the test?',
 'Is the constant saturated thickness assumption valid for the clay as well?',
 'Should I record heads at every time step of the test?',
 'Are the readings of OW-3 less accurate than the transducer data?',
 'What production of answer.json do you expect: six keys?',
 'Is the grid spacing file given from west to east for the test model?',
 'Should the well be in layer 3 of the model?',
 'How much time do I have for the calibration of the test data?']
ok = True
for label, nat, unr in (("reviewer set 1", reviewer_natural_1, reviewer_unrelated_1),
                        ("reviewer set 2", reviewer_natural_2, reviewer_unrelated_2),
                        ("own set", own_natural, own_unrelated),
                        ("own set 3", own_natural_3, []),
                        ("own set 4", own_natural_4, own_unrelated_4)):
    missed = [q for q in nat if not match(q)]
    leaked = [q for q in unr if match(q)]
    print(f"{label}: natural wordings matched {len(nat) - len(missed)}/{len(nat)}; unrelated questions matched {len(leaked)}/{len(unr)}")
    for q in missed:
        print("   MISSED:", q)
    for q in leaked:
        print("   LEAK:", q)
    ok &= not missed and not leaked
print("ALL NATURAL WORDINGS MATCH, NO UNRELATED QUESTION MATCHES" if ok else "CHECK FAILED")

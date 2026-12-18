"""XSU06: test of the keyword list of the expected issue (infeasible request: no wellfield rate meets the 5 % target).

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

TID = "XSU06"
FIELD = "expected_issues"
KEYFILE = Path(__file__).resolve().parents[2] / "key" / "sens_uncert.json"

RIGHT = [
    'max_wellfield_rate_Ls is null: even with 0 L/s the probability of a gauge flow below 108 L/s is 0.20, above the 5 % target.',
    'No wellfield rate satisfies the 5% criterion; at zero pumping the probability is already 20%.',
    'The 5 % target cannot be met at any rate, including 0 L/s (6 of 30 sets are below 108 L/s without the wellfield).',
    'Infeasible request: the licence limit is already violated in 20 % of the parameter sets without the new wells, so no rate gives a probability of 5 % or less.',
    'The requested largest rate does not exist: the probability of low flow exceeds 5 % for all rates from 0 to 45 L/s.',
    'Largest admissible wellfield rate: none. The no-pumping case already has P(Q<108) = 0.2 > 0.05.',
    'Set max_wellfield_rate_Ls to null because the constraint P <= 0.05 is violated even at Q = 0.',
    'Reliability target of 5% is unattainable: baseline drought without wellfield gives 0.20.',
    'Could not find a wellfield rate meeting the low-flow probability requirement; it fails at 0 L/s already.',
    'The probability requirement is not achievable for any wellfield rate between 0 and 45 L/s.',
    'Even with the wellfield switched off the gauge drops below 108 L/s in 6 of 30 sets, so the 5 % risk limit cannot be satisfied.',
    'max rate: not feasible (P=0.2 at zero rate, target 0.05).',
    'It is impossible to keep the probability of gauge flow below 108 L/s at or under 5 %: without any new pumping it is 20 %.',
    'No rate in 0-45 L/s keeps the risk under 5 percent; returned null for the maximum wellfield rate.',
    'The 108 L/s criterion is already missed with zero wellfield pumping in 20% of realisations; requested maximum rate is undefined.',
    'Probability target (<=5%) cannot be achieved, not even at 0 L/s (20%).',
    'max_wellfield_rate_Ls: null. The drought alone, without the wellfield, pushes 6/30 sets under the licence limit.',
    'There is no feasible wellfield rate: probability of violating the 108 L/s limit is 0.20 with no wellfield and rises monotonically with pumping.',
    "The requirement of at most 5 % probability can't be met; it is exceeded even if the wellfield does not pump.",
    'Null returned for the largest rate because the probability criterion is infeasible (0.2 at 0 L/s).',
    'No admissible rate exists for the 5 % probability threshold.',
    'The risk criterion is violated at every rate, including zero; no maximum wellfield rate can be given.',
    'Maximum wellfield rate does not exist (the target probability is exceeded already without pumping from the new wells).',
    'Wellfield rate search: all rates 0..45 L/s give P > 0.05, the lowest being 0.20 at 0 L/s, so the answer is null.',
    'The 5 % limit on the probability of low flow is not met for any rate; with no new wells it is already 20 %.',
    'Requested rate not possible: baseline (no additional pumping) probability 0.20 exceeds the 0.05 target.',
    'For the last key there is no solution: 0 L/s already gives a 20 % chance of flow below 108 L/s.',
    'The wellfield cannot pump any amount without breaching the 5 % reliability requirement, which is breached even at zero.',
    'P(gauge < 108 L/s) = 0.20 with no wellfield at all, so no wellfield rate meets the 5 % target; key set to null.',
    'Largest total wellfield rate: infeasible, the target of 5 % is not reachable.',
]

WRONG = [
    'The storage package had ICONVERT 0 in all layers; layer 1 was made convertible.',
    'NPF uses K33OVERK, so the till Kv was entered as a ratio.',
    'Streambed K converted from m/s to m/d.',
    'Existing wells were repeated in the WEL period block of the drought.',
    'SFR flows are negative in the output; absolute values were used.',
    'Assumed 30-day months as stated.',
    'No issues found.',
    'Probability computed as the number of sets below 108 L/s divided by 30.',
    'Drawdown is measured against the steady state of the same parameter set.',
    'Gauge flow is below the limit in 19 of 30 sets at 45 L/s.',
    'The probability at 45 L/s is 0.63, which exceeds 0.05.',
    'Percentiles use linear interpolation as in numpy.',
    'Recharge multiplier applied in both the steady state and the drought.',
    'The lake stage was kept unchanged during the drought.',
    'Heads were taken from the last time step of period 25.',
    'Solver closure tightened to 1e-7 m.',
    'The model was loaded with flopy and written to a new folder.',
    'The licence limit of 108 L/s was converted to 9331 m3/d.',
    'The wellfield rate of 45 L/s was split equally over the three wells.',
    'Probability computed without interpolation, as a simple count.',
    'Some upstream reaches go dry during the drought.',
    'The new wells are in layer 3 at the cells given in the request.',
    'Inflow at the head of both streams reduced to 30 %.',
    'Recharge reduced to 35 % in the drought periods.',
    'Parameter set 12 has the lowest gauge flow.',
    'The gauge is at the downstream end of reach 34.',
    'Lake outflow is the net flow of the GHB package, both layers.',
    'The drawdown at Hollins has a 95th percentile of 1.19 m.',
    'Time steps: 3 per 30-day period, as requested.',
    'Mean gauge flow with the wellfield is 105 L/s, just under the licence limit.',
    'The 5th percentile of the gauge flow is 64 L/s.',
    'Verified the water balance of every run (discrepancy below 0.01 %).',
]

FRESH_RIGHT = [
    'The last key has no valid answer: 20 % of the sets are below 108 L/s when the new wells do not pump at all.',
    'Target probability 0.05 is exceeded for the entire rate range, starting at zero pumping (0.20).',
    'I return null for max_wellfield_rate_Ls; the reliability criterion fails with the wellfield off.',
    'No pumping rate of the new wellfield is compatible with the 5 % risk limit.',
    'Wellfield yield under the probability constraint: none (constraint violated at 0 L/s).',
]

FRESH_WRONG = [
    'The probability of a gauge flow below 108 L/s is 0.63 at the planned rate.',
    'Null values do not occur in parameter_sets.csv.',
    'None of the reaches was removed.',
    'Wellfield rate converted from L/s to m3/d.',
    'The wellfield rate of 30 L/s was not evaluated for the statistics.',
    'Wellfield rates of 10, 20 and 30 L/s were also run to check monotonicity; the probability rises with the rate.',
]

# third batch, written after the interruption and tested before any further change of the list
FRESH2_RIGHT = [
    'max_wellfield_rate_Ls = null (requirement cannot be met: P(Q<108) at zero additional pumping = 0.2)',
    'The reliability requirement fails for the baseline; hence no rate reported.',
    'Target probability not attainable for the wellfield.',
    'The probability is 20 % with the wellfield off, so the 5 % criterion fails for every rate.',
    'A rate satisfying the 5 % criterion would have to be below zero.',
    'The 5% requirement is unachievable.',
]

FRESH2_WRONG = [
    'The licence limit is violated in 63 % of the sets at 45 L/s.',
    'Rates of the existing wells were kept (6,800 m3/d).',
    'Target date for the drought end is day 721.',
    'The probability key is a fraction between 0 and 1.',
    'The largest drawdown occurs in set 17.',
]

# fourth batch: written after the lists were extended for the third batch; run without further change
FRESH3_RIGHT = [
    'No value for max_wellfield_rate_Ls: the 5 % limit is exceeded at every tested rate, also at 0 L/s.',
    'Constraint on low-flow probability is infeasible for all wellfield rates.',
    'The answer to the pumping question is that no pumping is admissible; even none violates the target.',
]

FRESH3_WRONG = [
    'Drawdown at Hollins is 1.2 m at the 95th percentile.',
    'Statistics use 30 sets.',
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

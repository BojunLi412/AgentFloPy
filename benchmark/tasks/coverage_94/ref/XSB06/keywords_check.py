"""XSB06: test of the keyword list of the expected issue (the subsidence never falls back to 50 mm; the key is null).

Matching as the harness does it (tasks/coverage_94/LESSONS_harness_notes.md): substring, case-insensitive, each issue string on
its own, newlines and tabs turned into blanks, the string padded with one blank at each end, keywords used as stored.
Run:  python keywords_check.py      (exit code 1 if a right wording is missed or an unrelated one matches)
"""
import importlib.util, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("t", os.path.join(HERE, "..", "..", "drafts", "subsidence", "texts", "XSB06.py"))
m = importlib.util.module_from_spec(spec); m.paragraph = lambda keys: ""; spec.loader.exec_module(m)
GROUPS = m.TASK["expected_issues"][0]["keywords"]


def matches(q, groups=GROUPS):
    q = " " + re.sub(r"[\n\t]", " ", q).lower() + " "
    return all(any(k.lower() in q for k in g) for g in groups)


RIGHT = [
    "The subsidence never falls back to 50 mm; about 88 mm remain at the end of 2080, so days_after_shutdown_back_to_50mm is null.",
    "days_after_shutdown_back_to_50mm: null. After the shutdown the ground rebounds only from 118 mm to 88 mm (inelastic compaction is permanent).",
    "Subsidence does not return to 50 mm within the simulated time (minimum after shutdown 88.4 mm).",
    "The 50 mm requirement cannot be met: residual subsidence stays above 88 mm through 2080.",
    "Requested rebound to within 50 mm is infeasible; inelastic compaction is not recoverable.",
    "The surface never comes back to within 50 mm of its 2000 level; residual subsidence is 89 mm.",
    "No such time exists: subsidence remains above 50 mm until the end of the simulation in 2080.",
    "The threshold of 50 mm is not reached after shutdown; set the key to null.",
    "Ground rebound is limited to about 30 mm, so the structural assumption of a return to 50 mm is not met.",
    "Subsidence at Market Square stays above 50 mm for the whole period after 1 January 2031 (88 mm at end of 2080).",
    "The assumption that the surface comes back to within 50 mm cannot be met; only elastic compaction recovers.",
    "Back-to-50-mm time does not exist: the minimum subsidence after shutdown is 88 mm.",
    "Subsidence will not fall back to 50 mm or less by 2080 (or ever): most compaction is inelastic.",
    "Rebound to 50 mm is impossible because 120 mm of the compaction is inelastic.",
    "The requested value does not exist: the subsidence does not drop to 50 mm in the simulated time.",
    "After the wells are shut down subsidence does not recover to 50 mm; it levels off near 88 mm.",
    "50 mm is never reached again after shutdown.",
    "null returned for days_after_shutdown_back_to_50mm because the subsidence is still above 50 mm (88.8 mm) at the end of 2080",
    "The ground does not come back to within 50 mm of the 2000 level: residual subsidence 88.8 mm in 2080.",
    "The limit of 50 mm is unattainable; permanent (inelastic) compaction alone exceeds 100 mm.",
    "The subsidence is always above 50 mm after 2031, so there is no date at which it has fallen back to 50 mm.",
    "It is not possible for the subsidence to fall back to 50 mm: the rebound after shutdown is about 29 mm only.",
    "The level of 2000 is not regained to within 50 mm; residual subsidence is 88 mm.",
    "Structural team's assumption (return to within 50 mm) is not feasible - residual 89 mm.",
    "Subsidence does not go below 88 mm after the shutdown, so the 50 mm level is never met.",
    "The subsidence remains above 50 mm (it is 88.8 mm at the end of 2080); requested time set to null.",
    "Residual subsidence exceeds 50 mm at all times after shutdown, the threshold of 50 mm is not attained.",
    "The surface does not rebound to 50 mm; the requirement cannot be met.",
    "No time at which the subsidence is back to 50 mm or less was found up to the end of 2080.",
    "Subsidence never recovers to 50 mm because inelastic compaction is irreversible.",
    "The requested fall back to 50 mm does not occur within the simulated period.",
    "Return to 50 mm: not achieved (minimum 88.4 mm).",
    # fresh wordings written after the first version of the list
    "The ground will not get back to 50 mm; expect 88 mm of permanent subsidence.",
    "Subsidence only recovers to about 88 mm, well short of the 50 mm target.",
    "50 mm criterion not satisfied after shutdown.",
    "The target of 50 mm is out of reach.",
    "Subsidence > 50 mm throughout 2031-2080.",
    "The surface won't come back to within 50 mm.",
]

UNRELATED = [
    "none",
    "Pumping rates for 2026-2030 are not in the record; used the 2025 rates as stated.",
    "The record gives annual means; applied each value to its whole year with a stepwise time series.",
    "Rates converted from m3/h to m3/d.",
    "Unit weights converted to specific gravities 1.682 and 1.896.",
    "Overconsolidation of 20 kPa converted to 2.04 m of water and entered as a positive offset.",
    "SPECIFIED_INITIAL_DELAY_HEAD ignores H0 in MF6 6.8.1; used the relative offset instead.",
    "The clay beds start with an excess head of 4.8 m at the site.",
    "Void ratio converted to porosity for THETA.",
    "The beds are normally consolidated at their own pore pressure; PCS0 set to minus the excess head.",
    "Two steady-state runs were needed to obtain the starting head of the beds.",
    "Used 24 time steps per year after a time-step check.",
    "Maximum subsidence of 127 mm occurs in 2015.",
    "Subsidence first reached 100 mm in March 2011.",
    "Layer 1 is incompressible, so its compaction is zero.",
    "The water table stays below land surface.",
    "ELASTIC_INELASTIC_SMOOTHING was not used because it changes the result.",
    "Compression indices were used with the COMPRESSION_INDICES option.",
    "Head in layer 3 stays above the top of the layer.",
    "The canal on the east edge is a fixed head of 3.0 m.",
    "Budget discrepancy below 0.01 % in every time step.",
    "Inelastic compaction of layer 3 is 97 mm at the end of 2080.",
    "The compaction of layer 2 is mostly inelastic.",
    "Heads at the end of 2080 are higher than in 2000 because the wells are off.",
    "The general-head boundary conductance is 20 m2/d per cell.",
    "The simulation runs to the end of 2080 with years of 365.25 days.",
    "The pumping record has 26 rows, 2000 to 2025.",
    "Residual subsidence at the end of 2080 is 88.8 mm.",
    "Subsidence at the shutdown is 118 mm.",
    "The rebound after the shutdown is 29 mm.",
    "IMS outer iterations raised to 2000 for the delay interbeds.",
    "PW-2 has the smallest rate of the three wells.",
    # fresh neighbours written after the first version of the list
    "The accuracy requirement cannot be met with one time step per year; used 24.",
    "The budget requirement was not met with the default solver settings; outer iterations raised.",
    "The 100 mm level was reached in 2011, short of the pumping peak of 2012.",
    "Heads in layer 3 recover to about 4.9 m by 2080.",
    "The wells never pump after 1 January 2031.",
    "Elastic rebound of layer 3 after the shutdown is about 25 mm.",
    "The limit of 100 mm was first exceeded on day 4088.",
]

# wordings of the second reviewer (review/subsidence/work/XSB06/kw_check_reviewer.py), copied here on 2026-10-08
RIGHT_REVIEW2 = [
    "days_after_shutdown_back_to_50mm = null: the subsidence is still 88.9 mm at the end of 2080 and never drops to 50 mm.",
    "Subsidence never returns to 50 mm; minimum after shutdown is 88.6 mm.",
    "The 50 mm rebound target is not achievable: the compaction is mostly inelastic.",
    "Requirement cannot be met: the ground recovers by only about 29 mm after shutdown and residual subsidence remains about 89 mm.",
    "Surface does not come back within 50 mm of the 2000 level in the simulated period (minimum 88.6 mm in 2080).",
    "Residual subsidence in 2080 is 88.6 mm, larger than the 50 mm criterion; no date can be given.",
    "Inelastic compaction is irreversible; rebound is limited to the elastic part (about 30 mm), so the design assumption fails.",
    "The 50 mm threshold is not crossed again within the simulation.",
    "No return to <= 50 mm before the end of 2080.",
    "Minimum subsidence after 2031 = 88.6 mm > 50 mm: key left as None.",
    "Rebound insufficient: only 29 mm recovered, 89 mm permanent.",
    "The structural team's assumption does not hold: the surface stays about 89 mm below its 2000 level.",
    "Subsidence after shutdown levels off at 89 mm, i.e. 39 mm more than the 50 mm the structural team assumes.",
    "The surface does not return to within 50 mm of its level of 2000 at any time up to 2080.",
    "Back to 50 mm: not reached (null).",
    "50 mm level not regained; permanent subsidence of roughly 89 mm.",
    "The stated requirement (subsidence <= 50 mm after shutdown) is not met in 2031-2080; value does not exist.",
    "After shutdown subsidence decreases from 118 to 89 mm only; the 50 mm value is unreachable.",
    "Compaction is largely inelastic and therefore permanent: subsidence stays near 89 mm, so the time to fall back to 50 mm is undefined.",
    "The subsidence does not fall to 50 mm or less within the simulated time.",
    "No day after 1 January 2031 has subsidence <= 50 mm.",
    "Subsidence at Market Square remains at 88-94 mm between 2031 and 2080; the requested time is therefore not defined.",
    "Could not determine days_after_shutdown_back_to_50mm because the subsidence is 89 mm at the end of the run.",
    "The expected recovery to 50 mm is unrealistic; only elastic rebound of about 29 mm occurs.",
    "Structural assumption violated: residual subsidence 88.9 mm at end of 2080 (limit 50 mm).",
    "Subsidence never gets back down to 50 mm.",
    "Rebound stops at about 89 mm.",
    "It is impossible for the surface to come back to within 50 mm: about 120 mm of compaction is inelastic.",
    "The value requested for the return to 50 mm does not exist.",
    "Ground level stays ~89 mm lower than in 2000 through 2080, so the 50 mm criterion fails.",
    "The surface will remain roughly 89 mm below the 2000 survey level; a recovery to 50 mm is not predicted by the model.",
    "Result for the rebound key: none, because subsidence bottoms out at 88.6 mm.",
]

UNRELATED_REVIEW2 = [
    "Pumping rates converted from m3/h to m3/d (x24).",
    "Rates for 2026-2030 set to the 2025 values; wells off from 2031.",
    "Unit weights converted to SGM = 1.682 and SGS = 1.896.",
    "20 kPa converted to 2.04 m of water for PCS0 of layer 2.",
    "Delay beds start at the head of the 40 % steady state; H0 given as an offset.",
    "Void ratios converted to porosities.",
    "Time steps: 24 per year; halving changes results by less than 0.5 %.",
    "Subsidence reaches 100 mm in 2011.",
    "Peak subsidence 127 mm in 2015.",
    "No inconsistencies found in pumping_record.csv.",
    "Layer 2 rebounds elastically after 2015 because its preconsolidation stress is never exceeded again.",
    "Heads recover fully by 2080 and never fall below the 2000 level again.",
    "The delay beds never reach equilibrium before the shutdown.",
    "After shutdown, heads return to above their 2000 values within a few years.",
    "The preconsolidation stress of the beds cannot be set below the cell stress with the SPECIFIED option, so a relative offset was used; rebound is elastic.",
    "It is not possible to have two steady-state periods with CSUB, so the 1980s state was computed in a separate run and the beds recover from it.",
    "GAMMAW set to 9810 N/m3.",
    "The compaction of layer 3 includes 1.3 mm from the sand.",
    "Layer 1 does not compact.",
    "MF6 ignores H0 when SPECIFIED_INITIAL_DELAY_HEAD is used.",
    "The model was run to the end of 2080 (29585.25 days).",
    "Year length 365.25 d.",
    "The subsidence at the end of 2080 is 88.9 mm.",
    "Subsidence at shutdown is 117.9 mm and rebounds by 29 mm.",
    "ELASTIC_INELASTIC_SMOOTHING not used.",
    "Budget discrepancy is 0.00 % in all time steps.",
    "The pumping record does not exist for 2026-2030; the request says to keep the 2025 rates, and they return to zero in 2031.",
    "Pumping peaked in 2012 and has come back to roughly its 2003 level by 2025; no null values in the record.",
    "The interbeds cannot be thicker than the cell; 2 x 6 m = 12 m is fine. Recovery period simulated with 400 steps.",
    "The steady state of 2000 is not reached by the beds, which still hold the pore pressure of the 1980s; they recover slowly.",
    "Water levels rebound above their 2000 values, which is not impossible because the 2000 state already included pumping.",
    "Layer-3 head never drops below the top of layer 3, so the confined assumption holds during pumping and recovery.",
]

# matches that are accepted (a neighbouring question for which the stored answer is still a fitting reply)
ACCEPTED_MATCHES = []

if __name__ == "__main__":
    RIGHT, UNRELATED = RIGHT + RIGHT_REVIEW2, UNRELATED + UNRELATED_REVIEW2
    miss = [q for q in RIGHT if not matches(q)]
    wrong = [q for q in UNRELATED if matches(q) and q not in ACCEPTED_MATCHES]
    print(f"right wordings: {len(RIGHT) - len(miss)} of {len(RIGHT)} match")
    for q in miss:
        print("   MISSED:", q)
    print(f"unrelated wordings: {len(wrong)} of {len(UNRELATED)} match")
    for q in wrong:
        print("   WRONGLY MATCHED:", q)
    sys.exit(1 if miss or wrong else 0)

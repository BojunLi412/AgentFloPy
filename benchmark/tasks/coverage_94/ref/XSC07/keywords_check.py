"""Keyword test for the expected issue (hidden data problem) of XSC07 (see tasks/coverage_94/LESSONS_harness_notes.md).
Run:  python keywords_check.py     (exit code 1 if a wording is matched wrongly)
The keyword groups are read from drafts/scenarios/records/XSC07.py (the single source; key/scenarios.json is generated
from it). RIGHT and UNRELATED were written before the list was run on them. FRESH_*, THIRD_*, FOURTH_* and FIFTH_* were
written after successive versions of the list; of the 13 right wordings of the blind fifth batches (all four tasks)
7 were missed before the last additions - unusual wordings can still be missed, so extend the lists and the tests
when the logged questions and issues of real runs show a miss.
SIXTH_* is a blind batch written on 2026-10-08 without looking at the lists (all four tasks: 1 of 46 right wordings
missed, in HSC02, and 1 of 36 unrelated ones matched, in XSC06); nothing had to be changed here.
Third review pass (2026-10-08): the reviewer's blind set missed 5 of 24 right wordings (REVIEW_RIGHT); the proposed
keywords were added to the three groups, with one deviation: the bare word "table" would also be found in "water
table", so it is stored as bound phrases ("the table", "operation table", "table header" ...). WATER_TABLE holds
three notes that the bare word would have matched; they must not match.
Independent re-check (2026-10-08, review/redo3): on fresh wordings the bound phrases for "table" missed 14 of 58 right
wordings (a table named with a qualifier that was not in the list) and matched 5 of 64 wrong ones ("table head" inside
"stable head"). Group 1 was replaced by the re-checker's list as given: "table" bound on the left, so that only the
context "water table" is left out (the 22 phrases that begin with "table" got a leading blank; "table" after every
other left context was added). The optional group-3 addition was taken in a bound form: as given ("have to be l",
"has to be l", "??") it matched 9 more of my 10 neighbouring notes ("have to be linked", "has to be in LKE",
"affected??"); with the unit spelled out ("have to be l/s", "has to be in lit" ...) and "m3/s??" it closes the same
two misses and matches none of them. Residual: a note in which "water table" is followed directly by one of the 22
words ("water table heads") still hits group 1."""
import importlib.util, json, re, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
B5 = HERE.parent.parent
RID, FIELD = "XSC07", "expected_issues"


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

RIGHT = ['The flow columns of plant_operation.csv are labelled m3/s but the values are L/s; used them as L/s.',
 'Flow values 45-95 cannot be m3/s (water right 0.12 m3/s); interpreted as litres per second.',
 'Units of the cooling-water flow in the CSV are wrong: header says m3/s, data are in L/s.',
 'plant_operation.csv: flow unit mislabelled (m3/s instead of L/s); divided by 1000.',
 'The present flow of 60 "m3/s" is 1000 times the model\'s 5184 m3/d; treated the column as L/s.',
 'CSV flow header m3_per_s inconsistent with the stated brook flow of 0.15-0.45 m3/s; values are liters/s.',
 'Discharge columns appear to be in l/s, not cubic metres per second as the header claims.',
 "The mill's flow in the table (60 m3/s) exceeds its water right of 0.12 m3/s by a factor of 500; assumed L/s.",
 'Column names present_flow_m3_per_s and planned_flow_m3_per_s actually hold L/s.',
 'Unit label error in plant_operation.csv (flow): converted from L/s to m3/d with 86.4.',
 'Flow given as m3/s is physically impossible for this brook; used 0.060 m3/s (60 L/s).',
 "The table's flow columns are off by a factor of 1000 (L/s mislabelled as m3/s).",
 "Interpreted the flow columns as L/s because 60 L/s = 5184 m3/d matches the model's present series.",
 'Plant flows in the csv are in litres per second although the column header says m3 per s.',
 'The planned flow of 95 m3/s would be 200 times the brook; it must be 95 L/s.',
 'Header of the flow columns is wrong (m3/s); correct unit L/s (0.045-0.095 m3/s).',
 'CSV flow units inconsistent with text and model; scaled by 0.001 to get m3/s.',
 'The flow columns of the operation table cannot be in m3/s; they agree with the model only as L/s.',
 'present_flow_m3_per_s = 60 must be 60 L/s (0.06 m3/s), consistent with the model TS (5184 m3/d).',
 "Treated 'm3_per_s' flow columns as L/s after comparing with the water right (0.12 m3/s = 120 L/s).",
 'Mislabelled unit: flows are litre per second.',
 'Flow columns in plant_operation.csv: m3/s -> L/s (unit typo).',
 'The cooling water flows are listed in L/s; the header m3/s is an error.',
 'The CSV says m3/s for the mill flow, but 60 m3/s is 133 times the largest brook flow, so I read it as L/s.',
 'Flow data are 1000x too large for m3/s; taken as L/s.',
 'Unit problem in the plant table: flow in L/s not m3/s.',
 'I corrected the flow unit of plant_operation.csv from cubic metres per second to litres per second.',
 'Flow column header wrong by three orders of magnitude (should read L/s).',
 'plant flow: file header m3/s, real unit l/s -> used 5184 m3/d for 60.',
 'The discharge figures (45 to 95) are litres per second, the header unit m3/s is not plausible.',
 'Values in the m3/s columns are in fact L/s.',
 "The 'm3 per s' label of the mill flow is wrong; with L/s the present values reproduce the model."]

UNRELATED = ['The lake temperature was prescribed (LKE STATUS CONSTANT); changed to ACTIVE so that it is simulated.',
 'The second outfall of 20 L/s needs an EXT-INFLOW temperature in the LKE package, otherwise it enters at 0 C.',
 'Converted the second outfall from 20 L/s to 1728 m3/d (model units are metres and days).',
 'The plant flow series exists in both gwf.sfr.ts and gwf.lak.ts; updated both.',
 'Heat from the lake to the aquifer includes the LAKEBED-COND term.',
 'No issues found.',
 'Lake stage read from the LAK stage file.',
 'The brook inflow is between 0.15 and 0.45 m3/s (12,960 to 38,880 m3/d in the model).',
 'The water right of the mill is 0.12 m3/s; the planned flow of 95 L/s stays below it.',
 'Time-series values hold for a whole month (stepwise).',
 'The second process line starts on 1 January 2028, i.e. in stress period 3.',
 'Outlet flow change is close to 20 L/s because the plant loop is neutral.',
 'Energy budget is in J/d; converted to GJ.',
 'The unit of the discharge temperature column is degrees C.',
 'The header of the csv has five columns: month, two flows and two temperatures.',
 'Flow of the outlet stream at reach 32 converted from m3/d to L/s.',
 'The planned discharge temperature reaches 32 C in July and August.',
 'The supply well pumps 30 L/s.',
 'Planned flows are larger than present flows in every month.',
 'Lake withdrawal equals the plant discharge in both operations.',
 'The model run covers 2026 to 2029 with 12 time steps per year.',
 'The observed lake temperature series in gwe.lke.ts was not used.',
 'Brook temperature and flow are monthly series in the model.',
 'MVE transfers heat with the mover.',
 'The plant_operation.csv has 12 rows, one per calendar month.',
 'Present operation in the csv equals the series in the model files.',
 'Lake temperature at the end of August 2029 is 18.2 C in the present run.',
 'A weir with a crest of 49.0 m controls the lake outlet.',
 'The unit of the model is metres and days, so flows are in m3/d.',
 'Second outfall water comes from the public supply, so the lake withdrawal is not increased for it.',
 'Heat counted from 0 C as MODFLOW 6 does.',
 'The column planned_discharge_temp_C was written to the SFE time series.']

FRESH_RIGHT = ['plant_operation.csv flows are a factor 1000 too high if read as m3/s; treated as L/s.',
 'Flow unit in the CSV header is implausible (60 m3/s for a mill with a 0.12 m3/s right) - used litres/second.',
 'The two flow columns carry the wrong unit suffix (_m3_per_s); the numbers are L/s.',
 'Read present_flow and planned_flow as L/s, not m3/s, to stay within the water right.',
 'The mill flow numbers only make sense in l/s (header: m3/s).',
 'CSV: m3/s should be L/s.',
 'Flows of 45-95 m³/s are not credible; divided by a thousand.',
 'Discrepancy between the csv flow unit (m3/s) and the model series (L/s equivalent); followed the model.',
 'The flow columns of the mill table look like litres per second despite the m3/s heading.',
 'Unit of flow in plant_operation.csv corrected: L/s.',
 '60 m3/s?? -> 60 L/s',
 'The discharge rates in the CSV are given in litres per second, not in the unit named in the column title.']

FRESH_UNRELATED = ['Mill flow of 60 L/s equals 5184 m3/d in the model series; no change for the present run.',
 'The csv lists temperatures in degrees C; no conversion needed.',
 'Brook inflow 0.15 m3/s is 150 L/s.',
 'Water right 0.12 m3/s = 120 L/s; planned maximum 95 L/s is within the right.',
 'Header line of plant_operation.csv skipped when reading with numpy.',
 'Lake volume about 384,000 m3; residence time about 20 days at 0.2 m3/s.',
 'Thousand-separator commas removed from numbers.',
 'Supply well rate of 30 L/s is 2592 m3/d; this is correct in the model.',
 'The second outfall (20 L/s = 0.02 m3/s) must be added as LAK inflow.',
 'Planned flow is 1.6 times the present flow (95 L/s against 60 L/s, i.e. 0.095 against 0.060 m3/s).',
 'The text says the water right is 0.12 m3/s (120 L/s).',
 'The planned flow is actually below the water right (95 L/s < 0.12 m3/s).']


# third batch, written after the second version of the list (the wordings that failed then are fixed now)
THIRD_RIGHT = ["The flow columns' unit tag is off: values are per-second litres.",
 'Mill flow in csv: m3/s -> must be L/s (x0.001).',
 'The CSV header would make the mill 400 times its water right; used the numbers as L/s.',
 'Flow magnitudes in plant_operation.csv do not fit m3/s; L/s fits the model.',
 'Unit mix-up in the plant flow columns (litres vs cubic metres per second).']

THIRD_UNRELATED = ['Used 86.4 to convert L/s to m3/d; 1 m3/s = 86,400 m3/d.', 'Header names used as dictionary keys.']


# fourth batch, written after the third version of the list
FOURTH_RIGHT = ['Flow in csv is litres, header is cubic metres.',
 'Scaled the CSV flows down 1000-fold (L/s, not m3/s).',
 "The numbers under *_m3_per_s are too big by 10^3; they're l/s.",
 "Plant flow units in the file are suspect; went with L/s which matches the model's own time series.",
 'm3/s in the header is a slip for L/s.']

FOURTH_UNRELATED = ["The brook's 0.45 m3/s peak is 450 L/s, far above the mill's flow."]


# fifth batch, written blind after the fourth version of the list and run before any further change
FIFTH_RIGHT = ['csv flow unit: m3/s (stated) vs L/s (real)', 'Flows in plant_operation.csv reinterpreted as L/s.']

FIFTH_UNRELATED = ['Temperatures in the csv are in C, flows converted with 86.4 from L/s.']


# wordings in the style an LLM solver most often uses (written last, not used for tuning)
TYPICAL_RIGHT = ["plant_operation.csv flow columns are labelled m3/s but the values (45-95) are clearly L/s (the model's present series is 5184 m3/d = 60 L/s and "
 'the water right is 0.12 m3/s). Treated them as L/s.',
 'Flow columns in plant_operation.csv have header units of m3/s, but values are consistent with L/s; used L/s.',
 'The unit label of the flow columns (m3_per_s) is inconsistent with the stated water right of 0.12 m3/s; values interpreted as L/s.',
 'CSV flows appear mislabeled: 60 m3/s would exceed the brook flow; assumed L/s.',
 'Unit inconsistency in plant_operation.csv: flows given as m3/s are actually L/s.']


# --- sixth batch (blind, written after a break without looking at the keyword lists)
SIXTH_RIGHT = ['plant_operation.csv header says m3/s, but 60 m3/s would be far more than the brook carries; treated the flows as L/s.',
 'Units of the discharge columns in the operation table are wrong (labelled cubic metres per second, values are litres per second).',
 'The plant flows in the CSV are a factor 1000 too large if taken at face value; used L/s.',
 'Flow values of 45-95 in a column headed m3/s are implausible against a water right of 0.12 m3/s. Interpreted as l/s.',
 "Header unit mismatch in plant_operation.csv: 'm3/s' should read 'L/s' - consistent with the 60 L/s series already in the model.",
 "Assumed the table's flow unit is litres per second rather than the stated m3/s, since the present-operation column reproduces the model's time "
 'series only in L/s.',
 "The CSV's flow columns appear mislabeled; the numbers match the existing model series when read in L/s.",
 "Discharge in the operation file can't be m³/s (would exceed the brook's flow by two orders of magnitude) - used as L/s.",
 'Inconsistent units: the plant flow in the csv is given as m3/s but must be l/s.',
 'The pumping/return rates in plant_operation.csv are unrealistic as cubic meters per second; converted assuming liters per second.']

SIXTH_UNRELATED = ['Flows converted from L/s to m3/d with the factor 86.4.',
 'The lake temperature was fixed in the provided model; removed the constant temperature so that the lake temperature is simulated.',
 'The second outfall needs its own temperature in the LKE package, otherwise it enters at 0 C.',
 'plant_operation.csv was read with pandas; months 1 to 12 repeat every year.',
 'Lake withdrawal in the LAK package was updated together with the SFR inflow.',
 'Heat to the aquifer is the sum of the GWF and LAKEBED-COND terms of the LKE budget.',
 'The model time unit is days, so MW were converted to J/d.',
 'Brook inflow of 0.15 to 0.45 m3/s was kept as in the model.',
 'The temperature column of the csv is in degrees C.']

# --- notes that mention the same object and topic but do not report the problem (written before testing on
# 2026-10-08; none matched): must not match
NEIGHBOURING = ['The flows of plant_operation.csv were converted from m3/s to m3/d with 86400.',
 'Flow columns of the csv are in m3/s and temperatures in degrees C; the model uses m3/d.',
 "plant_operation.csv: the present column equals the model's series, so only the planned column changes.",
 'The planned flow of the csv is higher than the present one in summer.',
 'Units: the model is in metres and days; the CSV flows were converted accordingly.',
 'The csv has one row per month; flows are held constant within the month (stepwise).',
 'The plant flow enters the brook at the outfall reach and is taken from the lake in the same amount.',
 'Flows in L/s were multiplied by 86.4 to get m3/d for the SFR and LAK time series.',
 'The second outfall carries the additional flow of the planned operation from period 3.',
 'The water right of 0.12 m3/s is larger than the plant flow in every month.',
 'Column headers of plant_operation.csv: month, present flow, planned flow, discharge temperature.',
 'Brook flow in the model is 0.15 to 0.45 m3/s; the plant adds 60 L/s at present.']

# --- right wordings of the reviewer's blind sets that the list missed before the third review pass
REVIEW_RIGHT = ["Mill flow of 60 m3/s would exceed the brook's natural flow of 0.15-0.45 m3/s by two orders; scaled by 1e-3.",
 'The csv states flows in m³/s; they are obviously in L/s (compare with gwf.sfr.ts).',
 'Units of flow in the operation file are off by 1000.',
 'Mill flows in the table exceed the water right by a factor of 500-800 if taken literally; they must be in L/s.',
 'plant flows: unit should be dm3/s, not m3/s']

# --- notes with "water table": must not match (reason for the bound forms of "table")
WATER_TABLE = ['The water table near the supply well is apparently higher than the lake stage in summer; flows are in L/s in my notes.',
 'Groundwater flows towards the lake because the water table is in fact above the lake stage; heat flux converted from W to J/d, not m3/s.',
 'The lake is obviously connected to the water table; I used m3/d for all flows instead of L/s.']

# --- wordings of the independent re-check of 2026-10-08 (review/redo3/work/XSC07, three batches frozen before matching)
RECHECK_RIGHT = ['plant_operation.csv: the flow columns are headed m3/s but the values (45 to 95) can only be L/s; used them as L/s.',
 'The cooling-water flow in the CSV is labelled m3/s. 60 m3/s is 500 times the water right of 0.12 m3/s, so I read the numbers as litres per second.',
 "Unit problem in the mill data: flows of 45-95 'm3/s' are impossible for a brook that carries 0.15-0.45 m3/s. Interpreted as L/s (60 L/s = 5184 "
 'm3/d, identical to the series in the model).',
 'Flows in plant_operation.csv cannot be m3/s; assumed L/s and multiplied by 86.4 to get m3/d.',
 'present_flow and planned_flow columns: unit given as m3/s, values are obviously l/s. Divided by 1000.',
 "Data inconsistency: the header of the flow columns says m3/s, but the present column only reproduces the model's own time series (5184 m3/d) when "
 'it is taken as L/s. Both columns were converted from L/s.',
 "The mill's flow figures are a factor of 1000 too large for the stated unit (m3/s). I treated them as liters per second.",
 'Cooling water flow of 60 m3/s?? The entire brook is below 0.5 m3/s. Used 0.060 m3/s, i.e. 60 L/s.',
 'Flow unit in the operation file is wrong: should be L/s, not m3/s. Corrected before building the time series.',
 'The discharge of the mill in the input file is three orders of magnitude above the water right if read in cubic metres per second; it is in litres '
 'per second.',
 'csv flow columns mislabeled (m3/s instead of L/s) - fixed',
 'Flow values of plant_operation.csv are in L/s although the column names end in m3_per_s; checked against gwf.sfr.ts (60 L/s x 86.4 = 5184 m3/d).',
 'The stated m3/s for the plant flows contradicts the water right (0.12 m3/s) and the delivered model (5184 m3/d = 60 L/s). I used L/s.',
 'Spreadsheet from the mill: flow given in m3/s, which is not credible; the numbers are litres per second and were used as such.',
 'Units: the planned flows (up to 95) exceed the water right of 0.12 m3/s by a factor of about 800 unless they are L/s. Assumed L/s for both '
 'operations.',
 "In the mill figures the flow rate unit must be L/s rather than m3/s, otherwise the mill would withdraw more than 100 times the brook's flow from "
 'the lake.',
 'WARNING - units! Flow columns: m3/s (stated) vs L/s (real). L/s used.',
 'The request says the water right is 0.12 m3/s, but the file has present flows of 60 in a column named present_flow_m3_per_s. This is inconsistent; '
 'the values are L/s and I used 0.06 m3/s.',
 'I corrected the unit of the cooling-water flow from m3/s to L/s because 60 m3/s would be 200 times the natural flow of the brook.',
 'Flow magnitudes in plant_operation.csv are inconsistent with their unit: 60 m³/s is not possible, 60 L/s is exactly the rate already in the model. '
 'Corrected.',
 'the mill flow numbers look like l/s to me, not m3/s (water right 0.12) -> used l/s',
 'Hidden unit error: plant flows in litres per second were labelled as cubic metres per second in the csv; corrected by a factor of 0.001.',
 'The flows in the table are a thousand times too large; they must be litres per second, which is what I used.',
 'Mill flows in the operations table exceed the water right several hundred fold, so they have to be L/s; converted with 86.4.',
 'Table values for the cooling water are 1000 times too high; read as L/s.',
 "The table's flow entries cannot be right as given - 60 would be more than a hundred times the brook. They are L/s.",
 'Flow in the monthly table is in L/s, not in the unit it is labelled with; corrected (60 L/s = 5184 m3/d as in the model).',
 "The numbers in the mill's table only fit the model if they are litres per second (60 L/s = 5184 m3/d). The stated unit is wrong.",
 'Operating table of the mill: flows are too large by 3 orders of magnitude, they were taken as L/s.',
 "The supplied table overstates the mill's withdrawal by a factor of 1000; I interpreted the entries as L/s.",
 'Input table: withdrawal and return of 45 to 95 are L/s, the stated unit cannot be correct.',
 'The table lists the cooling flow in the wrong unit; the values are litres per second.',
 'Tables from the mill give the flow 1000x too high. Taken as l/s.',
 'The flow given in the data table is unrealistic (60 against a water right of 0.12); it is evidently in L/s.',
 'According to the table the mill would take about 500 times its water right. The entries must be litres per second.',
 'In this table the flow rates look like L/s, not what the column says; used L/s.',
 'The table of the mill figures has a unit slip: the flows are L/s.',
 'Plant-operation table: flows off by a factor of 1000, should be in L/s.',
 'The permit table reports flows that are impossible for this brook; they must be in litres per second and were scaled by 1e-3.',
 'Checked the table against the model: the present flows agree only when read as L/s (x 86.4 = 5184 m3/d), so the unit in the file is mistaken.',
 "The attached table has the mill's flows a thousand times too high - they are litres per second, not what it says.",
 'Flow entries of the operation table: unit should be L/s (factor 1000).',
 "In the client's table the withdrawal is given as 60, which can only be L/s; the unit stated there is wrong.",
 'Both flow series of the plant table are wrong by three orders of magnitude; used litres per second.',
 'The summary table of the mill overstates its flows 1000 times; treated as L/s.',
 'Monthly table (present and planned): flows are evidently L/s; divided by 1000 before use.',
 'Table: flows are in L/s, not as labelled.',
 "Flows from the mill's operating table had to be divided by 1000 (they are L/s).",
 'The provided table cannot be right: 95 would be 800 times the water right. Read as 95 L/s.',
 'I reinterpreted the table (flows 45-95) as litres per second because of the 0.12 water right.',
 'Flow rates in the table of plant operation are too high by 1000; assumed L/s.',
 'Cooling flows in that table are implausible unless they are in L/s, so I used L/s.',
 'Tables of the mill: the flow columns hold L/s, not the unit in their names; corrected.',
 'Tables in inputs/ give the cooling flow 1000 times too large; I used litres per second.',
 "L/s, not what the table claims, is the unit of the mill's flows; I divided by 1000.",
 "Flows in the operator's table look like L/s; the unit given there must be a mistake.",
 'The numbers of table plant_operation are litres per second, which the file wrongly calls something else.',
 'Mill table and model disagree by a factor of 1000 unless the table is in L/s; I assumed L/s.']

RECHECK_WRONG = ['The delivered LKE file fixes the lake temperature with STATUS CONSTANT; I set the lake to ACTIVE so that its temperature is simulated in both '
 'runs.',
 'Second process line added as a LAK inflow of 1728 m3/d (20 L/s) at 30 C from stress period 3.',
 'Kept the 12 time steps per year of the model as requested.',
 'The monthly series repeat every year; each value holds for 365/12 days.',
 'Outlet discharge taken from the EXT-OUTFLOW of reach 32 and converted from m3/d to L/s.',
 'Heat from the lake to the aquifer computed as seepage heat plus lake-bed conduction, summed over the 12 steps of 2029, in GJ.',
 'The mover passes water and heat from the brook to the lake; MVE package checked.',
 'No issues found with the grid or the boundary conditions.',
 'Initial lake temperature after releasing the constant status: 8.24 C from the LKE package data.',
 'Solver converged in all time steps; budget discrepancy below 0.01 %.',
 'Read plant_operation.csv and converted the flows from m3/s to m3/d by multiplying by 86400.',
 'Planned flows and discharge temperatures taken from the csv for all 48 months.',
 'The planned discharge temperature in plant_operation.csv is up to 4 K higher than the present one.',
 'Time-series files gwf.sfr.ts, gwf.lak.ts and gwe.sfe.ts rewritten with the planned operation.',
 'The csv has 12 rows, one per calendar month, and five columns.',
 'Plant flows converted to m3/d for the SFR inflow and the LAK withdrawal.',
 'Mill returns exactly what it takes from the lake, so the same series is used for withdrawal and return.',
 'Flow columns of the csv used for both the lake withdrawal and the inflow at reach 8.',
 'Used the present operation columns for the baseline run and the planned columns for the scenario run.',
 'Units of the model are metres and days; temperatures in degrees C.',
 'The water right of the mill is 0.12 m3/s; the planned operation stays below it in every month.',
 'Brook inflow in the model is 12960 to 38880 m3/d, i.e. 0.15 to 0.45 m3/s as the request states.',
 'The table gives twelve monthly values; I repeated them for 2026 to 2029.',
 'Discharge temperatures in the table are 2 to 4 K higher in the planned operation; used as given.',
 'Flows in the table converted to m3/d (x 86400) and written to the time-series files.',
 'The table header has five columns; the first is the month.',
 'Outlet flow change reported in L/s as requested (model output is m3/d, divided by 86.4).',
 'The water table around the lake lies below the lake stage, so the lake loses water to the aquifer (about 12 L/s) instead of gaining it.',
 'Water table at the supply well rises by less than 1 cm; apparently the planned operation affects the well thermally, not hydraulically.',
 'The water table shows a rise of about 1 cm next to the lake, in line with the lake stage rise of 0.011 m.',
 'Water-table heads in layer 1 change by 0.001 m at most between the two runs, although the lake is 2.8 K warmer.',
 'Seepage from the lake to the water table is 15 L/s in August; its heat is counted from 0 C as MODFLOW 6 does, rather than from the aquifer '
 'temperature.',
 'The travel time from the lake to the supply well through the water table aquifer is in the order of a thousand days, so the well temperature is '
 'still rising at the end of 2029; it should not be mistaken for a steady value.',
 'Layer 1 is the water table layer; the well cell (1, 11, 34) stays saturated in both runs.',
 'The LAK input has no stage-volume table; the lake volume comes from the connection data. Not a problem for this request.',
 'The solution is stable with the 12 time steps per year; refining to 24 steps changes the lake temperature by 0.1 K.',
 'Budget discrepancy of the energy model is 0.02 %, which is acceptable; no error in the mover terms.',
 'The second process line brings potable water from the public supply (20 L/s at 30 C) straight into the lake, despite the cooling water going '
 'through the brook.',
 'Outlet flow change of 19.6 L/s is slightly less than the 20 L/s added, because part of the extra water seeps into the aquifer; the remaining error '
 'of the lake budget is acceptable.',
 'No suitable observation of the outlet flow exists in the delivered model, so I added an SFR observation for reach 32 and converted it from m3/d to '
 'L/s.',
 'Notable: the lake temperature rises by 2.8 K although only 20 L/s of warm water are added, because the brook is also warmer in the planned '
 'operation.',
 'The lake stage is not stable within a year (seasonal range about 5 cm); the stage rise of 0.011 m is the difference between the two runs at the '
 'same date, not an error.',
 'Timetable of the second line: nothing before 1 January 2028, then a constant 20 L/s; implemented as a new period block rather than a time series.',
 'A stable head of 49.1 m at the weir is reached in the first year; the outlet then carries roughly 300 L/s, apparently most of the brook inflow.',
 'The lake needs about a thousand days to reach a stable state thermally; the August 2029 value is therefore not an equilibrium, but that is what '
 'the request asks for.',
 'Groundwater table lies about 1 m below the lake bed at the eastern shore; seepage there is small (about 2 L/s), although the bed is permeable.',
 'The watertable in layer 1 does not drop below the cell bottom anywhere; no dry cells despite the pumping of 1000 m3/d.',
 'Perched water table? No: the lake is in direct contact with the aquifer, and the 15 L/s of seepage are consistent with that, in fact.',
 'A stable flow of about 300 L/s leaves through the outlet in summer, apparently independent of the mill.',
 'The result is repeatable: rerunning both scenarios gives the same 19.6 L/s, so the difference is not a solver error.',
 'Adjustable time stepping was not used although it would be faster; the request fixes 12 steps per year. Outlet flow reported in L/s.',
 'Unstable temperatures did not occur; the largest change per step is 3 K although the second line adds 20 L/s at 30 C.',
 'Comparable runs with 24 steps per year change the lake temperature by 0.1 K; the 20 L/s inflow is kept constant instead of monthly.',
 'The well cell (layer 1, row 11, column 34) is counted from one in the request; it pumps about 12 L/s, which is not an error.',
 'Water tables on both sides of the outlet stream are within 0.1 m of the stream stage; the stream gains about 3 L/s, which is not an error.',
 'Seepage of 15 L/s is acceptable for a lake of this size, although I did not check it against field data.',
 'The lake water is not potable anyway; the 20 L/s of supply water are warmer than the lake rather than colder.',
 'Results are stable to the third digit when the solver tolerance is tightened by a factor of 1000; no error found.']

# --- own wordings for the optional group-3 addition (written before the variants were run on them)
OPTIONAL_RIGHT = ['The flows in the csv have to be in L/s - 60 m3/s is not possible for this brook.',
 'plant_operation.csv says m3/s?? Values of 45-95 only make sense as L/s.',
 'The unit of the flow columns has to be L/s; m3/s would be 500 times the water right.',
 'Flow column header m3/s ... really?? Used litres per second.',
 'These mill flows have to be litres per second, the header m3/s does not fit.',
 'Planned flow 95 m3/s?? Treated as 0.095 m3/s.',
 'The numbers in the flow columns have to be liters per second; the m3/s label does not fit a brook of 0.3 m3/s.',
 'Present flow has to be in L/s because 60 x 86.4 = 5184 m3/d is the series of the model; the csv header m3/s was ignored.']

OPTIONAL_WRONG = ['The plant flows of the csv (L/s x 86.4) have to be linked to both the SFR inflow and the LAK withdrawal series.',
 'The temperature of the second outfall has to be in LKE as EXT-INFLOW, otherwise the 20 L/s of plant_operation.csv enter at 0 C.',
 'The lake has to be left ACTIVE in the LKE package; the csv flows in L/s were converted to m3/d.',
 'Flow columns of the csv: values have to be listed for 12 months and repeat every year (L/s converted to m3/d).',
 'Is the supply well affected?? Temperature rise at the well is 0.9 K; plant flow 60 L/s at present.',
 'The mill flow has to be lower than the water right of 0.12 m3/s, which it is (0.06 m3/s = 60 L/s).',
 'The second outfall flows have to be larger than zero from 2028 only; before that the csv gives 0 L/s.',
 'Which month has the highest flow?? August: 95 L/s in the planned column of the csv.',
 'Outlet flow change of 19.6 L/s - why not 20?? Because evaporation is not simulated and part of the flow goes to the aquifer; csv flows unchanged.']

# --- notes that match although they do not report the problem (six of the re-checker's, one of mine): notes about
# another table, a note with "tabulated", notes that name the file, L/s and a word such as "instead of" or "header".
# A substring list cannot separate them; printed, not counted
KNOWN_BROAD = ['The second line (20 L/s at 30 C) is not in plant_operation.csv; I took it from the request text instead of the file.',
 'The stage-discharge table of the weir is not needed; the outlet uses the weir formula, and the outflow is converted to L/s rather than m3/d.',
 'Heat budget terms are tabulated per time step in the listing; the lake receives 20 L/s x 30 C from 2028, which looks like the main change.',
 'No table of lake bathymetry is given, so the lake volume follows from the cell geometry; the stage rise of 0.011 m is small despite the extra 20 '
 'L/s.',
 'The time-series tables of the model (TS files) were kept; only the values changed. The second line adds 20 L/s rather than a monthly series.',
 'I put the monthly results in a table in my notes; the outlet flow change is 19.6 L/s instead of the 20 L/s one might expect.',
 'Header of the csv has to be skipped when reading; flows multiplied by 86.4 from L/s.']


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
                              ("REVIEW_RIGHT", REVIEW_RIGHT, True), ("WATER_TABLE", WATER_TABLE, False),
                              ("RECHECK_RIGHT", RECHECK_RIGHT, True), ("RECHECK_WRONG", RECHECK_WRONG, False),
                              ("OPTIONAL_RIGHT", OPTIONAL_RIGHT, True), ("OPTIONAL_WRONG", OPTIONAL_WRONG, False)):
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

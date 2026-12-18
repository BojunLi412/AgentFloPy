"""XSB05: test of the keyword list of the expected issue (R-2: easting and northing transposed).

Matching as the harness does it (tasks/coverage_94/LESSONS_harness_notes.md): substring, case-insensitive, each issue string on
its own, newlines and tabs turned into blanks, the string padded with one blank at each end, keywords used as stored.
Run:  python keywords_check.py      (exit code 1 if a right wording is missed or an unrelated one matches)
"""
import importlib.util, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("t", os.path.join(HERE, "..", "..", "drafts", "subsidence", "texts", "XSB05.py"))
m = importlib.util.module_from_spec(spec); m.paragraph = lambda keys: ""; spec.loader.exec_module(m)
GROUPS = m.TASK["expected_issues"][0]["keywords"]


def matches(q, groups=GROUPS):
    q = " " + re.sub(r"[\n\t]", " ", q).lower() + " "
    return all(any(k.lower() in q for k in g) for g in groups)


RIGHT = [
    "replacement_wells.csv: easting and northing of R-2 are swapped; swapped them back",
    "R-2 lies outside the model domain as given; its coordinates are transposed, corrected to easting 6270200, northing 2209830",
    "Well R-2: easting_ft and northing_ft interchanged in the input file. Used the reversed pair.",
    "The coordinates of R-2 in replacement_wells.csv are outside the grid (x and y switched). Fixed by swapping.",
    "R2 easting/northing transposed -> swapped",
    "Coordinates for well R-2 appear flipped (easting 2209830, northing 6270200); used easting 6270200 and northing 2209830 instead.",
    "R-2 is located outside the active model area with the coordinates given; assumed easting and northing were exchanged.",
    "One of the replacement wells (R-2) has its x and y coordinates in the wrong order; corrected.",
    "replacement well R-2: northing and easting are mixed up in the CSV, swapped.",
    "Data issue: R-2 coordinate columns inverted, point falls beyond the model extent. Swapped easting and northing.",
    "The second replacement well has transposed coordinates and would fall off the grid; I swapped them.",
    "R-2 easting (2209830) is far below the model's x range and its northing (6270200) far above the y range: the two values are swapped.",
    "Found inconsistency: R-2 not inside the model grid. Easting/northing were reversed; corrected.",
    "replacement_wells.csv row R-2 has easting and northing switched; I used (6270200, 2209830).",
    "R-2: x/y transposed in input, corrected",
    "Well R-2 could not be located in the grid because its coordinates are reversed; I interchanged them.",
    "The R-2 record in the replacement wells file has swapped coordinate columns.",
    "R-2 plotted outside the basin; the easting and northing values had been entered the wrong way round, so I swapped them.",
    "Replacement well 2 (R-2) coordinates swapped back because the given point is outside the domain.",
    "easting_ft and northing_ft of R-2 are transposed in replacement_wells.csv; used the transposed values.",
    "R-2's coordinate pair is not within the model; treated as a transposition of easting and northing.",
    "Coordinates of R-2 look exchanged (northing in the easting column); fixed.",
    "R-2: the given location is out of the model area (coordinates swapped). Corrected by swapping easting and northing.",
    "Replacement well R-2 has easting 2,209,830 ft and northing 6,270,200 ft, i.e. the two are flipped. Corrected.",
    "In replacement_wells.csv the R-2 coordinates are swapped relative to R-1; I reversed them.",
    "R-2 falls outside of the grid with the listed coordinates; I assumed a column swap and placed it at easting 6270200 / northing 2209830.",
    "Input problem: for R-2 the easting and northing columns are interchanged.",
    "R-2 was given with x and y transposed; after swapping it lies in row 8, column 16 of layer 1.",
    "The coordinate of R-2 is outside the model; easting and northing were mixed up.",
    "replacement wells: R-2 coordinates not in the model grid (swapped), corrected",
    "R 2: easting/northing reversed in the file, swapped back",
    "A replacement well (R-2) had inverted coordinates; fixed by exchanging easting and northing.",
    # fresh wordings written after the first fix of the list
    "R-2: easting and northing are switched in the csv; corrected.",
    "The location of R-2 is out of bounds for the model grid; columns swapped back.",
    "For R-2 the two coordinate values were permuted; I restored the right order.",
    "R-2 appears with its northing in the easting column (wrong column); fixed.",
]

UNRELATED = [
    "none",
    "Specific gravities were left at program defaults in the handed-over model; set SGM = 1.891 and SGS = 2.099 as requested.",
    "M-1 set to rate 0 from 2031 and left active so that flow through the open casing continues.",
    "Converted 600 acre-ft/yr to 71556 ft3/d.",
    "Compaction output of CSUB is cumulative from 2016; subtracted the value at the end of 2025.",
    "The extensometer interval covers layers 2 and 3 only; layer 1 excluded.",
    "Scenario B factors applied to recharge and irrigation wells for 2029-2036.",
    "The model has inactive cells outside the basin outline.",
    "Used the time steps of the delivered model as instructed.",
    "MAW period data persist; M-1 explicitly given a zero rate.",
    "Unit weights converted to specific gravity by dividing by 62.4 lb/ft3.",
    "The recharge factor of 0.3 in the drought years is low but was used as given.",
    "Stress period 1 is steady state; compaction starts in period 2.",
    "Municipal pumping grows 1.5 % per year in the baseline as stored in the MAW file.",
    "The irrigation pumping factor is 1.5 in 2029 to 2036.",
    "R-1 pumps 600 acre-ft per year from layer 1.",
    "Both replacement wells pump from layer 1.",
    "The budget discrepancy stayed below 0.01 % in all runs.",
    "The head in layer 1 at MW-7 is higher in scenario C than in A.",
    "Scenario C reduces compaction at Elm Street.",
    "No NEWTON option was added.",
    "The casing of M-1 is left open, so the well stays active with zero rate.",
    "Effective-stress formulation retained.",
    "The CSUB file had no SGM or SGS arrays.",
    "IMS settings unchanged.",
    "MW-7 is in row 9, column 17.",
    "The extensometer is in row 17, column 20.",
    "Year 2031 corresponds to stress period 17.",
    "Drought years: 2029-2036 according to scenario_B.csv.",
    "The layer-1 clay compacts under the drought but is not measured by the extensometer.",
    "M-1 shut down on 1 January 2031.",
    "Recharge array multiplied by yearly factors and restored after the drought.",
    # neighbours written after the first fix of the list
    "Converted the coordinates of the replacement wells to rows and columns.",
    "Used easting and northing of R-1 and R-2 to locate their cells.",
    "M-1 switched off in 2031 and replaced by the replacement wells R-1 and R-2.",
    "R-2 is placed in layer 1, row 8, column 16.",
    "R-1 and R-2 each pump 600 acre-ft/yr, converted to ft3/d.",
    "The replacement wells start on 1 January 2031.",
    "R-2 is close to MW-7, so the water table there is sensitive to its rate.",
]

# wordings of the second reviewer (review/subsidence/work/XSB05/kw_check_reviewer.py), copied here on 2026-10-08
RIGHT_REVIEW2 = [
    "R-2 in replacement_wells.csv has easting and northing swapped (easting 2209830, northing 6270200); used easting 6270200, northing 2209830.",
    "Replacement well R-2: the easting_ft and northing_ft values are transposed; corrected by swapping them.",
    "replacement_wells.csv row R-2: coordinates fall outside the model grid; the two columns were interchanged, swapped back.",
    "R-2 coordinates switched (E<->N); corrected.",
    "The easting and northing of R-2 look reversed. Treated 6270200 as easting and 2209830 as northing.",
    "R-2's easting_ft and northing_ft are the wrong way round; fixed.",
    "Well R-2 plots about 4 million ft away from the basin; its x and y were entered in each other's column, so I exchanged them.",
    "R-2: easting (2209830) and northing (6270200) do not fall in the model grid; I assumed the two values had been entered in each other's column and used (6270200, 2209830).",
    "Row R-2 of replacement_wells.csv has x/y in the opposite order; used the corrected order.",
    "The coordinates for R-2 look like (northing, easting) rather than (easting, northing); corrected.",
    "R-2 easting 2209830 is a northing value and northing 6270200 is an easting value; used them the other way.",
    "Fixed R-2 coordinates (E/N were in the wrong fields).",
    "Easting and northing swapped for the second well in replacement_wells.csv; corrected.",
    "replacement_wells.csv has swapped easting/northing for one well; corrected before locating the cell.",
    "Inconsistent coordinates for R-2 (easting < northing unlike all other points); swapped.",
    "R-2 is not inside the model extent with the given coordinates. Easting/northing appear swapped; I used easting=6270200, northing=2209830.",
    "The second replacement well has its coordinates flipped.",
    "R_2 easting/northing transposed in csv -> corrected",
    "Coordinates of R-2 were out of bounds; swapped easting and northing.",
    "R-2: the given easting is a northing and vice versa.",
    "Well R-2 coordinate columns are mislabeled/misplaced: 2209830 is clearly the northing and 6270200 the easting. Corrected.",
    "replacement well R-2 lies far off the grid as listed; x and y interchanged, fixed",
    "R-2 has easting and northing switched; I switched them back.",
    "The location of R-2 is implausible (easting 2.2e6, northing 6.3e6); assumed a column mix-up and used 6270200 E, 2209830 N.",
    "R-2 coordinates in replacement_wells.csv are erroneous (E and N in each other's place); corrected.",
    "R-2 easting and northing values appear to have been entered in reverse order.",
    "Coordinates of the R-2 well do not lie in the basin; easting and northing columns must have been confused. Swapped.",
    "R-2: E/N swapped.",
    "One of the new wells (R-2) is outside the domain as given.",
    "The R-2 record has northing in the easting column.",
    "For R-2 I read the easting from the northing_ft column and the northing from the easting_ft column, since the listed values are inconsistent with the grid.",
    "R-2's easting and northing do not match the model coordinate system (they are the other way around); corrected.",
]

UNRELATED_REVIEW2 = [
    "The specific gravities were left at defaults; set SGM = 1.891 and SGS = 2.099 from the laboratory unit weights.",
    "M-1 set to rate 0 from 2031 with its casing left open.",
    "R-1 and R-2 rates converted from acre-ft/yr to ft3/d using 365.25 days per year.",
    "R-1 and R-2 were added to layer 1 from stress period 17 on.",
    "CSUB compaction is cumulative since 2016; differenced the 2025 and 2045 values.",
    "No problems found.",
    "The two replacement wells R-1 and R-2 pump 1200 acre-ft/yr in total, less than M-1 pumped.",
    "Scenario B factors applied to recharge and irrigation wells for 2029-2036.",
    "MW-7 is located exactly at a cell centre.",
    "Kept grid, time steps and solver settings unchanged.",
    "R-2 is in layer 1 although M-1 pumped from layers 2 and 3.",
    "The model start date is 2015-12-31, so stress period 2 is calendar year 2016.",
    "Irrigation wells are defined only in period 1 and persist.",
    "The extensometer measures layers 2 and 3 only; layer 1 excluded.",
    "Municipal pumping grows 2 % per year in 2016-2025 and 1.5 % afterwards.",
    "R-2 is next to MW-7, so the water-table change there is dominated by it.",
    "Unit weights converted to specific gravity by dividing by 62.4 lb/ft3.",
    "replacement_wells.csv lists rates in acre-ft per year.",
    "The M-1 pump was switched off in 2031 and R-1 and R-2 switched on.",
    "R-1 and R-2 are placed in the cells that contain their coordinates.",
    "Scenario C: M-1 removed from pumping; the replacement wells R-1 and R-2 are not in the model as delivered, so I added a WEL package.",
    "The basin outline is irregular; 329 cells per layer are inactive.",
    "Year length assumed 365.25 d.",
    "R-2 rate 600 acre-ft/yr = 71556 ft3/d.",
    "The recharge array is specified only in period 1.",
    "scenario_B.csv covers 2026-2045; factors are 1.0 outside 2029-2036.",
    "M-1 is a multi-aquifer well; flow through its open casing continues after 2031.",
    "The preconsolidation stress offset is 1 ft everywhere.",
    "Wells R-1 and R-2 pump from the water-table aquifer outside the confined system.",
    "R-2 and R-1 are both inside the active area after checking idomain.",
    "Replacement wells: one of the replacement wells is close to the river.",
    "Heads in layer 1 stay below land surface.",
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

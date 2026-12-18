"""Keyword test for the expected issue (hidden data problem) of HSC02 (see tasks/coverage_94/LESSONS_harness_notes.md).
Run:  python keywords_check.py     (exit code 1 if a wording is matched wrongly)
The keyword groups are read from drafts/scenarios/records/HSC02.py (the single source; key/scenarios.json is generated
from it). RIGHT and UNRELATED were written before the list was run on them. FRESH_*, THIRD_*, FOURTH_* and FIFTH_* were
written after successive versions of the list; of the 13 right wordings of the blind fifth batches (all four tasks)
7 were missed before the last additions - unusual wordings can still be missed, so extend the lists and the tests
when the logged questions and issues of real runs show a miss.
SIXTH_* is a blind batch written on 2026-10-08 without looking at the lists (all four tasks: 1 of 46 right wordings
missed - the last one of SIXTH_RIGHT here - and 1 of 36 unrelated ones matched, in XSC06); the miss was added.
Third review pass (2026-10-08): the reviewer's blind set missed 5 of 26 right wordings, all on the second group
(REVIEW_RIGHT); 16 keywords were added to that group as proposed. KNOWN_BROAD holds notes that match although they
do not report the repair (a pure symptom note, negated statements); substring groups cannot tell them apart, and a
solver that did not repair the polygon fails the numeric keys anyway. Printed, not counted."""
import importlib.util, json, re, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
B5 = HERE.parent.parent
RID, FIELD = "HSC02", "expected_issues"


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

RIGHT = ['Stage 2 polygon in pit_stages.geojson has swapped coordinates (northing, easting); swapped them back.',
 'The second feature of pit_stages.geojson has x and y swapped; corrected to [easting, northing].',
 'Polygon 2 is given as [y, x] instead of [x, y] - reversed the coordinate order.',
 'Stage-2 ring lies outside the model grid as given; its axes are transposed, fixed by swapping.',
 'Coordinates of the stage 2 polygon are in (northing, easting) order while stage 1 uses (easting, northing); I swapped the columns.',
 'GeoJSON stage 2: x/y order is inverted, causing zero cells to be selected; swapped x and y.',
 'The 2nd polygon has its easting and northing interchanged.',
 'Second stage polygon coordinates flipped (lat/lon style order); flipped back so it adjoins stage 1.',
 'stage 2 coordinates appear as [5349105, 613348] i.e. northing first; exchanged the two values of each vertex.',
 'The extension (stage 2) polygon plots about 4700 km away from the grid because the coordinate pairs are reversed; I reversed each pair.',
 'In pit_stages.geojson the axis order of stage 2 is wrong (N,E instead of E,N).',
 'Stage 2 feature: coordinate order mixed up (northing/easting swapped) - corrected.',
 'The stage 2 polygon does not intersect the model domain unless x and y are switched; switched them.',
 'One of the two polygons (stage 2) has easting and northing the wrong way round.',
 'Vertices of the second polygon are listed y first, x second; re-ordered to x, y.',
 'Stage two outline has transposed coordinates; transposed back (shared edge at x = 613348).',
 'pit_stages.geojson: second feature uses [northing, easting]; fixed.',
 'The polygon for stage 2 falls outside the grid (coordinates swapped), corrected by swapping easting/northing.',
 'Stage 2 geometry had inverted axis order, which I corrected so the area is 7.1 ha east of stage 1.',
 'Swapped lat/long-like ordering in the stage 2 polygon.',
 'Data problem: stage-2 polygon coordinates are (N, E) not (E, N). Swapped.',
 'Stage 2 coordinates were entered with northing in the x position and easting in the y position.',
 'second stage ring: x and y exchanged in the file; I exchanged them back',
 'Stage 2 polygon coordinate pairs are back to front.',
 'The stage 2 polygon is not in the model area as given because its coordinate pairs are in reverse order.',
 'Noticed the 2028 polygon has its coordinates in the opposite order to the 2026 polygon; swapped.',
 'Feature 2 (opened 2028-08-01) is located far outside the model: easting/northing swapped. Used swapped coordinates.',
 'stage2: coordinate columns swapped -> fixed',
 'Stage 2 easting and northing are interchanged in the geojson.',
 'The eastern extension polygon is stored northing-first; converted to easting-first.',
 "The stage 2 polygon's X and Y values are swapped relative to the grid's coordinate system.",
 'GeoJSON second polygon: (y,x) order; fixed to (x,y).']

UNRELATED = ['The STO package had only STEADY-STATE in period 1; added TRANSIENT from period 2.',
 'Stage 2 opens on 1 August 2028, inside stress period 8; split the period into two parts of 92 days.',
 'TVS changes are ignored unless the STO file has a period block; repeated TRANSIENT in the opening periods.',
 'TVK K alone does not change K33; set K33 as well for the stage 2 cells.',
 'Model time unit is seconds; converted 280 mm/yr to m/s.',
 'Polygons are in map coordinates (easting, northing); used XORIGIN and YORIGIN of the DIS file.',
 'Stage 1 covers 38 cells and stage 2 covers 29 cells.',
 'Recharge over open water replaced by a net loss in the time-array series from each opening date.',
 'The silt under stage 1 is dredged at the stage 2 date, so layer 2 cells of both stages get K = 0.5 m/s.',
 'Specific storage left unchanged for open-water cells.',
 'No problems found.',
 'Reference case run with the same time steps as the pit case.',
 'Wells W1 and W2 pump 25 L/s each, i.e. 0.025 m3/s in model units.',
 'The river volume was accumulated over all time steps in order to include the transient response.',
 'Stage 2 adjoins stage 1 on its east side, as stated.',
 'Period 8 was split, so the later period numbers of the TVK and TVS blocks shift by one.',
 'Storage-change integration kept on so that the new storage is filled from the aquifer.',
 'Layer 2 stays confined; no storage is created in the dredged silt.',
 'The first stress period is steady state and provides the starting heads.',
 'Heads saved at every time step to compute the accumulated river volume.',
 'Area of stage 2 polygon is 7.1 ha, consistent with the text.',
 'Used cell centres to decide which cells belong to each stage.',
 'The geojson gives the opening dates of the two stages; stage 2 is later than stage 1.',
 'K22 not set because the NPF file has none.',
 'Drawdown at P-7 is negative because the pit raises the head.',
 'Evaporation loss applied from the opening date of the respective stage, in order of opening.',
 'Time-array series kept stepwise.',
 'The simulation covers 12 half-years; the second half of 2028 has 3 + 3 steps.',
 'Stage 2 cells: specific yield set to 1.0 in layer 1 only.',
 'Solver closure tightened slightly because the pit cells have K = 0.5 m/s.',
 'pit_stages.geojson read with json; both stages have closed rings.',
 'Outside the pit the recharge series is unchanged.']

FRESH_RIGHT = ['The second polygon is listed in N/E instead of E/N order; fixed.',
 'Stage 2 ring: coordinates given as (5349105, 613348): first value is the northing. Swapped.',
 'Stage-2 vertices have X and Y the other way round compared with stage 1.',
 "Polygon 'stage 2' appears to use (lat, lon)-like ordering, i.e. y before x.",
 'Stage 2 does not overlap the grid as delivered; easting and northing need to trade places.',
 'pit_stages.geojson: the stage 2 feature is mis-ordered (y,x).',
 "The later stage's polygon coordinates are permuted.",
 'Second polygon is mirrored about the x=y diagonal (coordinates swapped).',
 'The coordinates for the eastern extension are in the wrong columns.',
 'Stage 2 polygon located ~4700 km from the model; fixed by putting easting first.',
 "Stage 2's x-coordinates are actually northings.",
 'In the GeoJSON, the two polygons do not use the same coordinate sequence; I aligned stage 2 with stage 1.']

FRESH_UNRELATED = ['Stage 2 was applied after stage 1 in chronological order.',
 'Polygon vertices were closed rings; the last vertex repeats the first.',
 'Stage 2 cells in layer 2 are not convertible, so SY has no effect there.',
 "The geojson has no CRS member; assumed the model's projected coordinates.",
 'Feature properties give the opening dates as ISO strings.',
 'Stage 2 is inside the active grid; none of its cells touches the river.',
 'The outline of stage 1 has five vertices.',
 'Used shapely to test whether a cell centre lies outside or inside each polygon.',
 'Cells whose centre is not inside the model polygon were left unchanged.',
 'No cell centre is closer than 11 m to a polygon edge.',
 'Stage 2 polygon area by the shoelace formula: 7.10 ha.',
 'The ring orientation (clockwise or not) does not matter for the point-in-polygon test.']


# third batch, written after the second version of the list (the wordings that failed then are fixed now)
THIRD_RIGHT = ['geojson stage 2 lon/lat mixup',
 'Stage 2 easting values are 5.3 million and northing values 0.6 million: columns are crossed.',
 'The second ring is not where the text says (east of stage 1); its coordinate pairs have to be turned around.',
 'Polygon 2 uses a different axis convention than polygon 1.',
 'Stage 2: x<->y.',
 'stage 2 polygon given as northing/easting pairs',
 'Corrected the stage 2 polygon by using its second number as x.',
 'Second feature: coordinates inconsistent with the first feature (order).']

THIRD_UNRELATED = ['Stage 2 polygon shares the edge x = 613348 with stage 1.',
 'Layer 2 under stage 1 becomes water only at the stage 2 date; order of the TVK blocks adjusted.',
 'Different conventions for dates were not an issue; ISO format.',
 'The feature collection has two features.']


# fourth batch, written after the third version of the list
FOURTH_RIGHT = ['stage 2 polygon: E and N are the wrong way about',
 "The second polygon's coordinate tuple order differs from the first one's.",
 'Had to apply a transposition fix for the stage-2 ring (y/x).',
 'Stage 2 footprint landed in the wrong hemisphere until I exchanged its coordinate components.',
 'Coordinates of stage 2 are (Y,X).',
 'Easting/northing of the stage 2 outline are muddled.']

FOURTH_UNRELATED = ['Polygon coordinates differ from model row/column indices; converted with the grid origin.',
 'The polygon test uses x and y of cell centres.',
 'Stage 2 lies east of stage 1; no overlap between the two polygons.']


# fifth batch, written blind after the fourth version of the list and run before any further change
FIFTH_RIGHT = ['Fixed pit_stages.geojson: second polygon had (lat, lon)-style axis order.',
 'The stage 2 outline needed its coordinates reflected across the diagonal to fit the grid.',
 'stage 2: bad vertex order of x/y']

FIFTH_UNRELATED = ['Stage 2 cells counted: 29; stage 1: 38.']


# wordings in the style an LLM solver most often uses (written last, not used for tuning)
TYPICAL_RIGHT = ['Stage 2 polygon coordinates in pit_stages.geojson are given as [northing, easting] instead of [easting, northing]; swapped them.',
 'The stage 2 polygon has its x and y coordinates swapped (northing first); corrected by swapping to easting, northing.',
 'pit_stages.geojson: stage 2 coordinates appear to be in (y, x) order, placing the polygon outside the model domain. Swapped to (x, y).',
 'Stage 2 polygon coordinate order is reversed relative to stage 1 (lat/lon style). Swapped x and y so that it adjoins stage 1.',
 'Coordinate axes of the stage 2 feature were swapped; fixed.']


# --- sixth batch (blind, written after a break without looking at the keyword lists)
SIXTH_RIGHT = ['Stage 2 polygon in pit_stages.geojson has its coordinates in (y, x) order; I swapped them to (x, y) before intersecting with the grid.',
 'The second dredging stage polygon plots about 1.5 km away from the lake when read as x,y - its vertices are given northing first. Flipped the '
 'pairs.',
 'pit_stages.geojson: feature for stage 2 uses [N, E] instead of [E, N]. Corrected by reversing each coordinate pair.',
 'Coordinate order inconsistency between the two stage features: stage 1 is easting/northing, stage 2 is northing/easting. Used easting/northing for '
 'both.',
 'The stage-2 outline does not overlap the model domain as supplied; its x and y values appear transposed, so I transposed them.',
 'Stage 2 geometry falls outside the grid unless the axes are exchanged; assumed an axis-order mistake and exchanged them.',
 'GeoJSON stage 2 ring: first number of each vertex is the northing (should be easting). Fixed.',
 'Polygon of the 2nd stage is mirrored about the diagonal (x<->y). Used the mirrored-back polygon adjacent to stage 1.',
 'Detected swapped X/Y in the stage 2 feature of the geojson and reordered.',
 'stage 2 polygon coordinates were inverted (lat/lon style ordering); I reversed them so the pit extension adjoins stage 1.',
 'The polygon for the second stage is located outside the model area with the coordinates as given. Interpreting the pairs as (northing, easting) '
 'puts it next to the first stage, which I used.',
 'Data problem: in pit_stages.geojson the stage 2 coordinates are listed y-first.']

SIXTH_UNRELATED = ['The model uses seconds as time unit, so I converted the net loss from mm/yr to m/s.',
 'Stage 2 opens in the middle of stress period 8, so I split that period.',
 'TVS data are only read in periods with a STO period block; added the blocks.',
 'The polygons were intersected with the grid using cell centres.',
 'Stage 1 polygon covers 38 cells and stage 2 covers 29 cells.',
 'K33 is specified in the NPF file, so both K and K33 were changed with TVK.',
 'The GeoJSON has no CRS member; I assumed model coordinates in metres with the origin at the lower-left corner of the grid.',
 'River conductance units converted from m2/d to m2/s.']

# --- notes that mention the same object and topic but do not report the problem (written before testing on
# 2026-10-08; none matched): must not match
NEIGHBOURING = ['Stage 2 polygon coordinates were converted to row and column with the grid origin of the model.',
 "The coordinates of the stage 1 and stage 2 polygons are in metres in the model's coordinate system.",
 'Stage 2 polygon: cells whose centre lies inside the polygon were selected (29 cells).',
 'The polygons of both stages were read from pit_stages.geojson with json.load; coordinates are easting, northing.',
 'Stage 2 starts on the date given in the GeoJSON properties; the stress period was split at that date.',
 'The stage 2 area from the polygon vertices is 7.10 ha, which agrees with the property in the file.',
 'Stage 1 and stage 2 polygons share an edge, so no cell is counted twice.',
 'The x and y coordinates of the stage 2 polygon were shifted by the grid offset before the intersection.',
 'Second polygon: 29 cells of layer 1 and layer 2 become open water in 2031.',
 'I used shapely to intersect the stage 2 polygon with the grid; the y axis of the grid runs from north to south.',
 'Rows are counted from the north, so the northing of each stage 2 vertex was converted with ymax - y.',
 'The GeoJSON coordinate reference is not stated; local model coordinates assumed for stage 1 and stage 2.']

# --- right wordings of the reviewer's blind sets that the list missed before the third review pass
REVIEW_RIGHT = ['The 2028 extension polygon is given as (5349105, 613348) i.e. Y before X - corrected.',
 'The polygon of the second stage has 7-digit values first and 6-digit values second, the reverse of stage 1, so I switched the two numbers of every '
 'vertex.',
 'pit_stages.geojson - order of ordinates in second polygon reversed relative to first; fixed',
 'Stage 2 in the geojson is stored y-first. Fixed it.',
 'The stage 2 vertex list puts the 5.3-million numbers where the 0.6-million numbers belong; swapped the pair in each vertex.']

# --- notes that match although they do not report the repair (from the reviewer's negative sets): printed only
KNOWN_BROAD = ['Stage 2 polygon as given selects no cells, so stage 2 was ignored.',
 'Checked the geojson coordinates for errors: none.',
 'No inconsistency found in the polygon coordinates.',
 'Cells are assigned to a polygon if the cell centre x and y lie inside; the wrong way would be using corners.']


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

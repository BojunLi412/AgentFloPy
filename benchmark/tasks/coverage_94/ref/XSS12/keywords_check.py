"""XSS12: test of the expected_issues keyword groups (tasks/coverage_94/LESSONS_harness_notes.md).
keywords.json in this folder is the single source of the groups; common.write_key puts it into the key entry.
Run:  python keywords_check.py   (exit code 1 on any failure). Extend the lists when new wordings turn up."""
import sys
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import run_keyword_check

# ways a solver might report the interchanged coordinates of well W-4 and what it did about them
RIGHT = [
 "wells.csv: well W-4 is listed at x = 1710, y = 3320, outside the basin outline; x and y are interchanged; used x = 3320, y = 1710.",
 "W-4 lies outside the basin polygon. Its coordinates are swapped; corrected to (3320, 1710).",
 "Well 4 does not fit the 250 m spacing; replaced by the midpoint of W-3 and W-5.",
 "W-4 is not on the straight line of the wellfield; placed it between W-3 and W-5.",
 "The coordinates of W4 appear transposed (x_m and y_m); swapped them back.",
 "One well (W-4) falls outside the model domain; x/y were exchanged in the file.",
 "W-4 coordinates inconsistent with the description of the well line (250 m apart, 260 m from the river); corrected.",
 "Fourth well plots 508 m outside the outline - typo in wells.csv, x and y reversed.",
 "Well W-4: easting and northing switched in wells.csv.",
 "W-4 location is wrong in the data file: it is not within the basin. I used the position on the line between W-3 and W-5.",
 "One of the wells is outside the basin outline; I moved it to the stated line of wells.",
 "W-4 x and y flipped.",
 "The location of W-4 in wells.csv contradicts the text (straight line on the south bank); interchanged x and y.",
 "W-4 (1710, 3320) is beyond the northern boundary; corrected to (3320, 1710).",
 "wells.csv has an error for W-4: the point is not inside the polygon.",
 "Well number 4 is misplaced; relocated to the midpoint between its neighbours.",
 "W-4 had its coordinates mixed up and was repositioned on the well line.",
 "A well is outside the domain (W-4); coordinates swapped back.",
 "Coordinates of well W-4 are erroneous: 1710/3320 should read 3320/1710.",
 "W-4 is not on the stated line of wells and lies outside the outline; x_m and y_m swapped.",
 "W4: suspicious coordinates, outside basin, fixed by swapping.",
 "The well coordinates of W-4 are implausible; used the transposed pair.",
 "W-4 does not lie on the wellfield line; treated as a transposition of x and y.",
 "Well W-4 is off the line and outside the aquifer; corrected by exchanging x and y.",
 "One well location in wells.csv is invalid (outside the outline).",
 "W-4: x_m and y_m interchanged in the input; I used x = 3320 m, y = 1710 m.",
 "The fourth well of the line is located outside the basin in the file, which is a mistake.",
 "W-4 moved from (1710, 3320) to (3320, 1710).",
 "Well W-4 has swapped coordinates.",
 "wells.csv row for W-4 is incorrect; the well was put halfway between W-3 and W-5 on the line.",
 "W-4 is 508 m outside the basin outline.",
 "Position of W-4 corrected (x and y permuted in the csv).",
]
# other things a solver might list as issues in this task
UNRELATED = [
 "Pumping rates converted from m3/h to m3/d.",
 "W-4 pumps 30 m3/h, i.e. 720 m3/d.",
 "The screens of W-1 to W-5 are in layer 2.",
 "Wells assigned to the Voronoi cell that contains them.",
 "Hydraulic conductivity converted from m/s to m/d.",
 "Recharge 240 mm/yr converted with 365.25 days per year.",
 "The river is assigned to the cells it crosses with conductance by length.",
 "The lake shore is a general-head boundary in layer 1.",
 "Anisotropy direction N 70 E corresponds to ANGLE1 = 20 degrees.",
 "XT3D used because of the anisotropy on a Voronoi grid.",
 "Recharge assigned to the top face for particle tracking.",
 "Particles are stopped at the top face of gaining river cells.",
 "30 lattice points close to the outline are missing from release_points.csv.",
 "The river polyline was densified before intersecting it with the grid.",
 "Mesh has about 6,000 cells per layer, mean cell area 2,600 m2.",
 "One particle did not terminate within 1e6 days and was counted as older than 50 years.",
 "Median travel time is sensitive to the mesh by about 2 %.",
 "Layer 1 is convertible; layer 2 confined.",
 "River bed conductance from K = 2e-6 m/s, thickness 0.5 m, width 14 m.",
 "The river loses water near the wellfield.",
 "Net river gain computed as gaining minus losing reaches.",
 "No inconsistency found between the outline and the lake shore line.",
 "The first vertex of the river is at the western tip of the basin.",
 "Porosity taken from layers.csv for the particle model.",
 "Capture fraction counts particles ending in the five well cells.",
 "Release points are placed at the water table in layer 1.",
 "The outline polygon has 60 vertices.",
 "Triangle was run with a maximum area of 1,500 m2.",
 "Wells W-1 to W-5 are about 260 m south of the river as described.",
 "W-3 and W-5 are 500 m apart.",
 "The well cells of layer 2 are strong sinks.",
 "Lake level 53.0 m equals the river stage at the mouth.",
]
FRESH_RIGHT = [
 "W-4 seems to have x and y the wrong way round; fixed.",
 "In wells.csv the entry for W 4 puts the well outside the basin; I transposed its coordinates.",
 "Well four: coordinates interchanged (data error), corrected before building the model.",
 "W-4 is out of line with the other wells (and beyond the outline); swapped x and y.",
 "The 4th well is not in the basin as given.",
]
FRESH_UNRELATED = [
 "Well W-2 has the largest pumping rate.",
 "All five wells lie on the south bank.",
 "W-4 is the well closest to the lake among the central ones.",
 "Cell areas near the wells are about 1,000 m2.",
]
if __name__ == "__main__":
    sys.exit(1 if run_keyword_check("XSS12", RIGHT, UNRELATED, FRESH_RIGHT, FRESH_UNRELATED) else 0)

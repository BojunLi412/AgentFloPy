We are assessing where dissolved fuel components beneath a former depot will end up. The water-table aquifer is a 2400 m (west-east) by 1600 m (south-north) rectangle; use x east and y north in metres from the SW corner. The aquifer base is at 10.0 m and the land surface (aquifer top) at 50.0 m; the aquifer is unconfined (water table roughly 20-27 m). Hydraulic conductivity is 10 m/d, except in a buried paleochannel occupying the band 650 m <= y <= 950 m across the full width, where K = 40 m/d. Effective porosity 0.25 everywhere. Areal recharge is 9 in/yr everywhere.
Boundaries: the west edge is held at 27.0 m. A river runs along the east edge and is represented in the easternmost column of cells: stage 20.0 m, river bottom 18.5 m, riverbed 1.0 m thick with vertical K 0.4 m/d, river width equal to the cell width. North and south edges are no-flow. Two fully penetrating wells pump continuously: supply well A at (1712.5, 812.5) at 20 US gpm, and a stock well B at (1240, 762.5) at 8 US gpm.
Use MODFLOW 6 (GWF + PRT), steady state, one layer of 25 m x 25 m cells (96 columns x 64 rows) aligned with the domain. The depot footprint is 500 <= x <= 700 m, 700 <= y <= 900 m: release one particle at time zero at the water table at every node of a 12.5 m lattice that starts 6.25 m inside the footprint edges (16 x 16 = 256 particles). A particle counts as captured by a well as soon as it enters the model cell containing that well; otherwise follow it until it leaves the aquifer.
Write answer.json with keys: frac_well_A and frac_well_B (fractions of the 256 particles captured by each well, 0-1), and median_travel_time_A_yr (median travel time from release to entering well A's cell for the particles captured by A, years of 365.25 d).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `frac_well_A`
- `frac_well_B`
- `median_travel_time_A_yr`

Compute every value from MODFLOW 6 output written by your own model run.

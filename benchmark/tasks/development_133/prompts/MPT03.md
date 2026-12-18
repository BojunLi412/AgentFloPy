Landfill leachate may reach a spring-fed creek or a municipal well on the far side of it. The confined sand aquifer (top 20.0 m, base 0.0 m, K = 18 m/d, effective porosity 0.30) underlies a 1500 m (x, west-east) by 1000 m (y, south-north) area, origin at the SW corner. Net recharge through the silty cap is 4 in/yr everywhere. Constant heads: 34.0 m along the west edge and 27.5 m along the east edge; north and south edges no-flow.
The creek rises at a spring at (806.25, 500) and flows north along the line x = 806.25 m to the north edge. It is fed only by groundwater and never loses water to the aquifer. Its water level falls linearly from 30.0 m at the spring to 28.5 m at the north edge (use the value at each creek cell's centre). Bed conductance per creek cell = bed K 0.3 m/d x creek width 6 m x creek length in the cell / bed thickness 0.5 m. The municipal well at (906.25, 506.25) pumps 400 US gpm.
Grid: a MODFLOW 6 DISV quadtree grid with 50 m base cells refined twice (to 12.5 m cells) in the band 700 <= x <= 1100 m (transition cells around the band are fine, e.g. gridgen with smoothing); the creek occupies the column of 12.5 m cells that contains x = 806.25 m (800-812.5 m) for y > 500 m. Single layer, steady state, GWF + PRT.
Landfill footprint: 250 <= x <= 450 m, 350 <= y <= 650 m. Release particles at time zero at mid-depth on a lattice of 8 columns x 24 rows (x = 262.5 + 25i, y = 356.25 + 12.5j). A particle that reaches a creek cell is considered discharged to the creek at that moment.
Write answer.json with keys frac_to_creek (fraction of the 192 particles discharged to the creek) and median_travel_time_creek_yr (median travel time to the creek of those particles, years of 365.25 d).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `frac_to_creek`
- `median_travel_time_creek_yr`

Compute every value from MODFLOW 6 output written by your own model run.

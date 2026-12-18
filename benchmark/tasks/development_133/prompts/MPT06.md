A former plating shop sits on the west side of a fault that crosses a confined sandstone aquifer; the town well is on the east side. The fault's gouge zone behaves as a thin low-permeability barrier: 1.8 m wide with K = 0.05 ft/d. Its trace is the straight line from (600, 0) to (900, 1000) (x east, y north, metres, origin at the SW corner of a 1500 m x 1000 m model area) and it cuts the full aquifer thickness.
Aquifer: top 15.0 m, base 0.0 m, confined, K = 20 m/d, effective porosity 0.25. Constant heads 25.0 m along the west edge and 22.0 m along the east edge; north and south edges no-flow; no recharge. The well at (1110, 470) pumps 650 m3/d, fully penetrating.
MODFLOW 6 GWF + PRT, steady state, one layer of 20 m x 20 m cells (75 x 50); represent the fault with the HFB package on every cell face that separates two cells whose centres lie on opposite sides of its trace, and, because this staircase of faces is longer than the straight trace, multiply the gouge's hydraulic characteristic (K / width) by trace length / total length of those faces, so that the barrier passes the same flow as the straight fault would. Source area 200 <= x <= 300 m, 450 <= y <= 550 m: release one particle at time zero at mid-depth at every node of a 10 m lattice starting 5 m inside the edges (100 particles); a particle is captured when it enters the well cell.
Write answer.json with keys median_travel_time_yr and first_arrival_yr: the median and the minimum travel time from release to the well cell over the 100 particles, in years of 365.25 d.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `median_travel_time_yr`
- `first_arrival_yr`

Compute every value from MODFLOW 6 output written by your own model run.

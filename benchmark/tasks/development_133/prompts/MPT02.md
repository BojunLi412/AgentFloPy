A solvent spill occurred on the surface of a leaky two-aquifer system, and a public supply well screened in the lower aquifer is 1 km downgradient. Model area 2000 m (x, west-east) by 1200 m (y, south-north), origin at the SW corner, 20 m x 20 m cells, four MODFLOW 6 layers:
- layer 1, upper sand, 30.0 to 18.0 m, unconfined, Kh 15 m/d, Kv 1.5 m/d, effective porosity 0.30;
- layer 2, silty clay aquitard, 18.0 to 15.0 m, Kh = Kv = 0.01 ft/d, effective porosity 0.42;
- layers 3 and 4, lower sand, 15.0 to 8.0 m (Kh 30 m/d, Kv 3 m/d) and 8.0 to 0.0 m (Kh 6 m/d, Kv 0.6 m/d), effective porosity 0.25.
Constant heads in all four layers: 29.0 m along the west edge (first column) and 24.0 m along the east edge (last column); north and south edges no-flow. Recharge 300 mm/yr on every cell between the two boundary columns; recharge infiltrates across the water table.
The supply well at (1310, 610) is a 0.15 m radius well screened over the whole lower sand (0 to 15 m), pumping 500 m3/d; represent it with the MAW package (THIEM, connections in layers 3 and 4). Steady state, GWF + PRT.
The spill footprint is 300 <= x <= 400 m, 800 <= y <= 900 m. Release one particle at time zero at the water table at every node of a 5 m lattice starting 2.5 m inside the footprint edges (20 x 20 = 400 particles). A particle is captured when it enters any model cell connected to the well.
Write answer.json with keys frac_captured (fraction of the 400 particles captured, 0-1) and median_travel_time_yr (median time from release to first entering a well cell, for captured particles, years of 365.25 d).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `frac_captured`
- `median_travel_time_yr`

Compute every value from MODFLOW 6 output written by your own model run.

For a source-water assessment we need the land area whose recharge feeds a partially penetrating supply well, and the median age of the water it pumps.
Model area 2500 m (x, west-east) by 2000 m (y, south-north), origin at the SW corner, 25 m x 25 m cells, four MODFLOW 6 layers:
- layer 1, upper sand: top 40.0 m (land surface), bottom 24.0 m, unconfined, Kh 12 m/d, Kv 1.2 m/d;
- layer 2, silt: 24.0 to 20.0 m, Kh 0.4 m/d, Kv 0.04 m/d;
- layer 3, sand: 20.0 to 8.0 m, Kh 25 m/d, Kv 2.5 m/d;
- layer 4, sand: 8.0 to -10.0 m, Kh 25 m/d, Kv 2.5 m/d.
The site report lists effective porosity 0.30 / 0.40 / 0.25 / 0.25 and specific yield 0.18 / 0.08 / 0.15 / 0.15 for layers 1-4. Recharge is 10 in/yr over the whole model and infiltrates across the water table. The west, north and south edges are no-flow. A river runs along the east edge, in layer 1 of the easternmost column: stage 27.0 m, bottom 25.5 m, conductance 400 m2/d per cell. The supply well at (1212.5, 1012.5) is screened from 8 to 20 m (layer 3 only) and pumps 1200 m3/d. Steady state, GWF + PRT.
Release one particle at time zero at the water table at the centre of every layer-1 cell except the river column (79 x 80 particles). A particle is captured when it enters the well cell.
Write answer.json with keys contributing_area_ha (total plan area, in hectares, of the cells whose particle is captured) and median_travel_time_yr (median travel time of the captured particles from the water table to the well cell, years of 365.25 d).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `contributing_area_ha`
- `median_travel_time_yr`

Compute every value from MODFLOW 6 output written by your own model run.

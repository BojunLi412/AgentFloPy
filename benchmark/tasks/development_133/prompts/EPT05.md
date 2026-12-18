Leakage from a lined lagoon reaches a deep gravel aquifer through a layered sequence, and we need the advective travel time across the fine-grained units. Use a 1-D vertical MODFLOW 6 column (one 1 m x 1 m cell per layer, GWF + PRT, steady state) with one layer per unit:
1. sand, 30.0 to 22.0 m, vertical K 0.012 cm/s, effective porosity 0.32;
2. clay, 22.0 to 19.0 m, vertical K 0.0028 ft/d, effective porosity 0.42;
3. silt, 19.0 to 13.0 m, vertical K 0.04 m/d, effective porosity 0.38;
4. gravel, 13.0 to 3.0 m, vertical K 50 m/d, effective porosity 0.25.
Horizontal K is ten times vertical K in every unit (it does not matter for a column). The head is held at 29.0 m in the sand layer and at 17.0 m in the gravel layer (constant-head cells in layers 1 and 4).
Release one particle at the top of the clay (z = 22.0 m) at time zero and track it down until it enters the gravel layer.
Write answer.json with key travel_time_yr: travel time from the top of the clay to the top of the gravel, in years of 365.25 days.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `travel_time_yr`

Compute every value from MODFLOW 6 output written by your own model run.

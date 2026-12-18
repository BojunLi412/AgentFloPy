A farmer's well field sits on a narrow strip aquifer that is recharged by rain and drains to a river. The strip runs 1500 m from a groundwater divide (x = 0, no flow) to the river (x = 1500 m). Treat it as a single layer with constant saturated thickness: top 25.0 m, base 0.0 m, confined-type layer (the water table varies little). K = 8 m/d, effective porosity 0.28, areal recharge 180 mm/yr applied uniformly to every cell.
Build a MODFLOW 6 GWF + PRT model with one row (10 m wide) and 150 columns of 10 m. The river is a constant head of 20.0 m in the last column (cell centre x = 1495 m). Use one steady-state stress period 100 years long. Release one particle at x = 305 m, mid-depth, at time zero, and track it until it enters the river cell.
Write answer.json with key travel_time_yr: travel time from release until the particle enters the river cell, in years of 365.25 days.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `travel_time_yr`

Compute every value from MODFLOW 6 output written by your own model run.

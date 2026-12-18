For a wellhead-protection plan we need the 2-year and 10-year time-of-travel distances upgradient of a municipal well. The valley-fill aquifer is unconfined (base 0.0 m, land surface 45.0 m, water table near 25-30 m) and covers 3000 m (x, west-east, along the valley axis) by 2000 m (y), origin at the SW corner. K is 30 m/d parallel to the valley axis (east-west) and 10 m/d across it (north-south); effective porosity 0.20; recharge is negligible. Constant heads 30.0 m along the west edge and 26.0 m along the east edge; north and south edges no-flow. The well at (2010, 1010) pumps 0.35 MGD (million US gallons per day), fully penetrating.
MODFLOW 6, steady state, one layer of 20 m x 20 m cells. You may use backward tracking (PRT on reversed flows) or forward tracking.
Write answer.json with keys tot_distance_2yr_m and tot_distance_10yr_m: the distance (m) from the centre of the well cell, measured westward along y = 1010 m, of the point from which groundwater takes exactly 2 years (resp. 10 years, 365.25 d) to reach the well cell.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `tot_distance_2yr_m`
- `tot_distance_10yr_m`

Compute every value from MODFLOW 6 output written by your own model run.

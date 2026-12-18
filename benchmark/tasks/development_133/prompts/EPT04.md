A town well sits in a uniform regional flow field and we want to know what share of a 1 km wide band of groundwater it captures. The confined aquifer is a 3000 m x 3000 m square (x east, y north, origin at the SW corner), top 15.0 m, base 0.0 m, isotropic K = 82 ft/d, effective porosity 0.25. Constant heads: 30.0 m along the whole west edge and 24.0 m along the whole east edge (applied in the first and last column); north and south edges are no-flow. The well at (1510 m, 1510 m) pumps 82.5 US gpm, fully penetrating.
MODFLOW 6 GWF + PRT, one layer, 20 m x 20 m cells (150 x 150), one steady-state stress period 100 years long. Release 200 particles at time zero at x = 510 m, mid-depth, at y = 1012.5 + 5k m for k = 0..199. A particle counts as captured if it ends in the well cell.
Write answer.json with key capture_fraction: the fraction of the 200 particles captured by the well (0-1).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `capture_fraction`

Compute every value from MODFLOW 6 output written by your own model run.

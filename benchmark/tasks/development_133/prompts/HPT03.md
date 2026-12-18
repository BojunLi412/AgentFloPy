An irrigation well draws from an unconfined alluvial aquifer only during the growing season, and a septic field upgradient has been discharging for years. We want to know what share of septic-field water the well picks up.
Aquifer: 1600 m (x, west-east) by 1000 m (y, south-north), origin at the SW corner; base 10.0 m, land surface 50.0 m; unconfined; K = 15 m/d; specific yield 0.15; specific storage 1e-5 1/m; effective porosity 0.25. Constant heads 40.0 m along the west edge and 36.0 m along the east edge; north and south edges no-flow; no recharge. Start from steady-state conditions without pumping.
Simulate 6 years of 365 days starting on 1 January, each year split into Jan-Mar (90 d), Apr-Sep (183 d) and Oct-Dec (92 d). The well at (1010, 510) pumps only from April to September: 150 acre-feet per season, at a constant rate during those 183 days, and is off the rest of the year.
MODFLOW 6 GWF + PRT, one layer of 20 m x 20 m cells (80 x 50), time steps of about 10 days. The septic field occupies the nine cells with centres x = 610, 630, 650 m and y = 490, 510, 530 m; a batch of nine particles (one at the water table at each of those cell centres) is released every 30 days from day 0 to day 1080 inclusive (37 batches, 333 particles); no releases after day 1080. A particle is captured if it is in the well cell at any time while the well is pumping (one that drifted into the cell during an off-season and is still there when pumping resumes is captured at that moment); a particle that is still being tracked at the end of year 6 is not captured. Track all particles to the end of year 6.
Write answer.json with keys frac_captured (captured particles / 333) and mean_travel_time_d (mean time from release to capture over the captured particles, days).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `frac_captured`
- `mean_travel_time_d`

Compute every value from MODFLOW 6 output written by your own model run.

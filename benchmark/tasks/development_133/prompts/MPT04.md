A new supply well was switched on in an unconfined sand aquifer, and six months later a nitrate front was mapped along a north-south transect upgradient of it. We need to know how much of that front the well will draw in during its first six years of pumping.
Aquifer: 2000 m (x, west-east) by 1500 m (y, south-north), origin at the SW corner; base 0.0 m, top 35.0 m; unconfined; K = 8 m/d; specific yield 0.20; specific storage 2e-5 1/m; effective porosity 0.28. Constant heads 22.0 m along the west edge and 18.0 m along the east edge; north and south edges no-flow; no recharge. Before pumping the system is at steady state. The well at (1210, 750) pumps 900 m3/d continuously from time zero for 6 years (years of 365.25 d).
MODFLOW 6 GWF + PRT, one layer of 20 m x 20 m cells (100 x 75). The front is represented by 121 particles at x = 810 m, y = 450, 455, ..., 1050 m, at the water table, released 0.5 years after pumping started. Track them until the end of the 6-year pumping period; a particle is captured when it enters the well cell.
Write answer.json with keys frac_captured (fraction of the 121 particles captured by the end of year 6) and first_arrival_yr (travel time of the first particle to reach the well cell, measured from its release, in years).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `frac_captured`
- `first_arrival_yr`

Compute every value from MODFLOW 6 output written by your own model run.

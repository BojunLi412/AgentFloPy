We are designing a recovery well to stop a TCE plume from reaching a river and need the smallest pumping rate that does the job.
Site: unconfined alluvial aquifer, 1800 m (x, west-east) by 1200 m (y, south-north), origin at the SW corner; base 5.0 m, land surface 45.0 m. K is 40 ft/d for x < 1000 m and 25 m/d for x > 1000 m; effective porosity 0.22; recharge 8 in/yr everywhere. The west edge is a constant head of 31.0 m. The river runs along the east edge and occupies the whole easternmost column of cells: stage 25.0 m, bottom 23.0 m, separated from the aquifer by a 2.0 m silty bed with vertical K 0.1 m/d. North and south edges no-flow. A domestic well at (750, 470) pumps 3 US gpm. The recovery well will be at (910, 610); both wells are fully penetrating.
MODFLOW 6 GWF + PRT, steady state, one layer of 20 m x 20 m cells (90 x 60). The plume is represented by 200 particles released at the water table on a lattice x = 507.5 + 15i (i = 0..9), y = 457.5 + 15j (j = 0..19). A particle that enters the cell of either well is captured by that well; any other particle is followed to its end.
Find the minimum recovery-well rate (m3/d) for which every one of the 200 particles is captured by one of the two wells (none reaches the river), to within 1 %. Write answer.json with key q_min_m3_per_d.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `q_min_m3_per_d`

Compute every value from MODFLOW 6 output written by your own model run.

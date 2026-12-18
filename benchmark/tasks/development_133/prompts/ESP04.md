A confined sand aquifer 20 m thick (top 20 m, bottom 0 m; K = 25 m/d; storativity 2.0e-4) is in full hydraulic contact with a river. Before a flood, river and aquifer are both at 0.0 m. During the flood the river stage rises steadily from 0.0 m at t = 0 to 2.4 m at t = 2.0 days and then stays at 2.4 m. Model it in MODFLOW 6 as 1-D flow perpendicular to the river in a semi-infinite aquifer: the river is a specified head whose cell centre is at x = 0, the model extends at least 40 km inland, cells are 25 m (or finer) and time steps 0.01 d (or shorter); drive the river head with a MODFLOW 6 time series and record the monitoring well at x = 1,500 m with the OBS utility. Report head_rise_obs_day1p5_m and head_rise_obs_day4_m: the rise of head at the monitoring well above its pre-flood level at t = 1.5 d and t = 4.0 d (m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `head_rise_obs_day1p5_m`
- `head_rise_obs_day4_m`

Compute every value from MODFLOW 6 output written by your own model run.

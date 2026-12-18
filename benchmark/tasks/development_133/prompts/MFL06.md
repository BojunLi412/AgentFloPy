A county wants to use a rectangular stormwater infiltration basin for managed aquifer recharge and needs the groundwater mound predicted to check separation from the basin floor. The basin footprint is 100 m (east-west) by 200 m (north-south), centred at the origin of our local coordinates (x east, y north). For 30 days it receives 1.5 acre-feet of water per day, all of which infiltrates uniformly over the footprint and reaches the water table immediately; then delivery stops and the mound decays. The aquifer is an unconfined, homogeneous, isotropic sand with K = 40 ft/d, specific yield 0.15 and specific storage 2e-5 1/m, resting on horizontal bedrock at elevation 0 m; ground surface (model top) is at 30 m. The pre-project water table is flat at 10.0 m and there is no regional flow. Model a 5000 m x 5000 m area centred on the basin with the head fixed at 10.0 m on its outer edges (far enough to have no influence), with cells of 5 m or less over and around the basin (the basin edges should coincide with cell edges) and time steps fine enough for 1% accuracy (e.g. 30 geometrically increasing steps per stress period). Report the rise of the water table above 10.0 m, in metres: at the basin centre at the end of the 30-day recharge period (key rise_center_30d_m), at the basin centre 15 days after delivery stops, i.e. day 45 (key rise_center_45d_m), and at an observation well 200 m east of the basin centre at day 45 (key rise_obs_45d_m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `rise_center_30d_m`
- `rise_center_45d_m`
- `rise_obs_45d_m`

Compute every value from MODFLOW 6 output written by your own model run.

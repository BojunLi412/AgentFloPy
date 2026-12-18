We need to calibrate the lakebed of Kettle Pond, a seepage lake with no surface outlet, before using the model for drawdown scenarios. Please set up a steady-state MODFLOW 6 model with the Lake (LAK) package and find the hydraulic conductivity of the lakebed sediment that reproduces the observed lake level.

Grid: 2,000 m by 2,000 m with uniform 50 m cells (40 rows, 40 columns; row 1 north, column 1 west) and three layers: layer 1 from the land surface at 100.0 m to 94.0 m (sand, horizontal K = 5 m/d); layer 2 from 94.0 m to 88.0 m (clayey till, horizontal K = 0.1 m/d); layer 3 from 88.0 m to 40.0 m (outwash, horizontal K = 20 m/d). In every layer the vertical K is one tenth of the horizontal K. All layers are convertible. The west edge (column 1, all layers) is held at 99.0 m and the east edge (column 40, all layers) at 95.0 m; north and south edges are no-flow. Recharge on land is 8 in/yr (365.25 d/yr). A supply well at row 21, column 33 pumps 250 gpm from layer 3.

Lake basin: the pond footprint is rows 14-27, columns 14-27 (14 x 14 cells). Over the whole footprint the basin is excavated through layer 1 (floor at 94.0 m), and in a central deep basin (rows 18-23, columns 18-23) it is also cut through the till of layer 2, so the deep floor is at 88.0 m on top of the outwash. Connect the lake to the aquifer through each floor cell to the aquifer cell directly beneath it, and through the basin walls to the aquifer cells at the same level that share an edge with the basin (the walls lie on cell edges; no diagonal connections). A uniform 0.6 m layer of lake sediment covers the whole floor and walls; its hydraulic conductivity (the same everywhere) is the unknown to calibrate.

Lake water balance terms: a creek delivers a steady 1.0 cfs; precipitation on the lake is 30 in/yr; Class-A pan evaporation at the nearby station is 52 in/yr and the pan coefficient for the lake is 0.70.

Observation: the long-term average reading on the lake's staff gauge is 4.52 ft, and the gauge zero is surveyed at 97.00 m.

Find the lakebed sediment hydraulic conductivity that makes the simulated steady lake stage match the observation, and report it together with the resulting net seepage loss from the lake to the aquifer.

Write answer.json with keys: lakebed_k_m_per_d (calibrated sediment hydraulic conductivity, m/d) and lake_seepage_loss_m3_per_d (net lake-to-aquifer seepage at the calibrated state, m3/d, positive for loss).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `lakebed_k_m_per_d`
- `lake_seepage_loss_m3_per_d`

Compute every value from MODFLOW 6 output written by your own model run.

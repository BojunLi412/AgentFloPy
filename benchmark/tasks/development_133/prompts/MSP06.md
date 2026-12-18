Two existing MODFLOW 6 models must be coupled vertically in one simulation with a GWF-GWF exchange: a detailed shallow model of a tile-drained farm sits directly on top of a regional model of the aquitard and the deep aquifer. Both cover the same 2 km x 2 km square (origin at the south-west corner, x east, y north). Shallow model: 40 x 40 cells of 50 m, one unconfined layer (top 20 m, bottom 10 m), Kh 4 m/d, Kv 0.8 m/d, recharge 180 mm/yr, tile drains in every cell at elevation 18.8 m with a drain leakance of 0.05 1/d per unit of drained plan area; its sides are no-flow. Regional model: 20 x 20 cells of 100 m, layer 1 aquitard (top 10 m, bottom 4 m; Kh 0.02, Kv 0.0008 m/d), layer 2 aquifer (4 m to -30 m; Kh 25, Kv 2.5 m/d; treat both as confined); the perimeter cells of layer 2 are held at 18.0 m and a well at (750, 1250) pumps 15 L/s from layer 2. The base of the shallow model is the top of the aquitard. Steady state. Report tile_drain_outflow_m3_per_d (total tile-drain discharge, m3/d, positive) and head_deep_obs_m (layer-2 head in the cell containing the monitoring well at (1150, 1050), m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `tile_drain_outflow_m3_per_d`
- `head_deep_obs_m`

Compute every value from MODFLOW 6 output written by your own model run.

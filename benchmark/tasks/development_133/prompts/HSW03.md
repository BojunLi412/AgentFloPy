Check ponding at a curb inlet on a parking lot during a design storm, using the MODFLOW 6 Overland Flow (OLF) model on a triangular DISV2D mesh. A develop MODFLOW 6 build that supports CHF/OLF is at /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0+67116fb); the 6.8.1 release refuses these models and flopy 3.11 has no CHF/OLF classes, so the CHF/OLF input files have to be written directly. Build the model in metres and seconds.
- Lot: x = 0-120 m, y = 0-80 m. Surface elevation z = 10 + 0.015 x + 0.010 |y - 45| (m). Manning's n = 0.016 s m^-1/3. Dry at t = 0.
- Mesh: divide the lot into 10 m x 10 m squares and split every square along its south-west to north-east diagonal into two triangles (192 cells). Cell bottom = z at the triangle centroid.
- The inlet is on the west edge in the square x = 0-10 m, y = 40-50 m: water drops freely into the inlet box over a 0.6-m-long opening (free overfall, inlet never surcharges). Apply it to the triangle of that square that touches the west edge (vertices (0,40), (0,50), (10,50)). All other edges are closed.
- Rain (uniform, constant within each block): 20 mm/h for 0-10 min, 50 mm/h for 10-20 min, 100 mm/h for 20-30 min, no rain afterwards. Simulate 60 min.
- Choose time steps so the results below are converged to better than 1 % in depth and 0.2 min in duration.
Write answer.json with exactly these keys: max_depth_at_inlet_m = maximum water depth in the inlet triangle during 0-60 min (m); duration_depth_above_5cm_min = time from when the depth in the inlet triangle first rises above 0.05 m until it last falls below 0.05 m (minutes; interpolate linearly between saved time steps).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `max_depth_at_inlet_m`
- `duration_depth_above_5cm_min`

Compute every value from MODFLOW 6 output written by your own model run.

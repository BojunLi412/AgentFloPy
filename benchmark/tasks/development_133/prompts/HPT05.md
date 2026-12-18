A riverbank-filtration well is planned next to a river, and the water utility asks two things: what share of the pumped water will be river water, and how fast river water can reach the well.
Model area 1200 m (x, west-east) by 800 m (y, south-north), origin at the SW corner. The alluvial aquifer is confined beneath floodplain silt (not modelled) and has two MODFLOW 6 layers: upper sand from 18.5 m to 8.0 m (Kh 35 m/d, Kv 3.5 m/d, effective porosity 0.28) and lower gravel from 8.0 m to 0.0 m (Kh 70 m/d, Kv 7 m/d, effective porosity 0.25). The river occupies the strip 740 <= y <= 800 m along the whole north edge and its bed sits directly on top of the upper sand: stage 20.0 m, river bottom 18.5 m, bed 0.6 m thick with vertical K 1.0 ft/d; conductance of a river cell = bed K x (cell area inside the river strip) / bed thickness. Land-side groundwater enters along the south edge, where the head is 21.0 m in both layers. The east and west edges are no-flow. The well at (605, 605) is screened in the lower gravel only and pumps 4000 m3/d.
Grid: a DISV quadtree grid with 40 m base cells refined twice (10 m cells) in the strip y >= 680 m and in the box 450 <= x <= 750 m, 450 <= y <= 760 m (both layers). Steady state.
1) River-water fraction: assign concentration 1 to water entering from the river and 0 to land-side water and report the steady-state concentration of the pumped water (= fraction of river water).
2) Fastest river-to-well travel time: release one particle at time zero on the riverbed (top of the upper sand) at the centroid of the river-covered part of every river cell, and report the shortest time for any of them to enter the well cell.
Write answer.json with keys river_fraction (0-1) and min_travel_time_d (days).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `river_fraction`
- `min_travel_time_d`

Compute every value from MODFLOW 6 output written by your own model run.

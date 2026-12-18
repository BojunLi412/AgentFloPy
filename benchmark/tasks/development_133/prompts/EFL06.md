For a water-supply screening study on a small, nearly circular coral-sand island (radius 1200 m), I need the steady water-table elevation of the freshwater mound before any pumping. Treat the island as a circle of radius 1200 m whose shoreline is a fixed-head boundary at 0.0 m (mean sea level; ignore density effects). The aquifer is an unconfined, homogeneous, isotropic sand with hydraulic conductivity 1.736e-4 m/s, underlain by an impermeable limestone surface at -10.0 m; use a model top of 20.0 m. Net recharge is 10 inches per year, uniform over the island (use 365 days per year). Build a single-layer steady-state MODFLOW 6 model on a DISV (unstructured, e.g. Voronoi or triangular) grid that follows the circular shoreline with a polygon of at least 128 vertices and has cells no larger than about 25 m across; put the fixed-head cells on the shoreline. Report the water-table elevation at the island centre (key h_center_m) and the average water-table elevation on the circle of radius 600 m from the centre (key h_r600_m), both in metres above sea level.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `h_center_m`
- `h_r600_m`

Compute every value from MODFLOW 6 output written by your own model run.

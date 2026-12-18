We want to check radial travel times to a production well with an unstructured MODFLOW 6 grid. The aquifer is confined, 15 m thick (top 15.0 m, base 0.0 m), K = 20 m/d, effective porosity 0.25, and there is no regional gradient or recharge. The model domain is a circle of radius 300 m centred on the well at (0, 0); hold the head at 50.0 m in all cells along the circular outer boundary. The well pumps 12 L/s from the cell that contains (0, 0).
Use a DISV grid (e.g. a Voronoi grid built from a triangulation) that is fine near the well: cell size of about 1-1.5 m within 10 m of the well, no more than about 6 m out to 60 m, and no more than about 25 m elsewhere. Steady state, GWF + PRT.
Release 24 particles at mid-depth on the circle of radius 100 m around the well, at polar angles 0, 15, 30, ..., 345 degrees (measured counter-clockwise from the +x axis), at time zero, and track each until it enters the well cell.
Write answer.json with key mean_travel_time_d: the mean of the 24 travel times (release to entry into the well cell), in days.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `mean_travel_time_d`

Compute every value from MODFLOW 6 output written by your own model run.

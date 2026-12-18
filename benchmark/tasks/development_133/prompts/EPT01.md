I need a quick advective travel-time estimate for a strip of confined aquifer between two drainage canals. The strip is 600 m long (x from 0 at the west canal to 600 m at the east canal) and 10 m wide; flow is one-dimensional along x. The aquifer top is at 20.0 m and its base at 8.0 m (12 m thick, fully saturated and confined). From x = 0 to 250 m the material is a clean sand with K = 2.5e-4 m/s and effective porosity 0.30; from 250 m to 600 m it is a silty sand with K = 40 ft/d and effective porosity 0.22. Steady state.
Model it with MODFLOW 6 (GWF + PRT) as one layer, one row and 120 columns of 5 m. Hold the head at 48.0 m in the first (westernmost) column and at 44.5 m in the last (easternmost) column with constant-head cells. Release one particle at x = 20 m, mid-width, mid-depth (z = 14 m) at time zero and track it until it enters the east constant-head cell.
Write answer.json with key travel_time_yr: the particle travel time from release until it enters the east constant-head cell, in years of 365.25 days.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `travel_time_yr`

Compute every value from MODFLOW 6 output written by your own model run.

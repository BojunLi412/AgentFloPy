We operate the Cedar Hollow irrigation storage reservoir and want a MODFLOW 6 Lake (LAK) package model of its long-term steady operating level. The reservoir is a rectangular basin, 600 m long by 400 m wide, with vertical concrete side walls and a flat floor at elevation 100.0 m; the floor is lined with a geomembrane, so treat seepage to the underlying ground as zero (you still need some groundwater-flow model underneath for LAK to attach to; any simple one is fine). Inflow from the supply canal is steady at 2.2 cfs. Precipitation on the water surface averages 38 in/yr and open-water evaporation averages 52 in/yr (use 365.25 days per year). The only outflow is a rectangular sharp-crested overflow weir with crest elevation 103.2 m and crest length 1.5 ft that discharges to a waste channel (water leaving the system). Use the standard sharp-crested weir relation Q = (2/3)·Cd·b·sqrt(2g)·H^1.5 with Cd = 0.61, b the crest length and H the water level above the crest. Run the model in metres and days, steady state, and report the steady reservoir water-surface elevation and the weir discharge.

Write answer.json with keys: reservoir_stage_m (water-surface elevation, m) and weir_outflow_L_per_s (weir discharge, L/s).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `reservoir_stage_m`
- `weir_outflow_L_per_s`

Compute every value from MODFLOW 6 output written by your own model run.

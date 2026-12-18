A herbicide was applied to a field once a year for three years, and we want to know when it reaches a supply well, accounting for linear sorption with an advective (particle) model.
Model area 1500 m (x, west-east) by 800 m (y, south-north), origin at the SW corner, 10 m x 10 m cells, two MODFLOW 6 layers:
- layer 1, sand: 30.0 to 15.0 m, unconfined, Kh 18 m/d, Kv 1.8 m/d, porosity 0.32, dry bulk density 1750 kg/m3, herbicide Kd 0.12 L/kg;
- layer 2, sand: 15.0 to 0.0 m, Kh 10 m/d, Kv 1.0 m/d, porosity 0.28, dry bulk density 1850 kg/m3, Kd 0.05 L/kg.
Constant heads in both layers: 27.0 m on the west edge, 23.0 m on the east edge; north and south edges no-flow. Recharge 250 mm/yr on all cells between the boundary columns, entering across the water table. The supply well at (905, 405) is screened in layer 2 only and pumps 800 m3/d. Flow is steady; represent the three application years with three 365-day stress periods.
Field: 300 <= x <= 500 m, 300 <= y <= 500 m. Each application is represented by 64 particles at the water table on a 25 m lattice (x, y = 312.5 + 25k, k = 0..7), released on day 0, day 365 and day 730 (192 particles). Retard each particle's velocity with the linear-sorption retardation factor of the layer it is in. A particle reaches the well when it enters the well cell; follow every particle until it does or leaves the model, even after the three years.
Write answer.json with keys median_travel_time_yr and first_arrival_yr: the median and the minimum travel time from each particle's own release to the well cell over all 192 particles, in years of 365.25 d.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `median_travel_time_yr`
- `first_arrival_yr`

Compute every value from MODFLOW 6 output written by your own model run.

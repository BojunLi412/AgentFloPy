The town of Alder Springs is siting its new supply well 400 m downgradient of an irrigated vegetable field and wants to know when nitrate from the field will show up in the pumped water. Please build a MODFLOW 6 model (groundwater flow with the UZF package for the unsaturated zone, groundwater transport with the matching unsaturated-zone and multi-aquifer-well transport packages) and report the results below.

Grid: 2,000 m west-east (x = 0 to 2,000 m) by 1,200 m south-north (y = 0 to 1,200 m), 20 m x 20 m cells (60 rows x 100 columns), three layers:
- Layer 1: land surface at 120 m down to 85 m, unconfined sand, Kh = 20 m/d, Kv = 2 m/d, specific yield 0.25, specific storage 1e-5 1/m.
- Layer 2: 85 m to 65 m, sand, Kh = 20 m/d, Kv = 2 m/d, specific storage 1e-5 1/m, treated as confined.
- Layer 3: 65 m to 30 m, gravelly sand, Kh = 35 m/d, Kv = 3.5 m/d, specific storage 1e-5 1/m, treated as confined.
In all three layers the westernmost column of cells is fixed at 98.0 m and the easternmost at 94.0 m; the north and south edges are no-flow. The water table therefore sits roughly 22-26 m below land surface.

Unsaturated zone (every land-surface cell): vertical saturated K 0.6 m/d, residual water content 0.05, saturated water content 0.35, Brooks-Corey exponent epsilon = 7, surface depression depth 0.1 m, initial water content 0.15; no evapotranspiration is simulated (infiltration rates are net of crop use). Before the project, net infiltration was 4 in/yr everywhere and the well did not exist; start from the steady-state heads of that condition (a short steady-state first stress period is fine).

From time zero (end of the steady-state period) the field, 500 m < x < 900 m and 400 m < y < 800 m, receives a net infiltration of 18 in/yr carrying 155 mg/L nitrate (reported by the lab as NO3); everywhere else stays at 4 in/yr of nitrate-free water. Also from time zero the supply well pumps 250 US gal/min. It is at the centre of the cell at (x, y) = (1,310 m, 610 m), has a 0.2 m radius, is screened from 85 m to 30 m (layers 2 and 3; Thiem well-to-cell conductance, no skin) and its bottom is at 30 m. Pumping and irrigation then continue unchanged for 40 years. Flow must be simulated as transient after time zero.

Transport: no nitrate anywhere at time zero (aquifer and unsaturated zone); porosity 0.30 in all layers; dispersivity 10 m longitudinal, 1 m horizontal transverse, 0.1 m vertical transverse; no sorption, decay or diffusion; TVD advection; monthly time steps.

Report in answer.json, with nitrate expressed as mg/L nitrate-N (NO3-N):
- pumped_no3n_20yr_mg_per_L: nitrate-N concentration of the water discharged by the supply well (the mix of everything it draws) 20 years after time zero, in mg/L
- time_exceed_3mgL_yr: time after time zero at which the pumped water first exceeds 3.0 mg/L nitrate-N, in years (interpolate linearly between monthly results)

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `pumped_no3n_20yr_mg_per_L`
- `time_exceed_3mgL_yr`

Compute every value from MODFLOW 6 output written by your own model run.

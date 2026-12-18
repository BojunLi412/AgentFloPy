An abandoned irrigation well on the Hollister property is suspected of draining perchlorate-contaminated water from the shallow sand into the deeper gravel aquifer that supplies the town. Before we pay for a well-abandonment program, please quantify the problem with a MODFLOW 6 flow + transport model and report the numbers below.

Model area 1,200 m west-east (x = 0 to 1,200 m) by 800 m south-north (y = 0 to 800 m), 10 m x 10 m cells (80 rows x 120 columns), three layers, all treated as confined (constant saturated thickness):
- Layer 1, upper sand, 48 m to 30 m (it lies under a clay cap and stays fully saturated): Kh = 40 ft/d, Kv = 4 ft/d, porosity 0.30.
- Layer 2, clay aquitard, 30 m to 20 m: Kh = 0.03 m/d, Kv = 1e-4 m/d, porosity 0.45.
- Layer 3, lower gravel, 20 m to -5 m: Kh = 150 ft/d, Kv = 15 ft/d, porosity 0.25.
Boundaries: in the westernmost column of cells the upper sand is held at 51.0 m and the lower gravel at 45.0 m; in the easternmost column the upper sand is held at 49.0 m and the lower gravel at 39.0 m. The clay layer has no fixed heads, and the north and south edges are no-flow. Groundwater flow is steady.

Perchlorate: the upper sand contains 60 ug/L everywhere at time zero and water entering it across the western boundary carries 60 ug/L; the clay and the gravel start clean and their boundary inflow is clean. Dispersivities: longitudinal 5 m, horizontal transverse 0.5 m, vertical transverse 0.05 m; no sorption, decay or diffusion. Use the TVD advection scheme and monthly time steps for 10 years.

The abandoned well is at the centre of the cell at (x, y) = (405 m, 405 m). It has an 8-inch-diameter casing in a borehole with a 3-inch-thick gravel pack around the casing, is screened over the full thickness of the upper sand (48 m to 30 m) and the full thickness of the lower gravel (20 m to -5 m), is blank and grouted through the clay, and its bottom is at -5 m. It is not pumped. Iron encrustation has clogged the upper screen: the pack annulus opposite the upper sand has an effective K of 0.1 m/d, while the pack opposite the lower gravel is clean with K = 150 m/d. For each screened interval, compute the well-aquifer conductance as the radial Thiem loss in the aquifer (from the cell to the well) plus the additional loss across the gravel-pack annulus relative to the aquifer (the MNW2-style skin). Flow up or down inside the casing is unrestricted.

A monitoring well screened across the lower gravel sits 150 m east of the abandoned well, at the centre of the cell at (555 m, 405 m). Report in answer.json:
- bore_downflow_m3_per_d: steady flow of water down the abandoned well from the upper sand into the lower gravel, in m3/d
- wellbore_head_m: the water level inside the abandoned well, in m
- conc_mw_10yr_ug_per_L: perchlorate concentration in the lower-gravel cell of the monitoring well after 10 years, in ug/L

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `bore_downflow_m3_per_d`
- `wellbore_head_m`
- `conc_mw_10yr_ug_per_L`

Compute every value from MODFLOW 6 output written by your own model run.

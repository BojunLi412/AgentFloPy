A sewer main is leaking into the gravel aquifer upgradient of a small community supply well. We want to know which fraction of the leak the well intercepts and how long it takes. Use MODFLOW 6 (GWF + PRT). The consultant's data are in feet and US gallons; build the model in metres and days.

Grid (prescribed): 4000 m (x, east) x 3000 m (y, north), origin at the south-west corner, uniform 100 m x 100 m cells (30 rows x 40 columns), two layers.
- Layer 1: top 100.0 m, bottom 88.0 m, silty sand, horizontal K = 15 ft/d, vertical K = 0.1 x horizontal, water-table (convertible) layer, effective porosity 0.32.
- Layer 2: 88.0 m to 58.0 m, gravelly sand, horizontal K = 260 ft/d, vertical K = 0.1 x horizontal, stays fully saturated (confined), effective porosity 0.24. A silt lens in layer 2 occupies x = 1500-2200 m, y = 1800-2600 m with horizontal K = 20 ft/d (vertical 0.1 x horizontal).
Boundaries: constant head 97.0 m in both layers of the west column and 93.0 m in both layers of the east column; north and south edges no-flow; recharge 8 in/yr to the top of the model. Flow is steady.
Well: screened in layer 2 only, at x = 2850 m, y = 1450 m, pumping 100 US gpm.
Leak: release 41 particles at t = 0 along the sewer at x = 1250 m, at y = 1100.5, 1115.5, ..., 1700.5 m (15 m apart), elevation 75.0 m.
A particle counts as captured as soon as it enters the model cell that contains the well. Track every particle until it is captured or leaves the aquifer; the steady flow field persists indefinitely.

Report the captured fraction (captured particles / 41) and the median travel time, in years of 365.25 d, of the captured particles.

Write answer.json in the working directory with exactly these keys: {"capture_fraction": <number>, "median_travel_time_captured_yr": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.

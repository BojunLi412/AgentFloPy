Nitrate leaching from a 300 m x 300 m field: what fraction reaches the town well, and how old is that water when it arrives? Build a steady three-layer MODFLOW 6 flow model and track particles with PRT. The hydrogeologist's report uses feet, inches and US gallons; build the model in metres and days.

Grid (prescribed): x = 0-3000 m (east), y = 0-2000 m (north), 50 m x 50 m cells (40 rows x 60 columns), three layers:
- Layer 1: sand, top (land surface) 60.0 m, bottom 40.0 m, horizontal K = 30 ft/d, vertical K = 0.25 x horizontal, water-table (convertible) layer, porosity 0.30.
- Layer 2: silty clay, 40.0 m to 35.0 m, K = 0.05 ft/d (isotropic), porosity 0.42.
- Layer 3: sand and gravel, 35.0 m to 0.0 m, horizontal K = 120 ft/d, vertical K = 0.1 x horizontal, confined, porosity 0.22.
Recharge: 10 in/yr over the whole model; it enters the aquifer across the water table.
Boundaries: regional inflow through a constant head of 56.0 m in layer 3 of the west column (layers 1-2 of that column are no-flow); a river along the east column in layer 1 (RIV: stage 47.0 m, bottom 45.0 m, conductance 2000 m2/d per cell); north and south edges no-flow.
Town well: layer 3, x = 2025 m, y = 1025 m, 55 US gpm.
Field: x = 600-900 m, y = 850-1150 m (36 cells). In each field cell release four particles at the quarter points (cell centre +/- 12.5 m in x and in y) at the water table, at t = 0 (144 particles).
A particle counts as captured when it enters the model cell containing the well. Track every particle until it is captured or discharges; the steady flow field persists indefinitely.

Report the captured fraction (of the 144 particles) and the median travel time, in years of 365.25 d, of the captured particles.

Write answer.json in the working directory with exactly these keys: {"capture_fraction": <number>, "median_travel_time_captured_yr": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.

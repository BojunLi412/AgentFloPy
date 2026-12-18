We need a locally refined model around a new supply well next to a river, to estimate the drawdown at a neighbour's well and the stream depletion. Build it in MODFLOW 6 as a regional parent model plus a locally refined child model (standard local grid refinement), joined by a GWF-GWF exchange in one simulation. Steady state; use a head-closure criterion of 1e-6 m or tighter.

Aquifer: one confined layer, top 26.0 m, bottom -14.0 m. Horizontal K = 25 m/d for x < 3600 m and 1.0e-4 m/s for x > 3600 m. Areal recharge 0.3 mm/d everywhere.
Parent grid: x = 0-6000 m, y = 0-4000 m (x east, y north), 400 m x 400 m cells. Child grid: 50 m x 50 m cells covering x = 2400-4000 m, y = 1200-2800 m.
Boundaries: constant head 34.0 m along the west edge (the parent column x = 0-400 m); all other edges no-flow.
River: runs north-south along x = 3125 m across the whole domain; stage 29.0 m, riverbed bottom 27.0 m, bed 8 m wide and 1.0 m thick with vertical K = 0.5 m/d. Represent it with RIV cells in the column that contains x = 3125 m (child cells inside the refined window, parent cells elsewhere); the conductance of each cell is K_bed x width x (length of river in that cell) / thickness.
Supply well: x = 3525 m, y = 1975 m, 25 L/s. Neighbour's well (monitoring point): x = 2625 m, y = 1975 m.

Run the model with and without the supply well. Report (1) the drawdown at the neighbour's well (head without pumping minus head with pumping, m) and (2) the stream depletion fraction = (net river-to-aquifer flow with pumping - net river-to-aquifer flow without pumping) / pumping rate.

Write answer.json in the working directory with exactly these keys: {"drawdown_monitoring_well_m": <number>, "stream_depletion_fraction": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.

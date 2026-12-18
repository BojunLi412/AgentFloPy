Build a steady-state MODFLOW 6 model of a confined aquifer strip as two GWF models coupled by a GWF-GWF exchange in one simulation (the local model will be refined further later).

Geometry (metres, x east, y north): the strip spans x = 0-2400 and y = 0-600; one confined layer, top 10.0 m, bottom -15.0 m.
- Regional model: x = 0-1600, square cells of 200 m (3 rows x 8 columns), horizontal K = 6.0 m/d.
- Local model: x = 1600-2400, square cells of 50 m (12 rows x 16 columns), horizontal K = 3.47e-4 m/s.
Both models receive uniform areal recharge (leakage from the overlying aquitard) of 0.4 mm/d. The west edge (x = 0) is a groundwater divide (no flow), the north and south edges are no-flow, and every cell of the easternmost column of the local model is held at a constant head of 25.0 m. Join the models along x = 1600 with the GWF-GWF exchange: each regional cell in the boundary column is connected to the four local cells beside it.

Report the steady head (m) in the westernmost column of the regional model (cell centres at x = 100 m).

Write answer.json in the working directory with exactly these keys: {"head_divide_m": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.

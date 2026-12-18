Managed aquifer recharge: an infiltration basin is switched on and off by a water-level rule that MODFLOW 6 cannot express by itself. Implement the rule with the MODFLOW 6 API (modflowapi or xmipy; shared library /opt/agentflopy/envs/flopy/bin/libmf6.so).

Aquifer: one unconfined layer, top 50.0 m, bottom 0.0 m, K = 6.0 m/d, specific yield 0.15, specific storage 1e-5 1/m. Domain x, y = 0-2000 m (x east, y north) with 20 m x 20 m cells. Constant head 40.0 m in the west column and 38.0 m in the east column; north and south edges no-flow. Initial head 39.0 m everywhere.
Time: 150 days with daily time steps; stress period 1 = days 0-60 (wet season), stress period 2 = days 60-150 (dry season).
Natural recharge (RCH package, every cell): 2.0 mm/d in period 1 and 0.1 mm/d in period 2.
Irrigation well: x = 1410 m, y = 990 m, 1500 m3/d in period 1 and 3000 m3/d in period 2.
Basin: footprint x = 640-740 m, y = 940-1040 m (25 cells). When ON it delivers 30 L/s, spread uniformly over the footprint as recharge in addition to the natural recharge; when OFF it delivers nothing.
Operating rule: the basin is ON during day k+1 if the head in the cell at the basin centre (x = 690 m, y = 990 m) at the end of day k is below 44.0 m, otherwise it is OFF that day. Day 1 is decided from the initial head.

Report the total volume delivered to the basin over the 150 days (m3) and the head at monitoring well MW-2 (x = 1090 m, y = 990 m) at day 150 (m).

Write answer.json in the working directory with exactly these keys: {"basin_volume_infiltrated_m3": <number>, "head_MW2_day150_m": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.

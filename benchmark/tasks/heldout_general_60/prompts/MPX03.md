Excavation dewatering check with MODFLOW 6. A 60 m x 60 m pit is dewatered from day 0, and on day 20 a jet-grout bottom seal is completed beneath it. Use the TVK utility for the seal, horizontal flow barriers (HFB) for the sheet piles, the OBS utility for the reported quantities, and the Newton-Raphson formulation.

Grid (prescribed): x, y = 0-3000 m, uniform 20 m x 20 m cells (150 x 150), three layers:
- Layer 1: sand, top 10.0 m, bottom 0.0 m, K = 1.5e-4 m/s, unconfined, specific yield 0.18, specific storage 1e-4 1/m.
- Layer 2: sand, 0.0 to -6.0 m, K = 1.5e-4 m/s, specific storage 1e-4 1/m.
- Layer 3: gravel, -6.0 to -30.0 m, K = 6.0e-4 m/s, specific storage 5e-5 1/m.
All materials are isotropic; layers 2 and 3 stay saturated. Initial head 8.0 m; constant head 8.0 m in all layers on the outer boundary cells.
Pit: x = 1470-1530 m, y = 1470-1530 m (9 layer-1 cells). From t = 0 the water level in the pit is held at 0.5 m (constant head in those 9 cells); the dewatering rate is the flow from the aquifer into these cells.
Sheet piles: on every face between a pit cell and a non-pit cell in layer 1 only (driven to the base of the sand at 0.0 m); the interlock leakage is equivalent to K = 5e-9 m/s over a wall thickness of 12 mm.
Bottom seal: from the start of day 20 the 9 layer-2 cells beneath the pit become jet grout with K = 1e-8 m/s (isotropic).
Time: two stress periods of 20 days (the seal starts with period 2), 40 equal time steps each.
Monitoring well: layer 3, x = 1630 m, y = 1510 m.

Report the dewatering rate (L/s) at day 15 and at day 40, and the layer-3 head (m) at the monitoring well at day 40.

Write answer.json in the working directory with exactly these keys: {"dewatering_day15_L_per_s": <number>, "dewatering_day40_L_per_s": <number>, "head_monitor_L3_day40_m": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.

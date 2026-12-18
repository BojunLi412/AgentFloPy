We are planning a 3-day constant-rate test on a new well in a buried gravel aquifer and want to predict the piezometer readings. The system has three horizontal layers: an unconfined sand (top 25 m, bottom 10 m; Kh = 15 m/d, Kv = 1.5 m/d, specific yield 0.18, specific storage 5e-5 1/m), a silty aquitard (10 m to 6 m; Kh = 0.05 m/d, Kv = 0.05 m/d, Ss = 5e-4 1/m) and the gravel aquifer (6 m to -14 m; Kh = 6.94e-4 m/s, Kv = 6.0 m/d, Ss = 1e-5 1/m). The model area is 0 <= x <= 3000 m, 0 <= y <= 3000 m. A river runs along the west edge (x = 0) and fully penetrates all three layers with a constant stage of 20.0 m (fixed head along x = 0); the other three sides are no-flow. Areal recharge of 150 mm/yr (365 d/yr) reaches the water table. Before the test the system is in equilibrium with this recharge and the river. The well at (1800, 1500) m is screened only in the gravel and pumps 15 L/s for 3 days. Build a MODFLOW 6 model (cells of at most 5 m within 50 m of the well growing to at most 100 m elsewhere, time steps increasing geometrically with at least 20 steps over the test) and report, for piezometers 50 m east of the well at (1850, 1500) m: the water-table elevation in the sand at the end of the 3-day test, in metres (key h_sand_3d_m), and the drawdown in the gravel at the end of the test relative to its pre-test level, in metres (key dd_gravel_3d_m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `h_sand_3d_m`
- `dd_gravel_3d_m`

Compute every value from MODFLOW 6 output written by your own model run.

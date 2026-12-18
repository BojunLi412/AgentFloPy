Irrigators want to start a 30 L/s well at the beginning of the dry season, and the river authority needs to know how fast it depletes the river. Build a transient, single-layer MODFLOW 6 model on a DISV (e.g. Voronoi) grid over 0 <= x <= 3000 m (east), 0 <= y <= 2000 m (north), with cells of about 10-15 m within 120 m of the river and within 150 m of the well, and no coarser than about 75 m elsewhere. Aquifer: unconfined sand and gravel, K = 1.2e-4 m/s, specific yield 0.18, Ss = 1e-5 1/m, impermeable base at -10 m, model top 30 m. The south edge (y = 0) is a fixed head of 23.0 m (cells centred on the edge); the other edges are no-flow. The river follows the polyline (0, 1400) -> (600, 1250) -> (1100, 1450) -> (1600, 1200) -> (2200, 1350) -> (3000, 1150) m; its stage falls linearly with distance along the channel from 21.0 m at x = 0 to 19.0 m at x = 3000; it is 8 m wide and 1.0 m deep, with a 0.5 m thick bed of vertical K 0.2 m/d (bed base 1.5 m below stage); compute each cell's riverbed conductance from the channel length inside that cell. Before t = 0 the aquifer is in equilibrium with 150 mm/yr of recharge (365 d/yr); from t = 0 there is no recharge for the whole 365-day dry season that is simulated. The well at (1500, 650) m pumps 30 L/s from t = 0. Use time steps of 1 day or less. Stream depletion is the change in net river-aquifer exchange caused by the well. Report: the time at which stream depletion first reaches 40% of the pumping rate, in days after pumping starts, linearly interpolated between time steps (key t40_days); and the depletion as a fraction of the pumping rate at day 180 (key depletion_fraction_180d).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `t40_days`
- `depletion_fraction_180d`

Compute every value from MODFLOW 6 output written by your own model run.

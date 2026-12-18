A 40 L/s irrigation well is proposed near a losing reach of a river and the water board wants to know, at steady state, what fraction of the pumped water will ultimately come out of the river. Build a steady-state, single-layer MODFLOW 6 model on a DISV (e.g. Voronoi) grid. Domain: rectangle 0 <= x <= 2400 m, 0 <= y <= 1600 m. Aquifer: unconfined alluvial sand and gravel, K = 1.0e-4 m/s, bottom at 0.0 m, model top 40.0 m. Recharge 250 mm/yr (365 d/yr) everywhere. The north (y = 1600) and south (y = 0) edges are no-flow valley walls; the west edge (x = 0) and east edge (x = 2400) carry valley-fill underflow and are fixed heads of 31.0 m and 26.0 m respectively (fixed-head cells centred on those edges). The river runs along the polyline (0, 1300) -> (800, 1150) -> (1600, 1250) -> (2400, 1050) m. Its stage falls linearly with distance along the channel from 32.0 m at x = 0 to 29.0 m at x = 2400; water depth is 0.5 m everywhere, the channel is 12 m wide, and the bed is a 1.0 m thick clogging layer with vertical K of 0.05 m/d whose base is the bottom of the river package (i.e. 1.5 m below stage). Compute riverbed conductance for each cell from the length of channel inside that cell. The well is at (1300, 1000) m, fully penetrating. Use cells of roughly 10-15 m within ~150 m of the river and around the well (coarser elsewhere is fine). Report: (1) the steady-state capture fraction, i.e. the increase in net river leakage to the aquifer caused by the well divided by the pumping rate (key capture_fraction, dimensionless); (2) the total net leakage from the river into the aquifer with the well running, in m^3/d (key river_net_to_aquifer_pumping_m3_per_d).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `capture_fraction`
- `river_net_to_aquifer_pumping_m3_per_d`

Compute every value from MODFLOW 6 output written by your own model run.

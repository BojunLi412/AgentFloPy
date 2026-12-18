A wetland sits on an upper sand aquifer that is separated from a deeper supply aquifer by a clay, except where the clay was eroded away. We need to know how much a new 1500 m^3/d well in the deep aquifer will draw down the wetland at steady state. Build a steady-state MODFLOW 6 model on a DISV (e.g. Voronoi) grid, 3 layers, domain 0 <= x <= 3000 m, 0 <= y <= 2000 m. Layer 1, upper sand: top 40 m, bottom 20 m, unconfined, Kh = 10 m/d, Kv = 1.0 m/d. Layer 2, clay: 20 m to 15 m, Kh = 0.05 m/d; the clay's vertical hydraulic resistance (thickness divided by vertical K) is 20 000 days. Layer 3, lower sand: 15 m to -25 m, confined, Kh = 25 m/d, Kv = 2.5 m/d. Within a circular erosional window of radius 200 m centred at (1800, 1200) m the clay is absent and the upper sand rests directly on the lower sand. The west edge (x = 0) is a lake shore where both sands are in full contact with the lake: fixed head 25.0 m in layers 1 and 3 along x = 0 (cells centred on the edge); other edges are no-flow. Recharge is 200 mm/yr (365 d/yr). The well at (2000, 800) m is screened only in the lower sand. Use cells of roughly 15-25 m in and around the window and well (say within 450 m of the point midway between them), coarser elsewhere. Report: the steady drawdown of the water table caused by the well at the wetland monitoring point (1500, 1300) m, in metres (key dd_wetland_m); and the total downward flow from the upper sand into the lower sand through the window with the well running, in m^3/d (key window_down_flow_m3_per_d).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `dd_wetland_m`
- `window_down_flow_m3_per_d`

Compute every value from MODFLOW 6 output written by your own model run.

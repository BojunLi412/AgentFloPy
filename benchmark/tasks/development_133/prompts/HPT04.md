A gasoline release at a truck stop sits upgradient of an old farm well and a protected fen. The old well has two screens, one in the upper sand and one in the lower sand, so it short-circuits the clay between them. We need to know where the gasoline-impacted water goes.
Model area 2000 m (x, west-east) by 1500 m (y, south-north), origin at the SW corner, 25 m x 25 m cells, three MODFLOW 6 layers:
- layer 1, upper sand: top 32.0 m, bottom 18.0 m, unconfined, Kh 20 m/d, Kv 2 m/d;
- layer 2, clay: 18.0 to 14.0 m, Kh = Kv = 0.02 m/d;
- layer 3, lower sand: 14.0 to 0.0 m, Kh 30 m/d, Kv 3 m/d.
Aquifer test reports give specific yield 0.12 / 0.03 / 0.10 and effective porosity 0.30 / 0.45 / 0.25 for layers 1-3. Constant heads in all layers: 31.0 m on the west edge and 26.0 m on the east edge; north and south edges no-flow. Recharge 8 in/yr everywhere, entering across the water table.
The fen covers 1300 <= x <= 1600 m, 900 <= y <= 1200 m; it only receives groundwater: represent it with drains in layer 1 at elevation 27.0 m, conductance = leakance 0.8 1/d x cell area. A particle that reaches a fen cell discharges to the fen.
The farm well at (1112.5, 712.5), radius 0.10 m, is screened 18-24 m and 0-14 m and pumps 110 US gpm; a particle that enters any cell the well is screened in is captured by the well. Each screen draws from (or loses water to) the cell it sits in in proportion to the head difference between that cell and the well, with the Thiem conductance of its screened length L, 2 pi Kh L / ln(re / rw) (Kh of that sand, rw the well radius, re = 4.95 m = 0.14 x the cell diagonal): L = 6 m for the upper screen (the screen only, not the saturated thickness of the upper sand) and 14 m for the lower screen, i.e. about 193 and 676 m2/d. Steady state, GWF + PRT.
Release area 500 <= x <= 700 m, 650 <= y <= 850 m: one particle at time zero at the water table at every node of a 10 m lattice starting 5 m inside the edges (400 particles).
Write answer.json with keys frac_well, frac_wetland (fractions of the 400 particles that end at the well and at the fen) and median_travel_time_well_yr (median time from release to first entering a well cell, for particles captured by the well, years of 365.25 d).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `frac_well`
- `frac_wetland`
- `median_travel_time_well_yr`

Compute every value from MODFLOW 6 output written by your own model run.

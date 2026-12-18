A contractor must dewater a foundation excavation next to a small river and asks for the minimum total pumping rate. Use a single-layer steady-state MODFLOW 6 model with 10 m x 10 m cells over 0 <= x <= 1200 m (east), 0 <= y <= 800 m (north). The aquifer is an unconfined sand, K = 25 m/d, on an impermeable base at -4.0 m; model top 20 m. Recharge is 250 mm/yr (365 d/yr). The westernmost column is held at 11.0 m and the easternmost column at 9.0 m (fixed heads); north and south edges are no-flow. A small river flows north-south along the column of cells centred at x = 905 m (one river cell per row): stage 10.0 m, riverbed bottom 9.0 m, riverbed conductance 1.5 m^2/d per metre of channel length. The excavation footprint is 700 <= x <= 780 m, 370 <= y <= 430 m with its floor at 6.0 m; the specification requires the water table to be at least 0.5 m below the floor, i.e. at or below 5.5 m, at every cell whose centre lies inside the footprint. Four dewatering wells pumping equal rates are installed in the cells centred at (685, 385), (685, 415), (745, 355) and (745, 445) m. The highest footprint water level decreases monotonically as the total rate increases, and the answer is below 750 US gal/min. Find the minimum total pumping rate of the four wells that meets the specification and report it in US gallons per minute (key Q_total_gpm), to about 1%.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `Q_total_gpm`

Compute every value from MODFLOW 6 output written by your own model run.

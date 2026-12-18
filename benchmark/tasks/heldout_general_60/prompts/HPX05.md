Monthly fuel losses from a leaking tank: how many reach the protected wetland within three years, and how fast? Run the flow model and the particle tracking as two separate MODFLOW 6 simulations: the GWF simulation saves heads and budgets, and the PRT simulation reads them through its FMI package.

Aquifer: one unconfined layer, top 40.0 m, bottom 0.0 m, K = 60 m/d, specific yield 0.20, specific storage 1e-5 1/m, porosity 0.30; x = 0-2000 m (east), y = 0-1200 m (north), 20 m x 20 m cells. Constant head 30.0 m in the west column and 20.0 m in the east column; north and south edges no-flow. Initial heads vary linearly in x from 30.0 m at the west column centre to 20.0 m at the east column centre.
Irrigation well: x = 1110 m, y = 690 m, pumping 3000 m3/d from the start of May to the end of September every year and nothing otherwise; supply its rate through a time series that switches abruptly on at t = Y*365.25 + 4*(365.25/12) d and off at t = Y*365.25 + 9*(365.25/12) d (Y = 0, 1, 2, 3).
Time: 4 years of monthly stress periods (365.25/12 d each, the first starting on 1 January) with 4 equal time steps each.
Releases: at the start of each month of the first year (t = m*365.25/12 d, m = 0...11) release 9 particles at x = 495, 505, 515 m and y = 595, 605, 615 m (all 9 combinations), elevation 10.0 m - 108 particles in total.
Wetland: the cells whose centres lie within x = 1500-1700 m, y = 400-800 m. A particle reaches the wetland when it enters one of those cells.

Report the fraction of the 108 particles that reach the wetland within 3 years (1095.75 d) of their own release, and the shortest travel time (days, from release to wetland entry) among all particles.

Write answer.json in the working directory with exactly these keys: {"fraction_reaching_wetland_3yr": <number>, "min_travel_time_to_wetland_d": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.

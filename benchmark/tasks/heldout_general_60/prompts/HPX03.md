A stormwater infiltration pond needs a coupled pond-aquifer simulation. The pond water balance is not a MODFLOW package here: run it in Python and couple it to MODFLOW 6 through the API (modflowapi or xmipy; shared library /opt/agentflopy/envs/flopy/bin/libmf6.so).

Aquifer: one unconfined layer, top 50.0 m, bottom 20.0 m, K = 20 m/d, specific yield 0.20, specific storage 1e-5 1/m; x, y = 0-1000 m with 20 m x 20 m cells; constant head 45.0 m in all outer boundary cells; initial head 45.0 m everywhere.
Pond: 80 m x 80 m footprint (x = 460-540 m, y = 460-540 m, 16 cells), vertical walls, floor at 48.0 m, initially empty. Its liner has K = 4.0e-6 m/s and is 30 cm thick. Represent the seepage of each footprint cell with a RIV boundary in that cell: stage = pond water level, bottom = 48.0 m, conductance = (liner K / liner thickness) x cell area.
Stormwater inflow: 0.30 m3/s from t = 0 to 0.4 d, 0.12 m3/s from 0.4 d to 1.0 d, nothing afterwards.
Coupling: 6 days in fixed time steps of 0.05 d. For each step: (1) set the RIV stage of the pond cells from the pond volume V at the start of the step (level = 48.0 + V / 6400); (2) take the inflow as the hydrograph value at the start of the step; (3) solve the MODFLOW time step; (4) update V = max(0, V + (inflow - total RIV flow of the step) x step length), with the RIV flow positive from pond to aquifer.

Report the pond depth at day 1.0 (m) and the time (days) at which the pond depth first drops below 0.10 m after day 1 (linear interpolation between step ends).

Write answer.json in the working directory with exactly these keys: {"pond_depth_day1_m": <number>, "time_depth_below_0p10m_d": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.

Our dewatering permit next to a fen requires the pump to stop automatically when the fen piezometer shows too much drawdown. Implement the rule with the MODFLOW 6 API (modflowapi or xmipy; shared library /opt/agentflopy/envs/flopy/bin/libmf6.so) on top of an ordinary MODFLOW 6 model.

Aquifer: confined, one layer, top 25.0 m, bottom 0.0 m, K = 12.0 m/d, storativity 2.0e-4, initial head 40.0 m everywhere; laterally unbounded (no-flow outer boundaries at least 10 km from the well). Grid: square cells no larger than 5 m within 100 m of the well, with cell centres at the well and at the piezometer, growing outward by at most a factor 1.15 from cell to cell.
Planned pumping (WEL input): stress period 1, days 0-2: 2000 m3/d; stress period 2, days 2-5: 1500 m3/d. Fixed time steps of 0.05 d in both periods.
Rule: at the end of every time step compute the drawdown at the fen piezometer, 50 m due east of the well (40.0 m minus the head in the piezometer's cell). As soon as it is 3.20 m or more, the pump is off from the next time step onward and stays off for the rest of the simulation, whatever the planned schedule says.

Report the total volume pumped over the 5 days (m3) and the drawdown at the piezometer at day 5 (m).

Write answer.json in the working directory with exactly these keys: {"volume_pumped_m3": <number>, "drawdown_piezometer_day5_m": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.

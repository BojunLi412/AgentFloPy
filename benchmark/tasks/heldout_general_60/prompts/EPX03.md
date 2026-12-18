We are preparing a pumping-test model in MODFLOW 6. The pumping schedule must reach the WEL package through a MODFLOW 6 time-series (TS) file (it will later be replaced by telemetry), and the observation-well head must be recorded with the OBS utility.

Aquifer: homogeneous, isotropic, confined, one layer with top 60.0 m and bottom 30.0 m, K = 18.0 m/d, storativity 3.0e-4 (specific storage = storativity / thickness). Initial head 100.0 m everywhere. The aquifer is laterally unbounded for the purpose of this test: put no-flow outer boundaries at least 10 km from the well.
Pumping well at the centre of the grid. Schedule (rates change abruptly at the listed times): 2600 m3/d from t = 0 to 0.5 d, 1100 m3/d from 0.5 d to 1.75 d, then off until the end of the 3-day simulation.
Observation well: 75 m due east of the pumping well.
Discretisation: square cells no larger than 5 m within 150 m of the well, with cell centres at the pumping well and at the observation well, growing outward by at most a factor 1.2 from one cell to the next; time steps of 0.02 d or shorter.

Report the drawdown at the observation well (initial head minus simulated head) at t = 1.5 d and at t = 2.5 d.

Write answer.json in the working directory with exactly these keys: {"drawdown_day1p5_m": <number>, "drawdown_day2p5_m": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.

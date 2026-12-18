Design-storm runoff from a long grassed slope with the MODFLOW 6 overland-flow (OLF) model. The 6.8.1 release refuses OLF, so use the nightly build /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0); flopy 3.11 has no OLF classes, so write the input files yourself. The model must run in minutes (TIME_UNITS minutes) because it feeds a storm-sewer model that works in minutes.

Surface: a plane 600 m long in the downslope direction (x) and 100 m wide (y), DIS2D grid of 10 m x 10 m cells (10 rows x 60 columns); bottom elevation 10.0 m at x = 0, falling uniformly at 0.01 m/m (cell bottoms at the cell centres); Manning n = 0.15 s m^-1/3 (dense grass); no infiltration; initially dry.
Storm (spatially uniform, applied through a time series): 30 mm/h from 0 to 20 min, 60 mm/h from 20 to 40 min, 15 mm/h from 40 to 60 min, then no rain; the intensity changes abruptly at those times.
Outlet: water leaves only across the downslope edge (x = 600 m) as normal-depth (zero-depth-gradient) outflow from each last-column cell (width 10 m, slope 0.01, same Manning n); all other edges are closed.
Simulate 180 min of transient flow with 0.5-min time steps.

Report the peak outflow (L/s) and the time (min, linear interpolation between time steps) at which the outflow first falls below 100 L/s after the peak.

Write answer.json in the working directory with exactly these keys: {"peak_outflow_L_per_s": <number>, "time_below_100Lps_after_peak_min": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.

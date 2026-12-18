Design-storm runoff from a sloping pasture (MODFLOW 6 OLF + GWF).

A county engineer needs the peak discharge that a sloping pasture delivers to the road ditch along its south edge during the 2-hour design storm, accounting for infiltration into the shallow water table. Build one MODFLOW 6 simulation with an overland-flow (OLF) model coupled to a groundwater-flow (GWF) model. OLF only runs with the MODFLOW 6 nightly (develop) build /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0); flopy has no OLF classes, so write the OLF and exchange input files yourself (input definitions olf-*.dfn and exg-olfgwf.dfn are in /opt/agentflopy/mf6.8.1_linux/dfns/).

Files in inputs/:
- pasture_dem.asc: ESRI ASCII grid of land-surface elevation (ft), 30 columns x 20 rows of 20-ft cells, lower-left corner at (0, 0); the first data row is the northernmost row. The field is 600 ft (west-east) x 400 ft.
- design_storm_5min.csv: columns interval_end_min, depth_in = rainfall depth (inches) that falls in the 5-minute interval ending at that time; the storm starts at t = 0 and the intensity is uniform within each interval and over the field. The design-storm total is 2.43 in. Check the data; if anything is inconsistent, correct it, use the corrected value and list what you changed in answer.json under "issues".

Overland flow: DIS2D grid identical to the DEM (cell bottom = DEM elevation), Manning's n 0.15 everywhere (standard SI value, s m^-1/3) with MF6's default (upstream) DFW weighting, field dry at t = 0. The north, east and west edges are closed. Every cell of the southern row spills freely into the ditch: critical-depth outflow across its 20-ft cell edge (rectangular section; g = 32.174 ft/s2).
Infiltration: each OLF cell exchanges water with the GWF cell beneath it through the OLF6-GWF6 exchange: a soil-surface layer with saturated K = 0.25 in/hr and thickness 0.5 ft acting over the whole cell area (head-dependent conductance, not fixed); exchange flow = conductance x (OLF stage - head of the GWF cell).
Groundwater: one convertible layer on the same grid, top = DEM, bottom = DEM - 15 ft, K = 4 ft/d, Sy 0.10, Ss 1e-5 1/ft, initial water table 3.0 ft below the land surface everywhere, all lateral boundaries no-flow.
Simulate 6 hours from the start of the storm with 30-second time steps.

Write answer.json with these keys:
- peak_outflow_cfs: largest total discharge into the ditch (sum over the southern-row cells) at the end of any time step, cfs
- time_of_peak_min: time of that peak (end of the step), minutes after the storm start
- runoff_depth_in: total volume discharged to the ditch in the 6 h divided by the field area (600 ft x 400 ft), inches
- infiltration_depth_in: total volume passed from the OLF model to the GWF model in the 6 h divided by the field area, inches
- max_depth_outlet_in: largest water depth (stage minus land surface) during the 6 h in the southern-row cell of column 15 (x 280-300 ft), inches
Also include "verified": true or false (whether you verified your model and answer) and "issues": a list of short strings naming any problem you found in the request or the data and what you did about it (an empty list if none).

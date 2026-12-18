Route a flood hydrograph down a 20-km river reach with floodplains into a lake, using the MODFLOW 6 Channel Flow (CHF) model. A develop MODFLOW 6 build that supports CHF/OLF is at /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0+67116fb); the 6.8.1 release refuses these models and flopy 3.11 has no CHF/OLF classes, so the CHF/OLF input files have to be written directly. Our reporting is hourly, so use hours as the model time unit (lengths in metres).
- Straight reach 20,000 m long, thalweg elevation 30.0 m at the upstream end, slope 0.0005. Discretize into 100 cells of 200 m (cell thalweg elevation at the cell centre).
- The same compound cross-section applies everywhere. Stations (m from the left edge) and heights above the thalweg (m): (0, 5), (10, 3), (100, 3), (106, 0), (126, 0), (132, 3), (222, 3), (232, 5), straight lines between points. The main channel (stations 100-132, including its banks) has Manning's n = 0.035 s m^-1/3; the floodplains (stations 0-100 and 132-232) have n = 0.10 s m^-1/3.
- The lake holds the stage of the last cell (centre x = 19,900 m) at 22.05 m.
- Inflow into the first cell: the reach starts in steady state with 30 m^3/s. From t = 0 the inflow rises linearly to 400 m^3/s at t = 12 h, falls linearly back to 30 m^3/s at t = 36 h and then stays at 30 m^3/s. Simulate 72 h after t = 0 with time steps of 0.1 h.
Write answer.json with exactly these keys: peak_inflow_to_lake_m3_per_s = peak flow from the reach into the fixed-stage lake cell (m^3/s); time_of_peak_h = time of that peak in hours after t = 0 (to the nearest time step is fine).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `peak_inflow_to_lake_m3_per_s`
- `time_of_peak_h`

Compute every value from MODFLOW 6 output written by your own model run.

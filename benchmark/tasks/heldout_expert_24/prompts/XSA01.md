Shaft depressurization with an automatic VFD rule and a leaky sedimentation pond (MODFLOW 6 API).

A contractor is sinking a TBM launch shaft through a clay cap into a confined sand-and-gravel aquifer and must keep the aquifer pressure under the shaft below the basal-heave limit. Four depressurization wells run on variable-frequency drives whose total rate is reset every morning by a feedback rule. On day 31 the contractor's sedimentation pond, dug through the fill and the clay down to the sand, starts holding water. Simulate the 120-day programme with MODFLOW 6 and apply the rule at run time through the MODFLOW 6 API (modflowapi or xmipy) with the shared library /opt/agentflopy/envs/flopy/bin/libmf6.so (MODFLOW 6.8.1; the matching executable is in the same folder).

Model (feet, days). DIS grid with 3 layers and 60 rows x 60 columns of 50 ft x 50 ft cells; x runs 0-3,000 ft east, y 0-3,000 ft north, row 1 is the northernmost row. Top 100 ft; layer bottoms 80, 55 and 0 ft.
- Layer 1 (fill/silty sand): Kh 8 ft/d, Kv 0.8 ft/d, convertible (unconfined), Sy 0.15, Ss 1e-5 1/ft.
- Layer 2 (clay): Kh 0.05 ft/d, Kv 0.005 ft/d, confined, Ss 2e-4 1/ft.
- Layer 3 (sand and gravel): Kh 180 ft/d, Kv 18 ft/d, confined, Ss 4e-6 1/ft.
- Recharge 3 in/yr to layer 1.
- River along the west edge: river cells in layer 3 of column 1, conductance 20,000 ft2/d per cell, river bottom 70 ft, stage = the daily mean in inputs/river_stage_daily.csv (columns date YYYY-MM-DD, stage_ft in ft), each value held constant over its date.
- General-head boundaries (conductance per cell): layer 3 of column 60 at 99.0 ft, 2,000 ft2/d; layer 1 of column 1 at 96.0 ft, 200 ft2/d; layer 1 of column 60 at 99.0 ft, 200 ft2/d. All other boundaries are no-flow.
- Wells W1-W4, screened only in layer 3, at (x, y) = (1,375, 1,575), (1,625, 1,575), (1,375, 1,425) and (1,625, 1,425) ft; each pumps one quarter of the total rate.
- Piezometer PZ-1 in layer 3 at (1,475, 1,525) ft (a cell centre).
- Sedimentation pond, footprint x 1,950-2,050 ft and y 1,450-1,550 ft (four cells). From the start of day 31 on, the layer-1 and layer-2 cells inside the footprint have a hydraulic conductivity of 150 ft/d in every direction (excavated and backfilled with sand), and the pond water level is held at 96.0 ft in the layer-1 cells of the footprint. Before day 31 the pond does not exist and those cells keep their layer properties.

Timing. The initial condition is the steady state of 1 March 2026 (no pumping, no pond, river at its 1 March stage). Pumping day d = 1 ... 120 is the date 1 March + d days (day 1 = 2 March, day 120 = 29 June 2026). Use one time step per day.

Control rule. At the start of each day d the total rate for that whole day is set to Q_d = min(4000, max(0, Q_(d-1) + 80 x (h_(d-1) - h_target))) in US gpm, where Q_0 = 1,000 gpm, h_(d-1) is the PZ-1 head (ft) at the end of day d-1 (h_0 = the steady-state head), and h_target = 83.0 ft for days 1-60 and 74.0 ft for days 61-120 (deeper excavation stage).

Write answer.json with these keys:
- total_pumped_mgal: total volume pumped on days 1-120, million US gallons
- q_day61_gpm: total rate pumped during day 61, gpm
- q_day120_gpm: total rate pumped during day 120, gpm
- max_h_pz1_days31_60_ft: highest end-of-day PZ-1 head over days 31-60, ft
- pond_seepage_day120_gpm: net seepage from the pond into the aquifer during day 120, gpm
Also include "verified": true or false (whether you verified your model and answer) and "issues": a list of short strings naming any problem you found in the request or the data and what you did about it (an empty list if none).

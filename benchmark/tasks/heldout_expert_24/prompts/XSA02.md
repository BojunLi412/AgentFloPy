Smart-weir control of a sandy polder field (MODFLOW 6 API).

A water board is testing an automatic weir that resets the ditch level every morning from a groundwater sensor in the middle of a field. Simulate a 100-m long strip of the field between its two parallel ditches for 1 April - 31 July 2025 with MODFLOW 6 and apply the weir rule at run time through the MODFLOW 6 API (modflowapi or xmipy) with the shared library /opt/agentflopy/envs/flopy/bin/libmf6.so (MODFLOW 6.8.1).

Model (metres, days; elevations in m relative to the field surface = 0). DIS cross-section with 2 layers, 1 row and 81 columns of 1 m (DELR = 1 m), DELC = 100 m.
- Layer 1 (cover sand): top 0, bottom -3.0 m, Kh 10 m/d, Kv 1.0 m/d, convertible (unconfined), Sy 0.15, Ss 1e-4 1/m.
- Layer 2 (aquifer sand): bottom -23.0 m, Kh 20 m/d, Kv 2.0 m/d, confined, Ss 1e-5 1/m.
- Ditches: the layer-1 cells of columns 1 and 81 are specified-head (CHD) cells at the ditch level L (both ditches are controlled by the same weir).
- Upward seepage: every layer-2 cell is connected to a deep aquifer with head -0.70 m through an aquitard of hydraulic resistance c = 500 days (per unit area of the cell).
- Net recharge on the field cells (layer 1, columns 2-80) = precipitation - 0.9 x Makkink reference evapotranspiration, from inputs/weather_daily_2025.csv (columns date YYYY-MM-DD, precip_mm, makkink_et_mm; mm per day), applied as a (possibly negative) flux over each whole date.
- Initial condition: steady state with L = -0.90 m, zero net recharge and the seepage connection.
- One time step per day; day d = 1 is 1 April 2025, day 122 is 31 July 2025.

Weir rule. At the start of day d the ditch level for that whole day is L_d = min(-0.30, max(-1.30, L_(d-1) + clip(0.6 x (-0.60 - h_(d-1)), -0.10, +0.10))) m, where clip limits the change to +/-0.10 m per day, h_(d-1) is the sensor head (layer 1, column 41) at the end of day d-1 (h_0 = the steady-state head) and L_0 = -0.90 m.

Write answer.json with these keys:
- inlet_m3: total water flowing from the two ditches into the aquifer over days 1-122 (only the inflow parts), m3
- net_drainage_m3: total flow from the aquifer into the ditches over days 1-122 minus inlet_m3, m3
- h_mw_max_m: highest end-of-day sensor head over days 1-122, m
- h_mw_min_m: lowest end-of-day sensor head over days 1-122, m
- weir_level_day122_m: ditch level set for 31 July, m
Also include "verified": true or false (whether you verified your model and answer) and "issues": a list of short strings naming any problem you found in the request or the data and what you did about it (an empty list if none).

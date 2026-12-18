Calibrate the vertical hydraulic conductivity of the soil layer under a small grassed catchment so that the simulated storm outflow volume matches the measured one. Use the MODFLOW 6 Overland Flow (OLF) model coupled to a GWF model through an OLF6-GWF6 exchange (one simulation). A develop MODFLOW 6 build that supports CHF/OLF is at /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0+67116fb); the 6.8.1 release refuses these models and flopy 3.11 has no CHF/OLF classes, so the CHF/OLF input files have to be written directly. Build the model in metres and seconds.
- Grid (OLF DIS2D and GWF DIS, identical): 31 columns x 20 rows of 20 m x 20 m (x = 0-620 m west to east, y = 0-400 m south to north, row 1 along the north edge). Land surface z = 50 + 0.03 y + 0.04 |x - 310| (m), evaluated at cell centres. Manning's n = 0.06 s m^-1/3. Surface dry at t = 0.
- Outlet: the south-edge cell of the middle column (column 16, row 20) drains through a zero-depth-gradient boundary (width 20 m, slope 0.03, n 0.06). All other edges are closed.
- Storm: 30 mm/h uniformly for the first 60 min, then dry. Simulate 4 h with 10-s time steps.
- A 0.5-m soil layer with uniform, unknown vertical K separates ponded water from the aquifer; the exchange between each OLF cell and the GWF cell beneath acts over the full cell area and is driven by surface-water stage minus aquifer head.
- Aquifer: one unconfined layer, top = land surface, bottom 15 m below the land surface, K = 1 m/d, specific yield 0.10, specific storage 1e-5 1/m, water table 1 m below the land surface everywhere at t = 0, all edges no-flow.
- Measured outflow volume through the outlet during 0-4 h: 2,650 m^3.
Find the soil vertical K that reproduces the measured volume (iterate until the simulated volume is within 0.2 % of 2,650 m^3). Write answer.json with exactly these keys: soil_vertical_K_m_per_d = the calibrated soil vertical K (m/d).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `soil_vertical_K_m_per_d`

Compute every value from MODFLOW 6 output written by your own model run.

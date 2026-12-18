Compute the storm hydrograph of a tilted V-shaped catchment with the MODFLOW 6 Overland Flow (OLF) model. A develop MODFLOW 6 build that supports CHF/OLF is at /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0+67116fb); the 6.8.1 release refuses these models and flopy 3.11 has no CHF/OLF classes, so the CHF/OLF input files have to be written directly. Build the model in metres and seconds.
- Plan: x = 0-1620 m, y = 0-1000 m. Two planes, each 800 m wide (x = 0-800 m and 820-1620 m), slope toward a 20-m-wide central channel (x = 800-820 m). Land surface: z = 100 + 0.02 y + 0.05 d (m), where d is the horizontal distance from the nearest channel bank (d = 0 in the channel); the outlet is at the channel's y = 0 end.
- Manning's n: 0.015 s m^-1/3 on the planes, 0.15 s m^-1/3 in the channel.
- Grid: DIS2D with 81 columns (40 columns of 20 m, the 20-m channel column, 40 columns of 20 m) and 50 rows of 20 m; cell bottom = z at the cell centre. The surface is dry at t = 0.
- Rain of 36 mm/h on the whole catchment for the first 20 min, then no rain; simulate 120 min.
- Outlet: the channel cell at y = 0-20 m drains through a zero-depth-gradient boundary (width 20 m, slope 0.02, n 0.15). All other edges are closed.
- Choose the time steps so that the peak discharge is converged to better than 1 %.
Write answer.json with exactly these keys: peak_discharge_m3_per_s = peak outflow at the outlet (m^3/s).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `peak_discharge_m3_per_s`

Compute every value from MODFLOW 6 output written by your own model run.

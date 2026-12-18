Compute the rising hydrograph from an impervious parking-lot plane with the MODFLOW 6 Overland Flow (OLF) model. A develop MODFLOW 6 build that supports CHF/OLF is at /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0+67116fb); the 6.8.1 release refuses these models and flopy 3.11 has no CHF/OLF classes, so the CHF/OLF input files have to be written directly. Build the model in meters and seconds.
- The plane is 150 m long in the flow direction; model a 1-m-wide strip as a single row (DIS2D, 1 row x 150 columns of 1 m x 1 m). Surface slope 0.015 toward the downstream edge (cell bottom = surface elevation at the cell centre; any datum). Manning's n = 0.015 s m^-1/3. The surface is dry at t = 0.
- Uniform rainfall of 60 mm/h starts at t = 0 and continues for the whole 20-minute simulation.
- The downstream edge drains freely: put a zero-depth-gradient outflow boundary on the last cell (width 1 m, slope 0.015, n 0.015). The other edges are closed.
- Use 2-s time steps for 20 minutes.
Write answer.json with exactly these keys: q_out_5min_L_per_s_per_m = outflow across the downstream edge at t = 5 min, per metre of width (L/s per m); time_to_90pct_equilibrium_min = the time (minutes) at which this outflow first reaches 90 % of the equilibrium outflow (rainfall rate x 150 m), linearly interpolated between time steps.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `q_out_5min_L_per_s_per_m`
- `time_to_90pct_equilibrium_min`

Compute every value from MODFLOW 6 output written by your own model run.

Storm runoff and infiltration on a grassed hillslope above a shallow aquifer. Use the MODFLOW 6 Overland Flow (OLF) model coupled to a GWF model through an OLF6-GWF6 exchange in one simulation. A develop MODFLOW 6 build that supports CHF/OLF is at /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0+67116fb); the 6.8.1 release refuses these models and flopy 3.11 has no CHF/OLF classes, so the CHF/OLF input files have to be written directly. Build the model in metres and seconds.
- Hillslope 300 m long (x, downslope) and 100 m wide (y). Land surface 20.0 m at x = 0, falling 2 % toward x = 300 m, uniform across y. OLF grid DIS2D with 10 m x 10 m cells (10 rows x 30 columns), cell bottom = land elevation at the cell centre. Manning's n = 0.08 s m^-1/3. Surface dry at t = 0.
- Rain of 50 mm/h on the whole slope for the first 40 min, then no rain. Simulate 3 h with 10-s time steps.
- The downslope edge (x = 300 m) drains freely: a zero-depth-gradient boundary on each of the 10 edge cells (width 10 m, slope 0.02, n 0.08). All other edges are closed.
- A 1.0-m soil layer separates ponded water from the aquifer. Its vertical K is 0.20 m/d where x < 150 m and 0.05 m/d where x > 150 m. Exchange between every OLF cell and the GWF cell directly below acts over the full cell area and is driven by surface-water stage minus aquifer head.
- Aquifer (GWF): one unconfined layer on the same 10-m grid, top = land surface, bottom 12 m below the land surface, K = 10 m/d, specific yield 0.15, specific storage 1e-5 1/m. The water table is 3 m below the land surface everywhere at t = 0. The GWF cells of the downslope column (x = 295 m) are held at that initial head; the other aquifer edges are no-flow.
Write answer.json with exactly these keys: peak_outflow_L_per_s = peak surface outflow across the downslope edge (L/s); infiltration_volume_0_3h_m3 = net volume that passed from the surface water to the aquifer between t = 0 and t = 3 h (m^3).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `peak_outflow_L_per_s`
- `infiltration_volume_0_3h_m3`

Compute every value from MODFLOW 6 output written by your own model run.

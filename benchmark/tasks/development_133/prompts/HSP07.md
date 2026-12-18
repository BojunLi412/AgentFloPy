Estimate the equilibrium freshwater lens under a narrow carbonate island with MODFLOW 6 (GWF + GWT with density coupling), as a half-island vertical cross-section 1 m wide. x = 0 is the island axis (no-flow by symmetry) and the coast is at x = 600 m, where the aquifer's vertical face is in direct contact with the sea (sea level 0.0 m; seawater 35 g/L, density 1025 kg/m3, linear in salinity from 1000 kg/m3). The aquifer runs from -1 m (model top; treat all layers as confined and apply recharge to the top cells) down to an impermeable base at -81 m: Holocene sand from -1 to -21 m (Kh 15 m/d, Kv/Kh 0.1) over limestone from -21 to -81 m (Kh 60 m/d, Kv/Kh 0.2). Porosity 0.30, longitudinal dispersivity 1.0 m, transverse 0.1 m, diffusion 1e-9 m2/s. Fresh recharge of 14 inches per year falls on every top cell except the coastal column. Grid: 5 m columns and 2 m layers (120 x 40 cells); represent the sea with specified-head cells in the last column (water entering from the sea is seawater). The aquifer is initially full of seawater; use TVD advection and 15-day time steps and run until the lens is in equilibrium. Report lens_depth_centre_m, the depth below sea level of the 17.5 g/L isochlor at the island axis (first column, linear interpolation between layer centres), and head_centre_m, the head in the top cell at the island axis, in m, both at equilibrium.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `lens_depth_centre_m`
- `head_centre_m`

Compute every value from MODFLOW 6 output written by your own model run.

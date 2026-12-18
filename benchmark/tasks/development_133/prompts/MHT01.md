A food-processing plant wants to return 2.5 L/s of cooling water at 26 °C to the aquifer through a reinjection well, and the authority asks what the temperature will be at two existing monitoring wells after two years.

Model domain: 600 m west–east (x) by 300 m south–north (y), confined sand aquifer 15 m thick (top 15 m, bottom 0 m), one layer of 5 m × 5 m cells (120 columns × 60 rows). Horizontal K is 12 m/d, except in a buried paleochannel that runs the full west–east length between y = 120 m and y = 180 m where K = 1.0×10⁻³ m/s. Heads are fixed at 30.0 m along the whole western column of cells and 27.0 m along the whole eastern column; groundwater entering the model is at 11 °C, the same as the initial aquifer temperature. Flow is steady.

The reinjection well is in the cell centred at (x, y) = (62.5, 152.5) m. Thermal properties: porosity 0.25, grain density 2650 kg/m³, grain specific heat 0.85 kJ/kg/K, grain thermal conductivity 3.2 W/m/K, water thermal conductivity 0.6 W/m/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K; longitudinal thermal dispersivity 2.0 m, transverse 0.2 m. Use MODFLOW 6 GWF + GWE (metres, days), TVD advection and 146 time steps of 5 d (730 d).

Report the temperatures at t = 730 d at MW-1, cell centre (302.5, 152.5) m, and MW-2, cell centre (202.5, 112.5) m. Write answer.json with the keys temp_mw1_2yr_C and temp_mw2_2yr_C (°C).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `temp_mw1_2yr_C`
- `temp_mw2_2yr_C`

Compute every value from MODFLOW 6 output written by your own model run.

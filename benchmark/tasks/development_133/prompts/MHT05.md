An office building uses an open-loop groundwater cooling system: a production well pumps 45 m³/h of groundwater at 12 °C through the chillers and the same flow is returned at 20 °C through an injection well 90 m to the east. We want to know how warm the produced water becomes after 1 and 3 years.

Aquifer: 600 m (x, west–east) × 400 m (y), two confined layers: upper fine sand from 0 to −10 m with K = 9.0×10⁻⁵ m/s, lower gravelly sand from −10 to −22 m with K = 4.6×10⁻⁴ m/s (vertical K equal to horizontal in each layer). Grid: 5 m × 5 m cells (120 columns × 80 rows). Heads are fixed at 5.0 m along the western column and 5.3 m along the eastern column in both layers, with inflowing water at 12 °C; the aquifer starts at 12 °C. Flow is steady.

Both wells are modelled with MAW (THIEM, radius 0.15 m) and screened over both layers: the production well in the cell column centred at (x, y) = (252.5, 202.5) m and the injection well at (342.5, 202.5) m. Ignore conductive heat exchange between the well bores and the aquifer (only advective exchange). Thermal properties: porosity 0.30, grain density 2650 kg/m³, grain specific heat 820 J/kg/K, grain thermal conductivity 2.6 W/m/K, water thermal conductivity 0.6 W/m/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K; longitudinal thermal dispersivity 1.0 m, transverse (horizontal and vertical) 0.1 m. Use MODFLOW 6 GWF + GWE (metres, days), TVD advection and 219 time steps of 5 d (1095 d).

Report the temperature of the produced water at t = 365 d and t = 1095 d. Write answer.json with the keys produced_temp_1yr_C and produced_temp_3yr_C (°C).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `produced_temp_1yr_C`
- `produced_temp_3yr_C`

Compute every value from MODFLOW 6 output written by your own model run.

A buried body of industrial waste (combustion residues) is still generating heat and the regulator wants to know how warm the groundwater gets downstream. The waste occupies x = 100–160 m, y = 80–120 m and the upper 10 m of the subsurface (model layers 1 and 2) and produces 1.2 W per m³ of waste, uniformly and constantly.

Model: 400 m (x, west–east) × 200 m (y, measured from the south edge), 5 m × 5 m cells (80 × 40), three layers: layer 1 from 0 to −4 m (K 3 m/d), layer 2 from −4 to −10 m (K 15 m/d), layer 3 from −10 to −20 m (K 35 m/d); vertical K is one tenth of horizontal; treat all layers as saturated (confined). Heads are fixed at 12.0 m in the western column and 11.0 m in the eastern column of every layer, with inflowing water at 10 °C; everything starts at 10 °C. Flow is steady.

Thermal properties (waste and natural deposits alike): porosity 0.30, grain density 2600 kg/m³, grain specific heat 900 J/kg/K, bulk thermal conductivity of the saturated material 2.0 W/m/K (measured), water density 1000 kg/m³ and specific heat 4184 J/kg/K; thermal dispersivities 2.0 m longitudinal, 0.2 m transverse horizontal, 0.05 m transverse vertical. Use MODFLOW 6 GWF + GWE (metres, days), TVD advection and 219 time steps of 5 d (1095 d).

Report at t = 1095 d the temperature at the monitoring well screened in model layer 2, cell centre (x, y) = (192.5, 102.5) m, and the maximum cell temperature anywhere in the model. Write answer.json with the keys temp_mw_layer2_3yr_C and max_temp_3yr_C (°C).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `temp_mw_layer2_3yr_C`
- `max_temp_3yr_C`

Compute every value from MODFLOW 6 output written by your own model run.

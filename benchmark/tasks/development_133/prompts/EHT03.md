For a soil-warming trial we buried an electric heating mat horizontally at 5 m depth in saturated ground and want the steady operating temperature of the mat. The mat dissipates 12 W per m² of mat area. The ground surface is held at 10 °C, and the ground at 10.25 m depth also stays at 10 °C.

Model a 1 m × 1 m vertical column in MODFLOW 6 GWE (conduction only, no flow) with 41 layers of 0.25 m (0 to 10.25 m depth). Hold the top layer (0–0.25 m) and the bottom layer (10.0–10.25 m) at 10 °C. The mat lies in layer 21 (5.00–5.25 m depth); put its heat into that cell. Soil data: porosity 0.30, in-situ (bulk) thermal conductivity of the saturated soil 2.2 W/m/K as measured with a needle probe, grain density 2700 kg/m³, grain specific heat 820 J/kg/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K. Start from 10 °C everywhere and run long enough to reach steady state.

Report the steady temperature of the mat layer (layer 21). Write answer.json with the key mat_layer_temp_steady_C (°C).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `mat_layer_temp_steady_C`

Compute every value from MODFLOW 6 output written by your own model run.

A single borehole heat exchanger (BHE) fully penetrates a 25 m thick confined aquifer with negligible groundwater flow. It extracts heat continuously at 60 W per metre of borehole. The aquifer is initially at 12.0 °C. Properties: porosity 0.25, grain thermal conductivity 3.0 W/m/K, water thermal conductivity 0.6 W/m/K, grain density 2650 kg/m³, grain specific heat 800 J/kg/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K.

Build a single-layer MODFLOW 6 GWE model (conduction only, metres and days) 25 m thick with 201 × 201 cells of 0.5 m; place the BHE as an energy sink in the central cell, start at 12 °C everywhere (outer edges insulated) and run 180 time steps of 1 d.

Report the temperature drop (initial minus current temperature, positive for cooling) in the cell 3.0 m due east of the BHE cell (6 cells east) after 180 days. Write answer.json with the key temp_drop_r3m_180d_K (K).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `temp_drop_r3m_180d_K`

Compute every value from MODFLOW 6 output written by your own model run.

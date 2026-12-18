A waterworks pumps a riverbank-filtration well next to a river during a hot summer, and we want to know how warm the pumped water becomes after 60 and 120 days of river water at 24 °C (groundwater is 11 °C).

Aquifer: 600 m (x, west–east) × 400 m (y, from the south edge), 5 m × 5 m cells (120 × 80), two layers: layer 1 from 10 m down to 4 m (unconfined, horizontal K 1.0×10⁻⁴ m/s), layer 2 from 4 m to −10 m (confined, horizontal K 7.0×10⁻⁴ m/s); vertical K one tenth of horizontal. The southern row of cells is held at 7.4 m in both layers with inflowing groundwater at 11 °C; the other edges are no-flow. Start from 7.4 m and 11 °C everywhere. Flow is steady; use the Newton formulation.

River (SFR): flows west to east along the row of cells centred at y = 302.5 m, one 5 m reach per column (120 reaches, reach 1 at the west edge), width 15 m, gradient 0.0003, streambed top 7.0 − 0.0003·x m (x = reach-centre distance from the west edge), streambed thickness 1.0 m, streambed K 2.0×10⁻⁵ m/s, Manning n 0.033, connected to layer 1. Upstream inflow 2.5 m³/s at 24 °C. SFE streambed conduction: conductivity 1.8 W/m/K, thickness 40 cm; all reaches start at 11 °C.

Well (MAW, THIEM, radius 0.2 m) in the cell column centred at (302.5, 272.5) m, screened over both layers, pumping 50 L/s; ignore conductive exchange between well bore and aquifer. Thermal properties: porosity 0.25, grain density 2650 kg/m³, grain specific heat 860 J/kg/K, grain thermal conductivity 2.7 W/m/K, water thermal conductivity 0.6 W/m/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K; thermal dispersivity 1.0 m longitudinal, 0.1 m transverse (horizontal and vertical). Use MODFLOW 6 GWF + GWE (metres, days), TVD advection, 120 time steps of 1 d.

Report the temperature of the pumped water at t = 60 d and t = 120 d. Write answer.json with the keys pumped_temp_60d_C and pumped_temp_120d_C (°C).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `pumped_temp_60d_C`
- `pumped_temp_120d_C`

Compute every value from MODFLOW 6 output written by your own model run.

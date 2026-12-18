A gravel-pit lake is fed by a small creek that is warm in summer (21 °C, 25 L/s). We need the lake temperature after 45 days and the groundwater temperature at a monitoring well downstream of the lake.

Aquifer: 600 m (x, west–east) × 400 m (y, from the south edge), 10 m × 10 m cells (60 × 40), two layers: layer 1 from 20 m to 14 m (unconfined), layer 2 from 14 m to 0 m; horizontal K 3.5×10⁻⁴ m/s, vertical K one tenth of that. Heads fixed at 18.6 m in the western column and 17.8 m in the eastern column of both layers, inflowing groundwater at 10 °C. Start from 18.3 m and 10 °C everywhere. Flow is steady (Newton formulation).

Lake (LAK + LKE): occupies the layer-1 cells in x = 250–350 m, y = 160–240 m (those cells are removed from the aquifer grid), bottom at 14 m. Connect it to every adjacent layer-1 cell through the pit walls (horizontal connections, connection width 10 m, connection length 5 m) and to the layer-2 cells beneath it (vertical), all with a lakebed leakance of 0.5 1/d. Starting stage 18.3 m; one outlet (weir, invert 18.30 m, width 4 m) that leaves the model. Lakebed heat conduction: conductivity 1.2 W/m/K, thickness 50 cm. Initial lake temperature 12 °C. No rainfall or evaporation.

Creek (SFR + SFE): runs from the western edge eastwards along the row centred at y = 205 m to the lake's western shore, one 10 m reach per column (25 reaches), width 3 m, gradient 0.001, streambed top 18.6 − 0.001·x m (x = reach-centre distance from the west edge), streambed thickness 0.5 m, streambed K 0.2 m/d, Manning n 0.035. Inflow into reach 1: 25 L/s at 21 °C. All water leaving the last reach goes into the lake through the water mover (MVR, factor 1.0). Streambed heat conduction: 1.5 W/m/K over 30 cm. Reaches start at 10 °C.

Thermal properties: porosity 0.28, grain density 2650 kg/m³, grain specific heat 850 J/kg/K, grain thermal conductivity 2.6 W/m/K, water thermal conductivity 0.6 W/m/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K; thermal dispersivity 1.0 m longitudinal, 0.1 m transverse (horizontal and vertical). Use MODFLOW 6 GWF + GWE (metres, days), TVD advection and 90 time steps of 0.5 d.

Report at t = 45 d the lake temperature and the temperature of the layer-1 cell centred at (385, 205) m. Write answer.json with the keys lake_temp_45d_C and temp_mw_east_layer1_45d_C (°C).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `lake_temp_45d_C`
- `temp_mw_east_layer1_45d_C`

Compute every value from MODFLOW 6 output written by your own model run.

We are evaluating a pit thermal energy storage (PTES) for a district-heating network: a 30 m × 30 m pit, 12 m deep, excavated into saturated sand and filled with water heated to 70 °C at the end of summer. A floating insulated cover makes losses through the top negligible. The floor and the four side walls are lined with a watertight liner on a 30 cm layer of compacted clay-gravel whose thermal conductivity is 1.1 W/m/K; heat is lost by conduction through this liner into the ground. The water table is at the ground surface and there is no regional groundwater flow; the ground is at 10 °C.

Model it in MODFLOW 6 (metres, days) as GWF + GWE with the pit represented by a LAK lake and its temperature by LKE: domain 90 m × 90 m centred on the pit, 2 m × 2 m cells (45 × 45), 26 layers of 1 m (0 to −26 m). The pit occupies the central 15 × 15 cells in layers 1–12 (those cells are not active aquifer cells). Keep the lake at a constant stage of 0.0 m (full) with no water exchange through the liner (lakebed leakance 0); lake connections to cell faces use the face geometry (horizontal connections: width 2 m, length 1 m). Hold the head at 0.0 m and the temperature of any inflow at 10 °C in all perimeter cells of every layer. Ground properties: hydraulic conductivity 15 m/d, porosity 0.30, grain density 2650 kg/m³, grain specific heat 0.80 kJ/kg/K, grain thermal conductivity 3.0 W/m/K, water thermal conductivity 0.6 W/m/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K. Use TVD advection and 180 time steps of 1 d.

Report after 180 days the pit (lake) temperature and the ground temperature below the centre of the pit, 3 m below the pit floor (z = −15 m; interpolate linearly between the cell centres at −14.5 and −15.5 m in the central column). Write answer.json with the keys pit_temp_180d_C and ground_temp_3m_below_floor_180d_C (°C).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `pit_temp_180d_C`
- `ground_temp_3m_below_floor_180d_C`

Compute every value from MODFLOW 6 output written by your own model run.

During a summer low-flow period a small stream at 22 °C enters a reach where cool groundwater (9 °C) discharges into it. We want the stream temperature along the reach after 20 days of these conditions, including heat conduction through the streambed.

Aquifer: 2000 m long (x, west to east) and 400 m wide (y), one unconfined layer (top 104 m, bottom 80 m), 20 m × 20 m cells (100 columns × 20 rows), horizontal K = 4.0×10⁻⁴ m/s. The northernmost and southernmost rows are held at a head of 101.0 m with groundwater at 9 °C; heads start at 101.0 m and the aquifer at 9 °C. Flow is steady (Newton formulation).

Stream (SFR): runs west to east along row 11 (counting from the north, rows centred at y = 190 m), one reach per column (100 reaches of 20 m, reach 1 at the west edge), width 6 m, gradient 0.0005, streambed top 100.6 − 0.0005·x m (x = reach-centre distance from the west edge), streambed thickness 0.5 m, streambed K 2.0×10⁻⁶ m/s, Manning n 0.035. Upstream inflow into reach 1: 35 L/s at 22 °C. Streambed heat conduction (SFE): thermal conductivity of the streambed 1.4 W/m/K over a conduction thickness of 25 cm. All reaches start at 9 °C.

Aquifer thermal properties: porosity 0.28, grain density 2650 kg/m³, grain specific heat 880 J/kg/K, grain thermal conductivity 2.7 W/m/K, water thermal conductivity 0.6 W/m/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K. Use MODFLOW 6 GWF + GWE (metres, days), TVD advection and 80 time steps of 0.25 d.

Report the SFE stream temperatures at t = 20 d in reach 50 (whose downstream end is at x = 1000 m) and in reach 100 (outlet). Write answer.json with the keys stream_temp_1km_20d_C and stream_temp_outlet_20d_C (°C).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `stream_temp_1km_20d_C`
- `stream_temp_outlet_20d_C`

Compute every value from MODFLOW 6 output written by your own model run.

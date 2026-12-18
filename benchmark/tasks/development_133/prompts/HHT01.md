We are assessing a single-well aquifer thermal energy storage (ATES) pilot: warm water from summer cooling is stored and recovered for heating. The cycle is (1) injection for 120 days at 30 m³/h and 18 °C, (2) a 60-day storage period with the well idle, (3) recovery for 120 days at 30 m³/h. The ambient groundwater temperature is 11 °C.

Layering (all horizontal, confined): clay 0 to −10 m, sand aquifer −10 to −30 m, clay −30 to −40 m. Represent each with 5 m thick layers (8 layers in total). Sand: horizontal K 2.9×10⁻⁴ m/s, porosity 0.30, grain thermal conductivity 2.8 W/m/K. Clay: horizontal K 1.0×10⁻³ m/d, porosity 0.45, grain thermal conductivity 1.6 W/m/K. Vertical K is one tenth of horizontal everywhere. Common: grain density 2650 kg/m³, grain specific heat 0.85 kJ/kg/K, water thermal conductivity 0.6 W/m/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K; thermal dispersivity 1.0 m longitudinal and 0.1 m transverse (horizontal and vertical). No regional flow: the head is 0.0 m everywhere initially and fixed at 0.0 m along the lateral edges of the sand layers (inflow there at 11 °C); everything starts at 11 °C.

The well is a multi-aquifer well (MAW, THIEM, radius 0.15 m) screened over the whole sand aquifer (its four layers) and placed at the centre of the model; ignore conductive exchange between well bore and aquifer. Use a rectilinear grid symmetric about the well with cells of at most 2 m within 20 m of the well, widths growing by no more than 15 % per cell beyond that up to at most 25 m, and lateral boundaries at least 300 m from the well. Use MODFLOW 6 GWF + GWE (metres, days), three stress periods, time steps of 2 d and TVD advection.

Report (a) the produced-water temperature at the end of the recovery period and (b) the thermal energy recovered during the recovery period relative to the 11 °C ambient, Σ Q·ρw·cw·(T_prod − 11 °C)·Δt over the recovery time steps (using each step's end-of-step produced temperature), in MWh. Write answer.json with the keys produced_temp_end_C (°C) and recovered_energy_MWh (MWh).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `produced_temp_end_C`
- `recovered_energy_MWh`

Compute every value from MODFLOW 6 output written by your own model run.

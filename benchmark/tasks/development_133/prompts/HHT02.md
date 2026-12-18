An open-loop heat-pump system heats a school with groundwater. A production well pumps 18 L/s; the heat pump always extracts 200 kW from that water and the cooled water is returned through an injection well 120 m downgradient at the same rate. The reinjection temperature therefore depends on the produced temperature: on each day it equals the produced-water temperature at the end of the previous day minus P/(ρw·cw·Q) (on the first day use the initial 12 °C as the previous value). We want the produced temperature after 10 years and the day on which it first drops below 11.5 °C.

Aquifer: 800 m (x, west–east) × 500 m (y), 10 m × 10 m cells (80 × 50), two confined layers: 0 to −8 m with horizontal K 1.2×10⁻⁴ m/s and −8 to −20 m with 5.2×10⁻⁴ m/s; vertical K one fifth of horizontal. Heads fixed at 10.0 m in the western column and 8.0 m in the eastern column of both layers, with inflowing groundwater at 12 °C; the aquifer starts at 12 °C. Flow is steady. Both wells are screened in both layers and modelled with WEL, splitting each well's rate between the layers in proportion to layer transmissivity: the production well in the cell column centred at (x, y) = (355, 255) m, the injection well at (475, 255) m. The produced-water temperature is the flow-weighted temperature of the two production cells.

Thermal properties: porosity 0.28, grain density 2650 kg/m³, grain specific heat 840 J/kg/K, grain thermal conductivity 2.5 W/m/K, water thermal conductivity 0.6 W/m/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K; thermal dispersivity 2.0 m longitudinal, 0.2 m transverse horizontal, 0.02 m transverse vertical. Use MODFLOW 6 GWF + GWE in one simulation (metres, days), TVD advection, one stress period of 3650 daily time steps, and update the reinjection temperature every day while the model runs (the MF6 shared library for the API is /opt/agentflopy/envs/flopy/bin/libmf6.so; modflowapi is installed).

Report the produced-water temperature at the end of day 3650 and the time (in days, interpolated linearly between daily values) when the produced-water temperature first falls below 11.5 °C. Write answer.json with the keys produced_temp_10yr_C (°C) and time_below_11p5C_d (days).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `produced_temp_10yr_C`
- `time_below_11p5C_d`

Compute every value from MODFLOW 6 output written by your own model run.

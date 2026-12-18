A bank-filtration strip next to a river is fed by warm river water in late summer, and I would like to know how far the warm front has advanced after 100 days. Treat it as a 1-D problem: a confined sand strip 150 m long, 1 m wide and 5 m thick, horizontal hydraulic conductivity 30 m/d. River water enters across the upstream end (x = 0) at a constant Darcy flux of 0.30 m/d (i.e. 1.5 m³/d through the 5 m² cross-section) and a temperature of 18.0 °C; it enters as an advective heat flux only, with no conductive heat exchange across that end. The downstream end (x = 150 m) is held at a head of 10.0 m. The aquifer starts at 9.0 °C.

Thermal properties: porosity 0.30; grain density 2650 kg/m³; grain specific heat 0.84 kJ/kg/K; grain thermal conductivity 2.6 W/m/K; water thermal conductivity 0.6 W/m/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K. Neglect thermal dispersivity.

Use MODFLOW 6 (GWF + GWE, metres and days) with 300 columns of 0.5 m, steady flow, the TVD advection scheme and 200 time steps of 0.5 d. Put the inflow into the first cell as a specified flow carrying 18 °C water and the fixed head in the last cell.

Report the temperature at x = 45 m (linear interpolation between cell centres) at t = 100 d. Write answer.json with the key temp_x45m_100d_C (°C).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `temp_x45m_100d_C`

Compute every value from MODFLOW 6 output written by your own model run.

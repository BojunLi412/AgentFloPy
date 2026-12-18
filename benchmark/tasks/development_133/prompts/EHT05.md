We are testing an aquifer thermal storage well: warm water is injected into a confined aquifer and an observation well 30 m away tells us when the thermal front arrives. The aquifer is 20 m thick, horizontal hydraulic conductivity 25 m/d, porosity 0.25, at 10.0 °C. The injection well fully penetrates the aquifer and injects 5.0 L/s of water at 20.0 °C. Grain density 2650 kg/m³, volumetric heat capacity of the solid grains 2.2 MJ/m³/K, grain thermal conductivity 2.8 W/m/K, water thermal conductivity 0.6 W/m/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K. Neglect thermal dispersivity.

Build a single-layer MODFLOW 6 GWF + GWE model (metres and days): 161 × 161 cells of 2 m (322 m square), injection well in the central cell, all perimeter cells at a constant head of 50 m with inflowing water at 10 °C, steady flow, TVD advection, 280 time steps of 0.5 d (140 d). The observation well is the cell 15 columns east of the injection cell (30 m).

Report the time at which the temperature in the observation cell first reaches 15.0 °C, interpolating linearly between time steps. Write answer.json with the key time_to_15C_at_30m_d (days).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `time_to_15C_at_30m_d`

Compute every value from MODFLOW 6 output written by your own model run.

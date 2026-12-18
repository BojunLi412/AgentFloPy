We are converting a warehouse into a heated workshop and I want a quick check of how fast heat from the new floor heating penetrates the ground. The slab sits directly on saturated silty sand: the water table is at the slab base and there is no groundwater flow worth modelling. Before the heating starts the ground is at a uniform 8.0 °C. At t = 0 the slab–soil interface is raised to 20.0 °C and held there.

Ground properties: porosity 0.35; solid grains: thermal conductivity 2.9 W/m/K, density 2650 kg/m³, specific heat 840 J/kg/K; pore water: thermal conductivity 0.6 W/m/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K.

Please build this as a MODFLOW 6 GWE model (heat conduction only, no flow model needed) with metres and days as model units: a 1-D vertical column of 1 m × 1 m cells made of 200 layers, each 0.05 m thick (0 to 10 m depth). Apply the 20 °C as a constant temperature in the top cell (0–0.05 m), start everything else at 8 °C, and run to t = 60 d with 120 time steps of 0.5 d.

Report the temperature 1.5 m below the interface at t = 60 d, interpolated linearly between the two nearest cell centres. Write answer.json with the key temp_1p5m_60d_C (°C).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `temp_1p5m_60d_C`

Compute every value from MODFLOW 6 output written by your own model run.

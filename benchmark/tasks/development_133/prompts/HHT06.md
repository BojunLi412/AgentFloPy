We are designing a field of nine borehole heat exchangers (BHEs) for a residential block and want to know how far the ground cools after 25 years of continuous heat extraction.

Subsurface: 400 m (x, west–east) × 300 m (y, from the south edge), 10 m × 10 m cells (40 × 30), 16 layers of 10 m from 0 to −160 m. Layers 3–6 (−20 to −60 m) are a sand aquifer: horizontal K 1.5×10⁻⁴ m/s, porosity 0.25, bulk thermal conductivity 2.6 W/m/K. All other layers are glacial till: horizontal K 5.0×10⁻⁸ m/s, porosity 0.20, bulk thermal conductivity 2.1 W/m/K. Vertical K is one tenth of horizontal; treat all layers as confined. Conductivities are bulk values of the saturated material. Grain density 2650 kg/m³, grain specific heat 850 J/kg/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K; thermal dispersivity 2.0 m longitudinal, 0.2 m transverse horizontal, 0.02 m transverse vertical. Groundwater flows through the aquifer layers only: heads fixed at 30.0 m in the western column and 29.2 m in the eastern column of layers 3–6. Flow is steady.

Thermal boundary conditions: the mean ground-surface temperature, 9.5 °C, is held as a constant temperature in every layer-1 cell, and a geothermal heat flux of 65 mW/m² enters through the base of the model (apply it to the bottom-layer cells). Before the BHEs start, the ground is in its undisturbed steady state: the 1-D conductive geotherm, 9.5 °C at the centre of layer 1 and increasing downward according to the heat flux and the layer conductivities; groundwater entering across the western boundary has the undisturbed temperature of its layer.

BHEs: a 3 × 3 field at cell centres x = 145, 165, 185 m and y = 135, 155, 175 m, each with an active length from −10 m to −100 m (layers 2–10), each extracting 25 W per metre of active length continuously for 25 years. Represent each BHE as an energy sink in the cells it passes through. Use MODFLOW 6 GWF + GWE (metres, days), TVD advection, and 300 equal time steps over 25 × 365 days.

Report after 25 years the mean temperature of all 81 BHE cells and the temperature of the cell centred at (235, 155) m in layer 4 (−30 to −40 m). Write answer.json with the keys bhe_mean_temp_25yr_C and temp_mw_layer4_25yr_C (°C).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `bhe_mean_temp_25yr_C`
- `temp_mw_layer4_25yr_C`

Compute every value from MODFLOW 6 output written by your own model run.

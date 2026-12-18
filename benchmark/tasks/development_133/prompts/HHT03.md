A data centre wants to cool with groundwater: an extraction well pumps groundwater and the same flow is returned at a fixed 20 °C through a reinjection well 150 m to the east. A neighbouring brewery pumps 3 L/s from a supply well and has an agreement that its water may not warm by more than 1.5 K above the natural 12 °C, i.e. its produced water must be at most 13.5 °C after 5 years of data-centre operation. What is the largest constant cooling flow (L/s, same rate in both data-centre wells) that meets this, and how warm is the data centre's own extracted water after 5 years at that rate?

Aquifer: 1200 m (x, west–east) × 800 m (y, measured from the south edge), 10 m × 10 m cells (120 × 80), two confined layers: 0 to −10 m with horizontal K 6.0×10⁻⁵ m/s and −10 to −25 m with 3.0×10⁻⁴ m/s; vertical K one tenth of horizontal. Heads fixed at 20.0 m in the western column and 18.2 m in the eastern column of both layers, inflowing groundwater at 12 °C; the aquifer starts at 12 °C. Flow is steady. All three wells are screened in both layers and modelled with WEL, with each well's rate split between the layers in proportion to layer transmissivity; a well's water temperature is the flow-weighted temperature of its two cells. Well cell centres: data-centre extraction (405, 405) m, data-centre reinjection (555, 405) m, brewery (805, 555) m.

Thermal properties: porosity 0.27, grain density 2650 kg/m³, grain specific heat 0.88 kJ/kg/K, grain thermal conductivity 2.9 W/m/K, water thermal conductivity 0.6 W/m/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K; thermal dispersivity 3.0 m longitudinal, 0.3 m transverse horizontal, 0.03 m transverse vertical. Use MODFLOW 6 GWF + GWE (metres, days), TVD advection and one stress period of 1825 d with 91 equal time steps. Find the rate to within 0.1 L/s.

Write answer.json with the keys max_rate_L_per_s (L/s) and extraction_temp_5yr_C (°C, the data-centre extraction well's water temperature at 5 years when operated at that rate).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `max_rate_L_per_s`
- `extraction_temp_5yr_C`

Compute every value from MODFLOW 6 output written by your own model run.

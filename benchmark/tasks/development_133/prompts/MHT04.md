A managed-aquifer-recharge basin receives treated effluent that is warm in summer (24 °C), and we need the temperature at two monitoring wells after 150 days of continuous operation. Groundwater is at 11 °C.

Aquifer: unconfined sand, 300 m × 300 m, one layer from 0 m (base) to 30 m (land surface), 5 m × 5 m cells (60 × 60), horizontal K 1.2×10⁻⁴ m/s, specific yield 0.20, specific storage 1×10⁻⁵ 1/m. Heads are fixed at 15.0 m along the western column and 14.4 m along the eastern column (inflowing water at 11 °C); start from the corresponding steady regional water table (heads varying linearly between the two boundary columns). The basin covers x = 130–170 m, y = 130–170 m (the 8 × 8 cells inside). It receives 18.5 L/s, spread uniformly over the basin floor, at 24 °C, from t = 0. Simulate the 15 m thick unsaturated zone below the basin with UZF (no evapotranspiration): vertical saturated K 1.75×10⁻⁵ m/s, residual water content 0.05, saturated water content 0.32, initial water content 0.10, Brooks–Corey exponent 4.0, surface depression depth 0.5 m; 15 trailing waves and 40 wave sets. Unsaturated-zone heat transport with UZE (all UZF cells start at 11 °C).

Thermal properties: porosity 0.32, grain density 2650 kg/m³, grain specific heat 850 J/kg/K, grain thermal conductivity 2.5 W/m/K, water thermal conductivity 0.6 W/m/K, water density 1000 kg/m³ and specific heat 4184 J/kg/K. Use MODFLOW 6 GWF + GWE (metres, days), transient flow with the Newton formulation, TVD advection, 150 time steps of 1 d.

Report the aquifer temperatures at t = 150 d at MW-1, cell centre (x, y) = (222.5, 147.5) m, and MW-2, cell centre (152.5, 212.5) m (y measured from the southern edge). Write answer.json with the keys temp_mw1_150d_C and temp_mw2_150d_C (°C).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `temp_mw1_150d_C`
- `temp_mw2_150d_C`

Compute every value from MODFLOW 6 output written by your own model run.

A treatment plant discharges 600 m3/d of effluent containing 6.0 mg/L phosphorus (as P) to an infiltration basin, and a homeowner's well downgradient worries us. Use MODFLOW 6 (GWF + GWT) through FloPy. Build a one-layer plan-view model, 800 m (x, west-east) by 500 m (y, south-north), 10 m cells, confined, 15 m thick. K is 15 m/d (sand) except a buried gravel channel with K = 70 m/d occupying cells whose centres satisfy 180 < x < 760 m and |y - (215 + 0.04 (x - 200))| < 35 m, and a silt lens with K = 1.5 m/d where 300 < x < 450 m and 80 < y < 170 m (assign by cell centre). The west and east columns are constant heads of 30.0 m and 27.6 m; north and south edges are no-flow. The basin covers cell centres with 150 < x < 250 m and 200 < y < 300 m; apply the effluent as uniform infiltration over those cells starting at t = 0. Ambient groundwater has 0.04 mg/L P, both initially and in the water entering across the boundaries; the native sediment is in sorption equilibrium with it. Porosity 0.32; the sand grains have a particle density of 2.65 g/cm3. Phosphate sorption follows a Langmuir isotherm S = Smax K_L C / (1 + K_L C) with Smax = 30 mg P per kg of dry sediment and K_L = 0.05 L/mg. Longitudinal dispersivity 8 m, transverse 0.8 m, no diffusion, no other reactions. The domestic well pumps 5 US gpm from the cell centred at (555, 235) m. Use TVD advection and 10-day steps. Use years of 365.25 days. When does the phosphorus concentration in the domestic well first exceed 0.10 mg/L (linear interpolation between time steps), and what is it after 8 years? Report answer.json with keys time_well_exceeds_0p10_mgP_yr (years) and p_well_8yr_mg_per_L (mg/L as P).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `time_well_exceeds_0p10_mgP_yr`
- `p_well_8yr_mg_per_L`

Compute every value from MODFLOW 6 output written by your own model run.

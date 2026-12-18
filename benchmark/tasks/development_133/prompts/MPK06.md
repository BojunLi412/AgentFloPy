We need a long-term nitrate estimate for Mill Creek where it leaves our study reach, to support a TMDL review. Please build a MODFLOW 6 model (groundwater flow plus groundwater transport, with the creek simulated by the SFR package and in-stream transport by SFT) and report steady-state values. Nitrate is expressed as mg/L nitrate-N throughout.

Aquifer and grid: a rectangular alluvial valley 3,000 m long west-east (x = 0 to 3,000 m) and 1,500 m wide south-north (y = 0 to 1,500 m). Use one layer of 50 m x 50 m cells (30 rows x 60 columns), top 106 m, bottom 76 m, treated as confined (constant transmissivity over the full 30 m). Horizontal K is 30 m/d where x < 1,800 m and 70 m/d where x > 1,800 m, except the clay-rich northern strip y > 1,100 m, which has K = 12 m/d along its whole length. Effective porosity 0.28, longitudinal dispersivity 20 m, transverse dispersivity 2 m, no molecular diffusion. The north and south valley walls are no-flow. The westernmost column of cells (x = 0-50 m) is a fixed head of 102.5 m; groundwater entering the model there carries 4.0 mg/L. The easternmost column (x = 2,950-3,000 m) is a fixed head of 96.2 m (groundwater only leaves there). Areal recharge from irrigated fields is 400 mm/yr everywhere and carries 14 mg/L. Nitrate in groundwater undergoes first-order denitrification with a half-life of 8 years; nothing reacts in the creek.

Creek: it runs straight west to east through the cell row centred at y = 725 m (cells spanning y = 700-750 m), one SFR reach per column (60 reaches, reach 1 in the westernmost column, flowing east). It meanders, so the channel length inside each 50 m column is 55 m. Streambed top elevation at the midpoint of reach i (i = 1..60) is 100.0 - 0.0012 x 55 x (i - 0.5) m, channel slope 0.0012 m/m, rectangular channel 12 m wide, Manning's n = 0.035 (SI units, s/m^(1/3)), streambed sediment 0.5 m thick with vertical K = 0.3 m/d. No rainfall or evaporation on the creek. Inflow at the upstream end of reach 1 is 0.12 m3/s with 1.2 mg/L. The municipal wastewater plant discharges 1.2 million US gallons per day of effluent at 22 mg/L into reach 20 (the column spanning x = 950-1,000 m).

Run flow at steady state and run transport (starting from zero nitrate everywhere) long enough to reach steady state (80 years or more is sufficient). Report in answer.json:
- nitrate_gauge_mg_per_L: steady-state nitrate concentration of the water leaving reach 60 (the gauge), in mg/L
- nitrate_load_gauge_kg_per_d: steady-state nitrate-N load passing the gauge (flow leaving reach 60 times its concentration), in kg/d

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `nitrate_gauge_mg_per_L`
- `nitrate_load_gauge_kg_per_d`

Compute every value from MODFLOW 6 output written by your own model run.

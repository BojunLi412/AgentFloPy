A town supply well taps a confined valley-fill aquifer that is 1500 m long (x, west to east) and 800 m wide (y), 30 m thick, K = 15 m/d, porosity 0.25. The north, south and east sides are impermeable. Along the west side the aquifer is fed by regional groundwater: model the westernmost column of cells as constant head 50.0 m; water entering there carries 4.0 mg/L nitrate-N. Recharge of 250 mm/yr reaches the aquifer everywhere and carries 18 mg/L nitrate-N (agricultural land). The well pumps 300 US gpm continuously from the cell centred at x = 1010 m, y = 390 m (y measured from the south edge). Use MODFLOW 6 (GWF + GWT) through FloPy. Use 20 m x 20 m cells (75 columns x 40 rows), one layer, dispersivities 10 m (longitudinal) and 1 m (transverse), initial nitrate-N 4.0 mg/L everywhere. Use years of 365.25 days. What is the long-term (steady-state) nitrate-N concentration in the pumped water? Report answer.json with key no3n_well_longterm_mg_per_L (mg/L as N).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `no3n_well_longterm_mg_per_L`

Compute every value from MODFLOW 6 output written by your own model run.

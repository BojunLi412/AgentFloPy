A leaking wastewater lagoon releases ammonium into a sand aquifer; downgradient it nitrifies to nitrate. We need the long-term (steady-state) ammonium and nitrate in a farm well. Use MODFLOW 6 (GWF + GWT) through FloPy. Build a one-layer confined plan-view model 800 m (x) by 400 m (y), 10 m thick, 10 m cells. K = 18 m/d except 4 m/d where 200 < x < 330 m and y > 230 m, and 35 m/d where 250 < x < 600 m and 150 < y < 230 m (cell centres). West and east columns are constant heads of 20.0 m and 18.4 m with nitrogen-free inflow; north and south are no-flow. The lagoon leaks 150 m3/d spread uniformly over the cells centred within 100 < x < 160 m and 180 < y < 220 m; the leakage contains 40 mg/L ammonium (as NH4+) and no nitrate. Porosity 0.30, dry bulk density 1700 kg/m3. Ammonium sorbs linearly with Kd = 1.5 L/kg; nitrate does not sorb. Nitrification is first order with a half-life of 300 days and acts only on ammonium in solution (exchangeable ammonium on the sediment is not nitrified); each mole of NH4+ nitrified yields one mole of NO3-. Nitrate denitrifies with a half-life of 2.0 years. Dispersivities 10 m (longitudinal) and 1 m (transverse), no diffusion. The farm well pumps 20 US gpm from the cell centred at (405, 205) m. Use years of 365.25 days. Report the steady-state concentrations in the farm well in answer.json with keys nh4_well_steady_mg_per_L (mg/L as NH4+) and no3_well_steady_mg_per_L (mg/L as NO3-).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `nh4_well_steady_mg_per_L`
- `no3_well_steady_mg_per_L`

Compute every value from MODFLOW 6 output written by your own model run.

Since 2016-04-01 a stormwater infiltration pond has received runoff containing 40 ug/L desethylatrazine (DEA). Monitoring well MW-2 has been sampled since 2017 and we need Kd and the degradation half-life of DEA at this site, then a forecast for a supply well. Use MODFLOW 6 (GWF + GWT) through FloPy. Build a one-layer confined plan-view model 700 m (x) by 300 m (y), 15 m thick, 10 m cells. K = 22 m/d except 7 m/d where 150 < x < 330 m and y > 185 m, and 45 m/d where 300 < x < 520 m and 115 < y < 175 m (cell centres). West and east columns are constant heads of 30.0 m and 27.2 m with DEA-free inflow; north and south no-flow. The pond covers the cells centred within 80 < x < 120 m and 130 < y < 170 m and infiltrates continuously at 0.6 inch/day with 40 ug/L DEA from t = 0 (2016-04-01). Porosity 0.32, dry bulk density 1700 kg/m3. Sorption is linear (Kd unknown) and degradation is first order (half-life unknown), acting on dissolved and sorbed DEA alike. Dispersivities 6 m and 0.6 m, no diffusion, TVD advection, 10-day time steps. The supply well, in the cell centred at (435, 145) m, has pumped 30 US gpm since 2016-04-01. MW-2 is the cell centred at (235, 155) m; its DEA results (ug/L) are: 2017-10-12: 0.145; 2018-09-20: 1.29; 2019-04-03: 1.97; 2019-10-16: 2.4; 2020-06-09: 2.65; 2021-03-30: 2.75; 2022-05-18: 2.78; 2023-08-22: 2.79; 2024-10-02: 2.79. Use years of 365.25 days. Calibrate Kd and the half-life by least squares on the MW-2 concentrations (simulated values interpolated linearly in time to the sample dates). Then, with the calibrated values, when does DEA in the supply well first exceed 0.5 ug/L (years after 2016-04-01, linear interpolation between steps)? Report answer.json with keys kd_fitted_L_per_kg (L/kg), half_life_fitted_yr (years) and supply_well_exceeds_0p5ug_yr (years).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `kd_fitted_L_per_kg`
- `half_life_fitted_yr`
- `supply_well_exceeds_0p5ug_yr`

Compute every value from MODFLOW 6 output written by your own model run.

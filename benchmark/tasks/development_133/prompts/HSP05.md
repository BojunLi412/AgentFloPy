A pond at a former plant leaks a contaminant towards a town supply well. Build a regional parent model with a refined child model around the pond, as GWF + GWT pairs in one MODFLOW 6 simulation joined by exchanges. Coordinates: x east, y north, origin at the south-west corner. Parent: 40 rows x 50 columns of 50 m (x 0-2500 m, y 0-2000 m), two layers: layer 1 top 20 m, bottom 0 m, Kh 30, Kv 3 m/d; layer 2 0 to -25 m, Kh 10, Kv 1 m/d; treat both as confined. The west edge is held at 28.0 m and the east edge at 16.0 m in both layers; recharge 200 mm/yr on the top layer everywhere. Child: x 500-1000 m, y 800-1200 m with 10 m cells and the same layers and properties. The pond (x 600-640 m, y 1120-1160 m) leaks 0.05 m/d in addition to the recharge, at 50 mg/L; all other water is clean. The supply well at (1825, 1025) is a multi-aquifer well (radius 0.15 m, open in both layers, THIEM skin-free) pumping 10 L/s. Transport: porosity 0.25, longitudinal dispersivity 10 m, horizontal transverse 1 m, vertical transverse 0.1 m, no diffusion; linear sorption Kd = 0.15 mL/g with bulk density 1.8 g/cm3; first-order degradation with a half-life of 5 years that acts equally on dissolved and sorbed mass; TVD advection, 10-day time steps, 15 years, initial concentration 0. Report fw_conc_pumped_year15_ug_per_L (concentration of the pumped water after 15 years, ug/L) and time_pumped_exceeds_5ug_per_L_yr (years until the pumped water first exceeds 5 ug/L).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `fw_conc_pumped_year15_ug_per_L`
- `time_pumped_exceeds_5ug_per_L_yr`

Compute every value from MODFLOW 6 output written by your own model run.

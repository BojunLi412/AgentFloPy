A leachate plume crosses from a detailed site model into a coarser downgradient model; keep them as two GWF + GWT model pairs in one MODFLOW 6 simulation, joined by exchanges. Coordinates: x east, y north, origin at the south-west corner of the site model. Site model A: x 0-500 m, y 0-400 m, 10 m cells (40 rows x 50 columns). Downgradient model B: x 500-1500 m, y 0-400 m, 20 m cells (20 x 50). One confined layer in both (top 10 m, bottom -5 m), K = 60 m/d, porosity 0.30. The west edge of A is held at 14.0 m and the east edge of B at 9.0 m; other sides are no-flow. A spill footprint x 100-130 m, y 170-200 m receives 300 mm/yr of leachate at 100 mg/L (the only recharge). The solute sorbs linearly (Kd = 0.2 mL/g, bulk density 1.70 g/cm3) and biodegrades with a half-life of 2.0 years in the dissolved phase only (sorbed mass does not degrade). Longitudinal/transverse dispersivity 5 m / 0.5 m, no diffusion, TVD advection, time steps of 10 days or less, initial concentration 0. A supply well in B at (1110, 210) pumps 8 L/s. Report conc_well_year10_ug_per_L (concentration in the well cell after 10 years, ug/L) and time_well_exceeds_5ug_per_L_yr (years until it first exceeds 5 ug/L).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `conc_well_year10_ug_per_L`
- `time_well_exceeds_5ug_per_L_yr`

Compute every value from MODFLOW 6 output written by your own model run.

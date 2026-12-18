For a wellhead-protection study we want the mean age of the water pumped by a deep supply well. Use MODFLOW 6 (GWF + GWT) through FloPy. Model the mean groundwater age (simulated as a solute) at steady state. Domain 2000 m (x) by 1000 m (y), 25 m cells, three confined layers: layer 1 (60-45 m) shallow sand Kh = 20 m/d, Kv = 2 m/d, porosity 0.30; layer 2 (45-40 m) clay aquitard Kh = 0.05 m/d, Kv = 0.002 m/d, porosity 0.45; layer 3 (40-20 m) deep sand Kh = 35 m/d, Kv = 3.5 m/d, porosity 0.25. Boundaries: in layer 3 the westernmost column is a constant head of 52.0 m (regional inflow); the easternmost column of layers 1 and 3 is a constant head of 50.0 m (discharge to a river valley); everything else is no-flow. Recharge of 300 mm/yr enters layer 1 in all columns except the easternmost. Isotope work shows that recharge reaches the water table 4 years after it infiltrates, and that the regional inflow entering the deep sand from the west is 60 years old. The supply well pumps 500 US gpm from layer 3 in the cell centred at (1312.5, 487.5) m; a shallow observation well is in layer 1 at (712.5, 487.5) m. Dispersivities: longitudinal 20 m, horizontal transverse 2 m, vertical transverse 0.2 m; no diffusion. Use years of 365.25 days. Report the steady-state mean ages in answer.json with keys age_supply_well_yr and age_shallow_obs_yr (years).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `age_supply_well_yr`
- `age_shallow_obs_yr`

Compute every value from MODFLOW 6 output written by your own model run.

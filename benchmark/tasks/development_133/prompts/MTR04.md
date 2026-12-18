A water utility blends two supply wells at its treatment plant and wants the nitrate trend. Use MODFLOW 6 (GWF + GWT) through FloPy. Build a two-layer confined model 1000 m (x) by 800 m (y, south to north) with 20 m cells: layer 1 from 30 m to 15 m (Kh = 25 m/d), layer 2 from 15 m to 0 m (Kh = 40 m/d), Kv = Kh/10, porosity 0.25. The northern row of cells (both layers) is a constant head of 32.5 m representing regional inflow, which carries 12 mg/L nitrate-N. A river runs along the southern row in layer 1 (stage 31.0 m, bed bottom 28.0 m, conductance 50 m2/d per metre of river); river water has 4.0 mg/L nitrate-N. East and west sides are no-flow. Recharge of 200 mm/yr enters layer 1 everywhere except the northern row; recharge north of y = 450 m (cell centres) is from farmland and carries 30 mg/L nitrate-N, the rest carries 1.0 mg/L. Initial nitrate-N is 5.0 mg/L everywhere. PW-1 pumps 150 US gpm from layer 1 in the cell centred at (410, 550) m; PW-2 pumps 600 US gpm from the cell centred at (650, 90) m and is screened through both layers - split its rate between the layers in proportion to layer transmissivity. Dispersivities: longitudinal 10 m, horizontal transverse 1.0 m, vertical transverse 0.1 m; no diffusion. Steady flow; simulate transport for 15 years with TVD advection and 10-day steps. Use years of 365.25 days. What is the nitrate-N concentration of the blended water arriving at the plant after 15 years, and of PW-2 alone? Report answer.json with keys plant_blend_no3n_15yr_mg_per_L and pw2_no3n_15yr_mg_per_L (mg/L as N).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `plant_blend_no3n_15yr_mg_per_L`
- `pw2_no3n_15yr_mg_per_L`

Compute every value from MODFLOW 6 output written by your own model run.

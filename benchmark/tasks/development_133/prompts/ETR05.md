A septic drain field leaches nitrate into a thin confined sand aquifer (8 m thick, K = 20 m/d, porosity 0.25, uniform hydraulic gradient 0.0025 toward +x). The drain field is small compared with the distances of interest; treat it as a point mass source at the origin delivering 1.2 kg of nitrate-nitrogen (N) per year into the aquifer, with no added water. Ambient groundwater has no nitrate. Use MODFLOW 6 (GWF + GWT) through FloPy. Simulate plan-view transport to steady state with longitudinal dispersivity 10 m and transverse dispersivity 1.0 m, no diffusion, no reactions. Treat the aquifer as laterally infinite: a domain from x = -100 m to x = 400 m and y = -150 m to y = +150 m with uniform 2 m x 2 m cells centred on the source (constant heads on the x = -100 and x = 400 m columns, nitrate-free inflow) is adequate. Use years of 365.25 days. The utility reports nitrate as mg/L NO3 (not as N). What are the steady-state nitrate concentrations at well A (x = 150 m, y = 0) and well B (x = 100 m, y = 10 m)? Report answer.json with keys no3_wellA_mg_per_L and no3_wellB_mg_per_L (mg/L as NO3).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `no3_wellA_mg_per_L`
- `no3_wellB_mg_per_L`

Compute every value from MODFLOW 6 output written by your own model run.

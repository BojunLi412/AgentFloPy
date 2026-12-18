Groundwater flowing out from beneath a former refinery carries 5.0 mg/L benzene across the full width of a narrow alluvial aquifer, and has done so for decades. I need the long-term (steady-state) benzene concentration at a monitoring well 150 m downgradient. Use MODFLOW 6 (GWF + GWT) through FloPy. Treat it as a 1-D confined aquifer strip 600 m long, 12 m thick, K = 45 m/d, hydraulic gradient 0.002 (fixed heads 30.0 m at x = 0 and 28.8 m at x = 600 m, both as constant-head cells; water entering at x = 0 carries 5.0 mg/L, the outflow end is free), porosity 0.30, longitudinal dispersivity 8 m, no diffusion. Use 2 m cells with the inflow cell centred at x = 0. Benzene sorbs linearly with Kd = 0.25 L/kg and dry bulk density 1.6 g/cm3, and biodegrades with a first-order half-life of 2.0 years; the half-life applies equally to benzene in solution and to sorbed benzene. Use years of 365.25 days. Report answer.json with key benzene_well_steady_mg_per_L (mg/L) at x = 150 m.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `benzene_well_steady_mg_per_L`

Compute every value from MODFLOW 6 output written by your own model run.

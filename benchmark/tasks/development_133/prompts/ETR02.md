An irrigation canal and a drainage ditch run parallel, 300 m apart, and the confined sand aquifer between them (10.0 m thick, K = 25 m/d, porosity 0.30) carries water from the canal to the ditch. Since t = 0 the canal has carried 20 ug/L atrazine; the aquifer was atrazine-free before. Use MODFLOW 6 (GWF + GWT) through FloPy. Model it as a 1-D strip 1 m wide with 1 m cells: the canal is a constant-head cell (stage 20.0 m) centred at x = 0 and the ditch a constant-head cell (19.4 m) centred at x = 300 m; canal water enters the aquifer with its atrazine concentration, the ditch water is atrazine-free. Use longitudinal dispersivity 4.0 m, no diffusion, TVD advection and 2-day time steps. Atrazine sorbs linearly: Koc = 100 mL/g, fraction of organic carbon 0.20 %, dry bulk density 1650 kg/m3; ignore degradation. What is the atrazine concentration at a monitoring well 40 m from the canal (x = 40 m) 540 days after the canal became contaminated? Report answer.json with key atrazine_well_540d_ug_per_L (ug/L).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `atrazine_well_540d_ug_per_L`

Compute every value from MODFLOW 6 output written by your own model run.

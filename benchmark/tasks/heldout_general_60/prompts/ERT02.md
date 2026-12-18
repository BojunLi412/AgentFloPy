A narrow alluvial aquifer can be treated as a 1-D flow tube 600 m long (unit width, 10 m saturated thickness) with steady, uniform groundwater flow at a Darcy flux of 0.06 m/d from the upgradient end towards a fixed-head downgradient end. From t = 0 the groundwater entering across the upgradient boundary carries a pesticide metabolite at 250 ug/L; the aquifer is initially free of it.

Effective porosity 0.30, longitudinal dispersivity 4.0 m, diffusion negligible. The metabolite sorbs linearly with Kd = 0.6 L/kg; the dry bulk density of the aquifer is 1.75 g/cm3. It biodegrades by first-order kinetics with a half-life of 200 days in solution and 1000 days for the sorbed fraction.

Use MODFLOW 6 (GWF + GWT) with 0.5-m cells (1200 cells) and time steps no longer than 5 days, and simulate 20 years (1 year = 365.25 days). A monitoring well is located 100 m downgradient of the upgradient boundary face; take its concentration by linear interpolation between cell centres. Report the concentration at the well after 20 years and the time at which the well concentration first reaches 10 ug/L (in years).

Write answer.json in the working directory with exactly these keys (units are in the key names): "conc_well_20yr_ug_per_L", "time_well_10ug_per_L_yr", plus "verified": true|false and "issues": [list of strings].

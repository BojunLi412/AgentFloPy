Atrazine was applied on a block of cropland for 10 years and then banned; we want to know what reaches our supply well. Please model it in MODFLOW 6 (steady GWF, transient GWT).

Aquifer: one confined layer 8 m thick (top 18 m, bottom 10 m), K = 20 m/d, porosity 0.32. Grid: 1500 m (west-east) by 900 m, 15-m square cells (60 rows x 100 columns; row 1 north, column 1 west). A river along the east edge is a fixed head of 20.0 m in every cell of column 100 (river water contains no atrazine); the other edges are no-flow. Recharge is 250 mm/yr everywhere. For the first 10 years the recharge below the cropland (rows 21-40, columns 14-40) carries 5 ug/L atrazine; all other recharge, and all recharge after year 10, is atrazine-free. The aquifer is initially atrazine-free. The supply well in row 31, column 61 pumps 600 m3/d.

Atrazine sorption follows a Freundlich isotherm S = Kf * C^n with Kf = 0.05 and n = 0.8 when S is in mg/kg and C in mg/L. The aquifer solids have a particle density of 2.65 g/cm3. Atrazine degrades in solution with a first-order half-life of 6 years; sorbed atrazine does not degrade. Dispersivities: longitudinal 10 m, transverse 1 m; no diffusion. Use the TVD scheme, the default (XT3D) dispersion formulation and 15-day time steps, and simulate 30 years (365.25-day years).

Report the peak atrazine concentration in the pumped water over the 30 years (ug/L), and the time at which it first exceeds 0.1 ug/L (years).

Write answer.json in the working directory with exactly these keys (units are in the key names): "peak_atrazine_well_ug_per_L", "time_well_exceeds_0p1_ug_per_L_yr", plus "verified": true|false and "issues": [list of strings].

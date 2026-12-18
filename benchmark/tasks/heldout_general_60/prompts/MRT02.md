We are evaluating a pump-and-treat system for a perchlorate plume and the concentration tail is the concern. Build a MODFLOW 6 GWF + GWT model as follows.

Grid: 600 m (west-east) by 400 m, one confined layer (top 10 m, bottom 0 m), 5-m square cells (80 rows x 120 columns; row 1 north, column 1 west). Equivalent hydraulic conductivity of the aquifer: 15 m/d in columns 1-60 and 30 m/d in columns 61-120. Fixed heads: 20.6 m in every cell of column 1 and 20.0 m in every cell of column 120; the water entering from the west is perchlorate-free. North and south edges are no-flow. Flow is steady.

The extraction well EW-1 in row 41, column 71 pumps 250 m3/d from t = 0.

The aquifer is a mixture of interconnected sand lenses, which carry all of the flow, and silt lenses in which the water is effectively stagnant. Represent it as a dual-domain (mobile-immobile) medium: the sand occupies 35 % of the aquifer volume and has a porosity of 0.32 (pore volume per unit volume of sand); the silt occupies the other 65 % and has a porosity of 0.45 (per unit volume of silt). Solute exchange between silt water and sand water follows dC_im/dt = k (C_m - C_im), where C_im is the silt pore-water concentration, C_m the sand pore-water concentration and k = 0.004 per day. Perchlorate does not sorb or degrade. Dispersivities: longitudinal 5 m, transverse 0.5 m; no diffusion.

Initial condition: the plume has been in place for about 30 years, so inside the plume both the sand water and the silt water contain 2000 ug/L; the plume occupies rows 31-50, columns 31-60. Everywhere else the concentration is zero.

Use the TVD scheme, the default (XT3D) dispersion formulation and 10-day time steps for 8 years (365.25-day years). Report the perchlorate concentration in the water extracted by EW-1 after 1 year and after 8 years (ug/L), and the total perchlorate mass removed by EW-1 over the 8 years (kg).

Write answer.json in the working directory with exactly these keys (units are in the key names): "perchlorate_extracted_1yr_ug_per_L", "perchlorate_extracted_8yr_ug_per_L", "mass_removed_8yr_kg", plus "verified": true|false and "issues": [list of strings].

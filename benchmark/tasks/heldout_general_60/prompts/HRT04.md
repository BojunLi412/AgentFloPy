Our pump-and-treat system for a TCE plume shows strong tailing that we attribute to back-diffusion from clay lenses. Please build a dual-domain MODFLOW 6 model (GWF + GWT with the IST package) to forecast the treatment-plant influent.

Grid and flow: 500 m (west-east) by 300 m, one confined layer 12 m thick (top 12 m, bottom 0 m), 5-m square cells (60 rows x 100 columns; row 1 north, column 1 west). Equivalent K = 20 m/d. Fixed heads of 15.5 m in every cell of column 1 and 15.0 m in every cell of column 100 (clean inflow); north and south edges no-flow; flow is steady. Extraction wells (from t = 0): EW-1 in row 29, column 53 at 200 m3/d and EW-2 in row 45, column 41 at 60 m3/d. Both discharge to the same treatment plant.

Dual-domain description from the site characterisation:
- The clay lenses (immobile domain) occupy 55 % of the aquifer volume; the sand (mobile domain) the other 45 %.
- Mobile (flowing) porosity 0.135 and immobile porosity 0.22, both expressed as pore volume per unit total aquifer volume.
- Sand: dry bulk density 1.85 g/cm3 (per unit volume of sand), Kd = 0.10 L/kg. Clay: dry bulk density 1.55 g/cm3 (per unit volume of clay), Kd = 0.5 L/kg. Linear sorption.
- Mass exchange between sand water and clay water per unit aquifer volume = alpha * (C_sand - C_clay) with alpha = 1.0e-3 per day.
- No degradation. Dispersivities 5 m (longitudinal) and 0.5 m (transverse); no diffusion. Initial condition: in rows 21-40, columns 21-50 the sand water contains 1500 ug/L and the clay pore water 2400 ug/L (sorbed concentrations in equilibrium with these); everywhere else zero.

Use the TVD scheme, the default (XT3D) dispersion formulation and 10-day time steps for 15 years (365.25-day years). Report: the TCE concentration of the combined treatment-plant influent after 3 years (ug/L); the time at which the influent concentration falls below 100 ug/L for good, i.e. the last time it crosses 100 ug/L from above (years); and the total TCE mass (dissolved plus sorbed) remaining in the clay lenses after 10 years (kg).

Write answer.json in the working directory with exactly these keys (units are in the key names): "influent_tce_3yr_ug_per_L", "time_influent_below_100_ug_per_L_yr", "tce_mass_in_clay_10yr_kg", plus "verified": true|false and "issues": [list of strings].

We need a 3-D prediction of how a TCE plume from a former lagoon spreads with depth. Please set up MODFLOW 6 (GWF + GWT) as follows.

Grid: 800 m (west-east, the flow direction) by 310 m, 10-m square cells (31 rows x 80 columns; row 1 north, column 1 west) and 20 layers of 1 m from the top of the aquifer at 40 m down to its base at 20 m. Treat all layers as confined. Horizontal hydraulic conductivity from the pumping tests: 50 ft/d in the upper 8 m (layers 1-8), 12 ft/d from 8 to 12 m depth (layers 9-12) and 80 ft/d from 12 to 20 m depth (layers 13-20); vertical K is one tenth of the horizontal K. Fixed heads of 45.0 m in every layer of column 1 and 43.4 m in every layer of column 80; the inflow from the west is clean. North and south edges are no-flow; flow is steady.

Source: below the old lagoon the dissolved TCE concentration is held at 1000 ug/L in layers 1-4, rows 14-18, columns 11-13, for the whole simulation; the aquifer is otherwise initially clean.

Transport: effective porosity 0.30; dry bulk density 1.85 g/cm3; fraction of organic carbon 0.12 %; TCE Koc = 94 mL/g (linear sorption, Kd = foc*Koc). First-order degradation with a half-life of 4 years in both the dissolved and sorbed phases. Dispersivities: longitudinal 5 m, horizontal transverse 0.5 m, vertical transverse 0.05 m; no diffusion. Use the TVD scheme, the default (XT3D) dispersion formulation and 15-day time steps, and simulate 12 years (365.25-day years).

A monitoring-well cluster is located in row 16, column 41. Report the TCE concentration after 12 years in the shallow screen (layer 2, 1-2 m below the top of the aquifer) and in the deep screen (layer 8, 7-8 m below the top).

Write answer.json in the working directory with exactly these keys (units are in the key names): "tce_shallow_1to2m_12yr_ug_per_L", "tce_deep_7to8m_12yr_ug_per_L", plus "verified": true|false and "issues": [list of strings].

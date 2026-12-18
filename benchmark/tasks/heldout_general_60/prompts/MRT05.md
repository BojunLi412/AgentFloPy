An irrigated valley with a shallow water table is slowly salinising, and we want to know the salinity of the water leaving through the drains after 25 years. Please build a MODFLOW 6 model (steady groundwater flow, transient TDS transport).

Grid: 2400 m (west-east) by 1200 m, 30-m square cells (40 rows x 80 columns; row 1 north, column 1 west), one unconfined layer with land surface (model top) at 100 m and base at 85 m; K = 8 m/d. Boundaries and stresses:
- Every cell of column 1 has a fixed head of 99.0 m (regional inflow; TDS 450 mg/L).
- An unlined irrigation canal runs along the north edge: river-type cells in row 1, columns 2-80, stage 99.8 m, bed bottom 98.5 m, conductance 300 m2/d per cell; canal water TDS 350 mg/L.
- Collector drains: every cell of column 80 and the cells of row 26 in columns 21-80, drain elevation 97.0 m, conductance 600 m2/d per cell.
- Recharge from irrigation return flow and rain: 220 mm/yr on every cell, TDS 900 mg/L.
- Groundwater evapotranspiration: maximum 900 mm/yr when the water table is at land surface, decreasing linearly to zero at 2.5 m below land surface. ET removes water only; the dissolved salts stay in the aquifer.
- The south edge is no-flow.

Transport: initial TDS 450 mg/L everywhere, effective porosity 0.30, longitudinal dispersivity 20 m, transverse 2 m, no diffusion, TVD scheme, default (XT3D) dispersion formulation, 30-day time steps, 25 years (365.25-day years).

Report, at 25 years: the TDS of the combined discharge of all drains (mg/L), and the TDS at the observation well in row 11, column 41.

Write answer.json in the working directory with exactly these keys (units are in the key names): "tds_drain_outflow_25yr_mg_per_L", "tds_obs_well_25yr_mg_per_L", plus "verified": true|false and "issues": [list of strings].

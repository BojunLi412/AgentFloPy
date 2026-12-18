A petrol station's LNAPL smear zone is releasing benzene towards a municipal well. We plan an interception well and need the smallest pumping rate that protects the municipal well. Please do this with MODFLOW 6 (GWF + GWT).

Aquifer: unconfined sand, land surface (model top) 30 m, base 0 m, K = 25 m/d. Grid: 1500 m (west-east) by 800 m, 10-m square cells (80 rows x 150 columns; row 1 north, column 1 west), one layer. Fixed heads of 21.0 m in every cell of column 1 and 18.0 m in every cell of column 150; the inflow is benzene-free. North and south edges are no-flow. Recharge 150 mm/yr (benzene-free). Flow is steady for any given pumping rates.

Wells: the municipal well in row 40, column 101 pumps 0.75 MGD (US million gallons per day). The interception well is in row 40, column 46; its water is treated and discharged off-site.

Source: the dissolved benzene concentration in the smear zone (rows 39-42, columns 21-24) is 6 mg/L for the first 8 years. At the end of year 8 the LNAPL is excavated: from then on the source cells are no longer held at a fixed concentration, but the dissolved benzene already in the aquifer (including in those cells) stays. The aquifer is initially clean.

Transport: effective porosity 0.30, dry bulk density 1.75 g/cm3, fraction of organic carbon 0.001, benzene Koc = 83 L/kg (linear sorption). Benzene biodegrades only in the dissolved phase, first order, half-life 3 years; the sorbed phase does not degrade. Dispersivities 10 m (longitudinal) and 1 m (transverse), no diffusion. TVD scheme, default (XT3D) dispersion formulation, 15-day time steps, 30-year planning horizon (365.25-day years), both wells pumping from t = 0.

Find the minimum constant interception pumping rate (m3/d) for which the benzene concentration in the municipal well never exceeds 5 ug/L at any time during the 30 years. Determine it to within 1 %.

Write answer.json in the working directory with exactly these keys (units are in the key names): "min_interception_rate_m3_per_d", plus "verified": true|false and "issues": [list of strings].

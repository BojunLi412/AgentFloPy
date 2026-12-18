A dry-cleaner DNAPL source is releasing PCE, and reductive dechlorination produces TCE and cis-DCE downgradient. We need concentrations of all three compounds at a compliance monitoring well, computed with MODFLOW 6.

Flow: one confined layer 10 m thick (top 10 m, bottom 0 m); 900 m (west-east) by 360 m, 6-m square cells (60 rows x 150 columns; row 1 north, column 1 west). K = 15 m/d except a silty zone with K = 4 m/d in rows 35-60, columns 70-100. Fixed heads of 31.0 m in every cell of column 1 and 29.2 m in every cell of column 150; the inflowing water contains none of the three compounds. North and south edges are no-flow; flow is steady.

Source: in the DNAPL zone (rows 28-31, columns 21-25) the dissolved PCE concentration is held at 40 mg/L for the whole 25 years; TCE and cis-DCE are not fixed there. The aquifer is initially clean.

Transport: effective porosity 0.30, dry bulk density 1.80 g/cm3, fraction of organic carbon 0.10 %; Koc = 265 L/kg (PCE), 94 L/kg (TCE), 49 L/kg (cis-DCE); linear sorption. Dispersivities 8 m (longitudinal) and 0.8 m (transverse), no diffusion. Degradation is first order and occurs throughout the aquifer, including the source zone. Each compound degrades with the same half-life in the dissolved and the sorbed phase: PCE 2.0 years, TCE 2.5 years, cis-DCE 3.0 years. Each mole of PCE degraded produces one mole of TCE and each mole of TCE degraded produces one mole of cis-DCE (molar masses: PCE 165.83, TCE 131.39, cis-DCE 96.94 g/mol); cis-DCE degrades to vinyl chloride, which we do not track.

Use the TVD scheme, the default (XT3D) dispersion formulation and 10-day time steps for 25 years (365.25-day years). The compliance monitoring well is in row 30, column 76. Report the cis-DCE and PCE concentrations at the well after 25 years (ug/L) and the time at which TCE at the well first exceeds 5 ug/L (years, interpolated between time steps).

Write answer.json in the working directory with exactly these keys (units are in the key names): "dce_well_25yr_ug_per_L", "time_tce_well_exceeds_5_ug_per_L_yr", "pce_well_25yr_ug_per_L", plus "verified": true|false and "issues": [list of strings].

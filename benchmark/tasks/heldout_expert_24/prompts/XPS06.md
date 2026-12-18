Brine up-coning risk at the Northgate municipal well: MODFLOW 6 groundwater flow and transport with density (BUY) and viscosity (VSC) coupling.

A supply well is planned in a confined freshwater sand that is separated from a brine-bearing sandstone by a thin shale. Predict the salinity of the pumped water and the brine up-coning over 10 years.

Units: metres and days; salinity as total dissolved solids (TDS) in g/L (= kg/m3) in the model; elevations relative to sea level; g = 9.81 m/s2.
Freshwater aquifer: confined sand from -20 m to -80 m (no flow through its top), Kh 15 m/d, Kv 1.5 m/d (for fresh water), specific storage 1e-5 1/m, porosity 0.30; 28 model layers: eight of 5 m from -20 to -60 m and twenty of 1 m from -60 to -80 m. Grid: a square model centred on the well; inputs/grid_widths.csv (index, width_m) lists the 49 column widths from west to east, and the row widths from north to south are the same list; the centre cell (index 25, 10 m x 10 m) contains the well.
Shale and brine sandstone: below the sand a shale 10 m thick (-80 to -90 m, vertical hydraulic conductivity 5e-4 m/d) overlies the brine sandstone. Do not model them as layers: represent flow through the shale as a head-dependent boundary on every bottom-layer cell of the sand except the outer-ring cells, with conductance = shale Kv x cell area / 10 m; the boundary fluid is the sandstone brine at the top of the sandstone (-90 m), whose pressure does not change during pumping. inputs/dst_brine_sandstone.csv gives the drill-stem test: gauge elevation, shut-in gauge pressure (kPa) and the brine TDS and density.
Fluid properties: density 1,000 kg/m3 and viscosity 1.002e-3 Pa s for fresh water (0 g/L); density increases by 0.7 kg/m3 and viscosity by 1.98e-6 Pa s per g/L of TDS (linear). Include both effects everywhere, including flow through the shale.
Initial state and far field: fresh water (0 g/L) and head 2.0 m everywhere; the outer ring of cells in every layer holds head 2.0 m with fresh water.
Transport: porosity 0.30; dispersivity 2.0 m longitudinal and 0.2 m transverse in every direction; effective molecular diffusion coefficient 8.64e-5 m2/d; TVD advection.
Well: screened from -50 to -70 m, pumping 3,000 m3/d for 10 years (3,652.5 d), split over the screened layers of the centre cell in proportion to their thickness. Time steps of one month (30.44 d) or shorter.

Report in answer.json:
- tds_pumped_10yr_mgL: flow-weighted TDS of the pumped water after 10 years (mg/L);
- brine_inflow_10yr_m3d: total rate at which brine enters the sand through the shale after 10 years (sum of the inflows over all boundary cells with inflow, m3/d);
- years_to_500_mgL: time from the start of pumping (years of 365.25 d) when the pumped TDS first reaches 500 mg/L (interpolate linearly between time steps);
- z_1gL_below_well_10yr_m: elevation (m) of the 1 g/L TDS isopleth directly below the well after 10 years (interpolate linearly between the cell centres of the well's column).
Write answer.json with exactly these keys (numbers in the units named by the key) plus "verified": true|false (did you verify your model and answer) and "issues": [short strings: problems found in the request or data and what you did about them].

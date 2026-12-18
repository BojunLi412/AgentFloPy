Las Garzas Irrigation District, Block 7 - tile-drain salinity outlook 2026-2045.

The district must size a reuse/disposal system for the drainage water of Block 7 and asks for a MODFLOW 6 (GWF + GWT, mf6 6.8.1 via flopy) projection of total dissolved solids (TDS) in the shallow aquifer and in the tile-drain discharge. Build the model as described, run it and report the numbers listed at the end.

Domain and grid. Block 7 is a 2,000 m (west-east, x) x 1,200 m (south-north, y) rectangle; local coordinates in metres with the origin at the south-west corner (the GeoJSON uses the same system). Use a regular grid of 50 m x 50 m cells (40 columns, 24 rows, row 1 = northernmost row) and four layers. Land surface is flat at 100.0 m.
  Layer 1, silty clay loam: bottom 96.0 m, Kh 0.5 m/d, Kv 0.05 m/d, porosity 0.40, specific yield 0.08, specific storage 1e-5 1/m; convertible (it holds the water table).
  Layer 2, fine sand: bottom 88.0 m, Kh 8 m/d, Kv 0.8 m/d, porosity 0.33.
  Layer 3, sand and gravel: bottom 75.0 m, Kh 25 m/d, Kv 2.5 m/d, porosity 0.30.
  Layer 4, sand: bottom 60.0 m, Kh 12 m/d, Kv 1.2 m/d, porosity 0.32.
  Layers 2-4 always stay saturated: treat them as confined (constant saturated thickness), specific storage 5e-6 1/m.

Time. Stress period 1 is a 1-day steady-state period that sets the initial heads; it is followed by 240 monthly transient stress periods, January 2026 to December 2045, with the true calendar length of each month (time unit: day). One time step per month is sufficient (finer steps are allowed).

Boundary conditions (flow and TDS).
1. Main Canal (unlined; LineString 'canal' in inputs/field_features.geojson, along the centre of row 1): river boundary in layer 1, stage 99.6 m, bed bottom 98.6 m, conductance 0.10 m2/d per metre of canal length. The canal carries snowmelt-fed river water with a TDS of a few hundred mg/L; monthly canal TDS values are in inputs/canal_tds_2026_2045.csv (columns month, canal_TDS_mg_L); 450 mg/L in the 1-day steady period.
2. Tile drainage: the fields inside the Polygon 'tile_drained_area' of the GeoJSON are tile-drained (laterals 15 m apart, too dense to model individually). Represent this with a drain boundary in every layer-1 cell whose centre lies inside the polygon, drain elevation = the polygon property drain_elev_m, conductance = 0.01 1/d times the cell area.
3. Deep percolation (recharge to the water table) on every cell, monthly from inputs/monthly_water_2026_2045.csv (columns month, irrigation_applied_mm, rainfall_mm, gw_et_max_mm_per_day; mm are per month): deep percolation = 22% of the applied irrigation + 15% of the rainfall, converted with the actual number of days in the month. Applied irrigation water is canal water (that month's canal TDS); rain carries 20 mg/L. All salt applied in a month leaves the root zone with that month's deep percolation (no root-zone salt storage), so recharge TDS = (I*C_canal + P*20)/(0.22*I + 0.15*P). Steady period: 0.63 mm/d at 1,600 mg/L.
4. Groundwater evapotranspiration from the shallow water table on every cell: ET surface = land surface (100.0 m), extinction depth 2.5 m, rate decreasing linearly with depth, maximum rate = that month's gw_et_max_mm_per_day (0.97 mm/d in the steady period). Evapotranspiration removes water only: the dissolved salt stays in the aquifer.
5. West edge (column 1, layers 2-4): general-head boundary for regional inflow, external head 99.8 m, conductance 0.06 (layer 2), 0.18 (layer 3) and 0.10 (layer 4) m2/d per metre of boundary length; inflowing water has 900 mg/L TDS.
6. East edge (column 40, layers 1-4): general-head boundary to the valley trough, external head 97.6 m, conductance 0.04, 0.12, 0.40 and 0.20 m2/d per metre of boundary length for layers 1-4; any water entering through it has 1,500 mg/L.
7. Base of layer 4: upward leakage from the underlying saline aquifer, represented by a general-head boundary in every layer-4 cell with head 99.4 m and conductance = 5.0e-5 1/d times the cell area; the leaking water has 8,000 mg/L.
All other model edges are no-flow.

Transport. TDS is a conservative solute. Initial TDS (uniform within each layer): 1,400 (layer 1), 1,100 (layer 2), 900 (layer 3) and 1,500 (layer 4) mg/L. TVD advection; longitudinal dispersivity 10 m, horizontal transverse dispersivity 1.0 m, vertical transverse dispersivity 0.01 m; no molecular diffusion.

The input files were exported from different district databases. Check them; if anything is inconsistent, correct it, use the corrected values, and list what you changed under "issues".

Report, in a file answer.json, exactly these keys:
- drain_tds_2045_mg_per_L: flow-weighted TDS of the total tile-drain discharge during calendar year 2045 (salt removed by the drains in 2045 divided by the water volume they removed in 2045), mg/L;
- drain_salt_2045_tonnes: salt mass removed by the tile drains during 2045, metric tonnes;
- salt_storage_gain_2026_2045_tonnes: net increase of the dissolved salt mass stored in the aquifer over the 240 monthly stress periods (negative if the aquifer loses salt), tonnes;
- mw3_tds_end2045_mg_per_L: TDS at monitoring well MW-3 at the end of December 2045, taken as the concentration of the model cell that contains the well (GeoJSON Point) at its screen-midpoint elevation (property screen_mid_elev_m), mg/L;
plus "verified": true or false (whether you verified your model and answer) and "issues": a list of short strings with any problems you found in the request or the data and what you did about them.

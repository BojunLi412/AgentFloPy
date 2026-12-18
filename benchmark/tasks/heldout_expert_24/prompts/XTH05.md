Mill Creek (Class A wild trout stream) - thermal impact of the Hollow Valley Foods infiltration basin.

Hollow Valley Foods (HVF) releases treated, warm process water to an infiltration basin about 450 ft south of Mill Creek. The state agency asks for the August creek temperature at the downstream property line and the warming caused by the basin. Build a MODFLOW 6 (mf6 6.8.1 with flopy) groundwater flow (GWF) + groundwater energy (GWE) model with the creek simulated by the SFR and SFE packages, run it with and without the basin, and report the numbers below. All site data are in US customary units; you may build the model in any consistent unit system, but report in the units the keys name.

Grid and aquifer. The study area is 4,000 ft (west-east, x, along the valley) by 2,000 ft (south-north, y) in the local plant grid (US survey feet, origin at the south-west corner; inputs/site_features.geojson uses the same system). Use 50 ft x 50 ft cells (80 columns x 40 rows, row 1 = north) and three layers below a flat land surface at 520.0 ft:
- layer 1, sand and gravel: bottom 495.0 ft, Kh 150 ft/d, Kv 15 ft/d, convertible (water table), specific yield 0.20;
- layer 2, gravel: bottom 470.0 ft, Kh 60 ft/d, Kv 6 ft/d, confined;
- layer 3, weathered limestone: bottom 420.0 ft, Kh 10 ft/d, Kv 1 ft/d, confined.
Specific storage 2e-6 1/ft in all layers; initial head 513.0 ft everywhere; use the Newton formulation. The aquifer continues beyond the south and north edges: in every cell of the southernmost row (row 40) and of the northernmost row (row 1), in all three layers, put a general-head boundary with external head 518.0 ft (south) or 506.0 ft (north) and conductance = Kh x 50 ft x b / 500 ft, where b = 18.0 ft for layer 1 and the layer thickness for layers 2 and 3. The west and east edges are no-flow. Recharge: 14 in/yr on every cell.

Mill Creek. One SFR reach per model cell crossed by the creek centreline (GeoJSON LineString, y = 1,625 ft): 80 reaches of 50 ft in layer 1, numbered from the west edge (reach 1) to the east edge (reach 80), flowing east. Reach width 30 ft, slope 0.002, streambed top elevation 512.0 ft at x = 0 decreasing by 0.002 ft per ft of x (use each reach's midpoint), streambed thickness 1.5 ft, streambed hydraulic conductivity 3 ft/d, Manning's n 0.035. The flow entering reach 1 is given monthly in inputs/mill_creek_upstream_2026_2030.csv (month, flow_cfs, water_temp_F). Evaporation from the stream surface is 0.12 in/d from May to September and 0.04 in/d in the other months; include it in the stream water balance. The property-line gage is at the downstream end of reach 80.

Basin. The water released by HVF (inputs/hvf_basin_discharge_2026_2030.csv: month, discharge_gpm, discharge_temp_F) infiltrates directly into layer 1 beneath the basin footprint (GeoJSON Polygon 'HVF basin 2'), divided equally among the cells whose centres lie inside the polygon, at the listed temperature.

Thermal data (same for all layers): porosity 0.28; dry bulk density 118 lb/ft3; specific heat of the solids 0.20 BTU/(lb F); thermal conductivity of the water-saturated aquifer (bulk) 1.40 BTU/(hr ft F); water density 1,000 kg/m3 (62.43 lb/ft3), specific heat of water 4,184 J/(kg C), thermal conductivity of water 0.35 BTU/(hr ft F); thermal dispersivities 20 ft longitudinal, 2 ft horizontal transverse, 0.2 ft vertical transverse. Streambed (conduction between each reach and its aquifer cell): thermal conductivity 0.80 BTU/(hr ft F) over a thickness of 1.5 ft. Regional groundwater entering through the general-head boundaries and recharge water are at 52 F. Initial temperatures: aquifer 52 F everywhere; creek reaches 55 F. Heat exchange between the creek and the atmosphere (solar and long-wave radiation, sensible heat and evaporative cooling) is outside the scope of this assessment and must not be simulated: evaporation affects the creek water balance only. Use the UTVD advection scheme for GWE.

Time. Monthly stress periods from January 2026 to December 2030 (calendar month lengths; time unit day), 6 time steps per month, transient flow from the start.

Baseline. The 'without basin' case is the same model with no basin discharge at all (no water and no heat).

Report, in a file answer.json, exactly these keys:
- gage_temp_aug2030_F: time-averaged temperature of the creek water leaving reach 80 during August 2030, with the basin, in degF;
- basin_warming_at_gage_aug2030_F: gage_temp_aug2030_F minus the same quantity for the baseline, in degF;
- gw_discharge_to_creek_aug2030_cfs: net groundwater discharge from the aquifer into the creek summed over all 80 reaches, time-averaged over August 2030, with the basin, in cfs;
- bw2_temp_end_aug2030_F: groundwater temperature at bank well BW-2 (GeoJSON Point; screen midpoint elevation in its properties), taken as the temperature of the model cell containing that point, at the end of 31 August 2030, with the basin, in degF;
plus "verified": true or false (whether you verified your model and answer) and "issues": a list of short strings with any problems you found in the request or data and what you did about them.

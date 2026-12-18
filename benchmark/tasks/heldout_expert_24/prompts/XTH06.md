Briar Creek headwaters - long-term nitrate under current land use.

The county's calibrated MODFLOW 6 groundwater flow model of the Briar Creek headwater aquifer is in inputs/flow_model/ (simulation 'briar', one model 'briar', a single steady-state stress period). It must now be extended with a nitrate transport (GWT) model to estimate the long-term, steady-state nitrate concentrations in the groundwater that discharges to the headwater wetland and to the creek, at municipal well PW-1, and the denitrification sink. Use mf6 6.8.1 with flopy. Do not change any flow parameter, boundary condition or stress of the supplied flow model; you may change its time discretization and output control, run it as part of a larger simulation, and add auxiliary variables or SSM/SPC input needed for transport.

The flow model in brief: 1,500 m x 1,000 m, 25 m cells, 3 layers; UZF on every top cell with infiltration set by land use and groundwater discharge to land surface switched on (the water table reaches the land surface in the low-lying wetland next to the creek); GHB 'GHB-1' = regional groundwater inflow along the west edge; RIV 'RIV-1' = Briar Creek along the east edge; WEL 'LAGOON' = leakage from a dairy manure lagoon; MAW 'PW-1' = municipal well pumping 600 m3/d from layers 2-3.

Nitrate concentrations (all model concentrations as mg/L nitrate-N):
- infiltration water by land use: cropland 25, farmstead 8, pasture 8, woodland 1.0, wetland 0.5 mg/L as N. inputs/land_use.geojson holds the land-use polygons (local metres, origin at the south-west model corner); each UZF cell belongs to the polygon containing its cell centre, the 'farmstead' polygon overrides the polygon around it, and the BOUNDNAME of every UZF cell in the flow model already names its land use;
- regional groundwater entering through GHB-1: 3.0 mg/L as N;
- lagoon leakage: 708 mg/L of nitrate measured as NO3 (1 mg NO3 = 14.0067/62.0049 mg N);
- groundwater that discharges at land surface or to the creek, and water pumped by PW-1, leaves with the nitrate concentration of the groundwater; nitrate is conservative in the unsaturated zone.
In the aquifer nitrate is removed by first-order denitrification of the dissolved phase with a half-life of 30 years in layers 1 and 2 and 4 years in layer 3 (1 year = 365.25 days). No sorption. Porosity 0.30 in all layers. Dispersivities: longitudinal 10 m, horizontal transverse 1.0 m, vertical transverse 0.05 m; no molecular diffusion. Use the TVD advection scheme. Initial nitrate 3.0 mg/L as N everywhere.

Steady state. Repeat the steady flow field in every transport stress period (for example yearly periods with several time steps each) and run the transport long enough for the reported values to change by less than 0.1% over the last 100 simulated years.

Report, in a file answer.json, exactly these keys (steady state):
- seepage_nitrate_fw_mgN_per_L: flow-weighted nitrate (mg/L as N) of all groundwater that seeps out at land surface (the UZF groundwater discharge);
- creek_inflow_nitrate_fw_mgN_per_L: flow-weighted nitrate (mg/L as N) of the groundwater discharging into Briar Creek (RIV cells where water flows from the aquifer to the creek);
- pw1_nitrate_mgN_per_L: nitrate (mg/L as N) of the water pumped by PW-1 (flow-weighted over the well screen);
- denitrification_kgN_per_yr: total nitrate-N removed by denitrification in the aquifer, kg N per year;
plus "verified": true or false (whether you verified your model and answer) and "issues": a list of short strings with any problems you found in the request or data and what you did about them.

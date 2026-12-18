A landfill leachate plume (as nitrate) crosses from our regional model into the refined model of a supply wellfield. Model it with MODFLOW 6 as two GWF models joined by a GWF-GWF exchange and two GWT models joined by a GWT-GWT exchange, all in one simulation.

Geometry (prescribed, metres, x east, y north): x = 0-4000, y = 0-2000. Regional model: x = 0-2400, 200 m cells (10 rows x 12 columns). Local model: x = 2400-4000, 50 m cells (40 rows x 32 columns). Interface along x = 2400: each regional boundary cell connects to the four local cells beside it in the same layer. Two confined layers in both models:
- Layer 1: top 30.0 m, bottom 10.0 m, horizontal K = 10 m/d, vertical K = 1 m/d, porosity 0.25.
- Layer 2: 10.0 m to -20.0 m, horizontal K = 40 m/d, vertical K = 4 m/d, porosity 0.20.
Flow (steady): constant head 44.0 m in both layers of the west column (water entering there is nitrate-free) and 36.0 m in both layers of the east column of the local model. Recharge of 150 mm/yr of nitrate-free water everywhere except the landfill footprint (x = 1600-2000, y = 800-1200), where 600 mm/yr of leachate at 700 mg/L infiltrates. A losing stream runs north-south through the local-model column containing x = 2825, in layer 1: RIV stage 38.9 m, bottom 37.0 m, conductance 500 m2/d per 50 m cell; the stream water carries 9 mg/L nitrate.
Supply well at x = 3025, y = 1025, screened in both layers: 257.14 m3/d from layer 1 and 1542.86 m3/d from layer 2 (1800 m3/d in total, split by transmissivity).
Transport: TVD advection scheme throughout; longitudinal dispersivity 20 m, transverse dispersivity 2 m in both transverse directions, no molecular diffusion; linear sorption with Kd = 0.10 L/kg and dry bulk density 1.70 g/cm3; initial concentration 0. Simulate 20 years with time steps of 1/12 year (1 year = 365.25 d).
The concentration of the water delivered by the well is the flow-weighted mean of the two screened layers.

Report the delivered concentration at 15 years (mg/L) and the time (years, linear interpolation between time steps) at which it first exceeds 10 mg/L.

Write answer.json in the working directory with exactly these keys: {"conc_pumped_15yr_mg_per_L": <number>, "time_exceed_10_mg_per_L_yr": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.

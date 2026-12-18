Sea-level rise at the Lund Sound coast: advance of the salt wedge and well W12

The regional water authority is revising the abstraction permits behind the Lund Sound shore. It needs a cross-sectional model of the confined aquifer that shows where the salt wedge stands today, how far it advances by 2100 as the sea level rises, and when monitoring well W12 turns brackish. Two further numbers will be compared with our pressure loggers.

Site and data
- Vertical section perpendicular to the shore for a strip of coast 1 m wide. x = 0 m is the shoreline and x is positive inland; the model runs from 300 m offshore (x = -300 m) to a canal 1,500 m inland (x = 1,500 m).
- The aquifer is a sand between -6 m and -36 m (elevations relative to today's mean sea level, 0 m). On land it lies under clay; offshore the clay is missing and the top of the aquifer is the seabed at -6 m. Treat the aquifer as confined with a constant saturated thickness; storage can be neglected.
- Horizontal hydraulic conductivity 20 m/d; the vertical conductivity is one tenth of it. Porosity 0.30.
- Dispersivities: longitudinal 10 m, horizontal transverse 1 m, vertical transverse 0.5 m. Molecular diffusion coefficient 1e-9 m2/s.
- The sound is brackish: TDS 18 g/L. Density: fresh water (TDS 0 g/L) 1,000 kg/m3; ocean water with TDS 35 g/L has 1,025 kg/m3; density varies linearly with TDS.
- Seabed (x < 0): the aquifer is covered by 0.25 m of sediment with a vertical hydraulic conductivity of 0.25 m/d. The sound acts on the top of the aquifer through this sediment: use a head-dependent boundary on the top cells of the offshore columns, with the sea level taken as the surface of a column of sound water that stands on the seabed (elevation -6 m). Water that enters through the seabed has the TDS of the sound; water that leaves has the TDS of the cell it leaves.
- Inland end (x = 1,500 m): a canal that cuts through the whole aquifer is kept at +1.30 m all year (fixed head over the full thickness, in the last model column). Water that enters from the canal is fresh (TDS 0 g/L).
- Sea level: until the end of 2024 the mean sea level is 0 m. `inputs/sea_level_seasonal.csv` gives the mean seasonal cycle of the tide gauge as one anomaly per calendar month (columns `month`, `name`, `sea_level_anomaly_cm`); the cycle repeats every year, before and after 2025, and the monthly value holds for the whole month. From 1 January 2025 the mean sea level rises linearly until 1 January 2100; give each month the rise of its middle.
- `inputs/piezometers.csv` lists the two observation points: P1 (head, top of the aquifer) and W12 (salinity and pressure, base of the aquifer).

Simulation
- Spin-up: 60 years (1965 to 2024) with the seasonal cycle and no rise, starting with sound water (18 g/L) in all layers of the offshore columns and fresh water under the land.
- Then 1 January 2025 to 1 January 2100.
- Numerical set-up (report the values of exactly this set-up; do not refine the grid or the time step): 108 columns in one row, namely 90 columns of 10 m from x = -300 m to x = 600 m followed by 18 columns of 50 m from x = 600 m to the canal at x = 1,500 m; 30 layers of 1 m; one time step per month, all months equally long (a year has 365 days); TVD advection scheme; dispersion with the full dispersion tensor (the MODFLOW 6 default XT3D formulation, not XT3D_OFF); TDS in g/L as the transported quantity. Required accuracy: the volumetric budget discrepancy of the flow model must stay below 0.01 % in every time step.

Report
- `toe_2025_m`: position of the wedge toe on 1 January 2025: x (m inland of the shoreline) of the point in the bottom model layer where TDS is 9 g/L (half the TDS of the sound), by linear interpolation between cell centres along the bottom layer (the crossing farthest inland).
- `toe_advance_2100_m`: the toe position on 1 January 2100 minus the toe position on 1 January 2025.
- `year_w12_exceeds`: the time, as a decimal calendar year (1 January 2025 = 2025.0), at which TDS at W12 first exceeds 1.0 g/L (linear interpolation between the ends of consecutive months).
- `head_range_p1_2024_m`: the difference between the highest and the lowest of the twelve monthly heads at P1 in 2024.
- `fw_head_w12_2100_m`: the reading of the pressure logger at W12 on 1 January 2100. The logger sits at the screen elevation and reports pressure as an equivalent freshwater head: elevation of the logger plus pressure divided by the unit weight of fresh water (1,000 kg/m3).

Write `answer.json` in the working directory with exactly these keys: `toe_2025_m` (m inland of the shoreline), `toe_advance_2100_m` (m), `year_w12_exceeds` (decimal calendar year), `head_range_p1_2024_m` (m), `fw_head_w12_2100_m` (m), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.

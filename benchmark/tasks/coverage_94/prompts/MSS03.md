I am a hydrogeologist with the regional water authority and I am preparing the source-protection file for the Alder valley. I need groundwater ages, as advective travel times from the water table, for our supply well and for Mill Brook. Please compute them with a steady-state MODFLOW 6 flow model and forward particle tracking (the PRT model), built as described below.

The valley fill is 2,400 m long (x, from the groundwater divide at x = 0 in the west to Mill Brook in the east) and 1,600 m wide (y, from south to north). The western end, both valley sides and the base are impermeable. Elevations are in metres above datum. From top to bottom:
- sand, from the land surface (use 60 m as the model top) down to 40 m: horizontal hydraulic conductivity 2 m/d, vertical 0.2 m/d, effective porosity 0.30. It is unconfined and holds the water table.
- silt, 40 to 35 m: horizontal hydraulic conductivity 0.05 m/d, vertical 0.005 m/d, effective porosity 0.40.
- gravel, 35 to 15 m: horizontal hydraulic conductivity 40 m/d, vertical 4 m/d, effective porosity 0.25.
Recharge of 250 mm/yr reaches the water table over the whole area. Mill Brook runs along the eastern edge and holds the water table there at 50.0 m. The supply well at (x, y) = (1225, 825) m is screened over the full thickness of the gravel and pumps 40 m3/h around the clock. Conditions are steady.

Grid: cells of 50 m by 50 m (48 columns, 32 rows; row 1 is the northernmost row, column 1 the westernmost column) and one model layer per unit, three layers in all. The brook is a fixed head of 50.0 m in the 32 top-layer cells of column 48. The well is in layer 3, row 16, column 25.

Particles: release one particle at the water table at the centre of every top-layer cell that is not a brook cell (1,504 release points) and follow it through the steady flow field until it reaches the well or the brook. A release point belongs to the well if its particle ends in the well cell, and to the brook if it ends in one of the brook cells. Its travel time runs from the release until the particle enters that cell. Take one year as 365.25 days.

Please report:
- `median_travel_time_well_yr`: the median travel time of the release points that belong to the well;
- `median_travel_time_brook_yr`: the median travel time of the release points that belong to the brook;
- `travel_time_site_a_yr`: the travel time of the release point at site A, the former fuel depot at (425, 1175) m (row 9, column 9).
A median is the ordinary sample median (as numpy.median: with an even number of values, the mean of the two middle ones).

Write `answer.json` in the working directory with exactly these keys: `median_travel_time_well_yr` (years), `median_travel_time_brook_yr` (years), `travel_time_site_a_yr` (years), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.

An irrigation district wants to know how much a new well will reduce the flow of a creek at its downstream gauge. Use a steady-state MODFLOW 6 model. Coordinates: x east, y north, origin at the south-west corner of a 3,000 m (x) by 4,000 m (y) model area; the model time unit is days.

Aquifer: one layer of unconfined alluvium, K = 20 m/d, base 0 m, land surface 30 m, on a uniform grid of 80 rows x 60 columns of 50 m cells. The north, south and west edges are no-flow. A reservoir covers the six easternmost columns (x > 2,700 m); represent it with general-head boundaries in those cells at the reservoir level of 18.0 m. The reservoir bed is a 0.5 m thick silt with vertical K = 0.05 m/d, through which the reservoir leaks vertically over the whole area of each cell. Recharge of 250 mm/yr (365-day year) falls on all the other cells.

Creek: it runs in a straight line from (230, 4000) on the north edge to (2150, 0) on the south edge, where the gauge is. Represent it with the SFR package, one reach for every cell the channel passes through, ordered from upstream to downstream, with each reach length equal to the length of channel inside that cell. The channel is rectangular, 6 m wide, with Manning's n = 0.035. The streambed top falls linearly along the channel from 23.0 m at the north edge to 19.0 m at the south edge (use the value at the midpoint of each reach's channel segment), and every reach uses the overall channel gradient. The streambed sediment is 1.0 m thick with vertical K = 0.05 m/d. The inflow at the upstream end is 0.8 m3/s.

Well: at (2275, 1825), pumping 35 L/s.

Report: (a) the creek flow at the gauge with the well pumping (m3/s); (b) the net groundwater discharge to the creek along the whole modelled length with the well pumping (L/s, positive when the creek gains); (c) the streamflow depletion at the gauge caused by the well, i.e. the gauge flow without the well minus the gauge flow with the well (L/s).

Write answer.json with exactly these keys: "q_gauge_with_pumping_m3_per_s", "stream_gain_with_pumping_L_per_s", "streamflow_depletion_L_per_s", plus "verified": true|false and "issues": [...] (a list of strings). Use the units given in the key names.

Please calibrate a groundwater model of a small valley aquifer to field data.

Model (MODFLOW 6, steady state, standard non-Newton formulation): 3 layers on a grid of 40 rows x 30 columns of 50 m cells; x east from 0 to 1,500 m (the river is on the west edge), y north from 0 to 2,000 m. Layer 1, 40 to 18 m: upper sand under water-table conditions. Layer 2, 18 to 15 m: silt, horizontal K 0.05 m/d, vertical K 0.005 m/d. Layer 3, 15 to 0 m: lower sand. Both sands have the same horizontal K (unknown) and a vertical K of one tenth of it. The river is represented in the layer-1 cells of column 1: its stage varies linearly from 22.0 m at the north edge (y = 2,000 m) to 20.0 m at the south edge (y = 0), evaluated at each cell centre; the riverbed bottom is 1.5 m below the stage; the riverbed conductance is 40 m2/d per metre of river length. All other edges are no-flow. A uniform recharge R (unknown) falls on the whole model top. A municipal well screened in the lower sand at (925, 1125) pumps 9 L/s.

Field data: (i) heads in three piezometers screened in the lower sand: OB1 at (325, 1625): 23.12 m; OB2 at (775, 575): 23.53 m; OB3 at (1275, 1325): 23.71 m. (ii) A seepage run measured a net groundwater discharge to the river of 10.6 L/s between a gauge at y = 1,600 m and a gauge at y = 400 m (the river cells whose centres lie between the two gauges).

Find the K and R that reproduce these data (a near-exact match is possible).

Report the horizontal K of the sands (m/d) and the recharge R (mm/yr, 365-day year).

Write answer.json with exactly these keys: "K_sand_m_per_d", "recharge_mm_per_yr", plus "verified": true|false and "issues": [...] (a list of strings). Use the units given in the key names.

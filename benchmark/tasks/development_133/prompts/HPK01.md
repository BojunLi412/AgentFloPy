Our county is permitting a new municipal well near Heron Lake and needs a steady-state MODFLOW 6 model of the creek-lake-aquifer system with the well running. Please build it with SFR for the creek, LAK for the lake and MAW for the well.

Grid and aquifer: a 4,000 m (east-west) by 3,000 m (north-south) area with uniform 100 m cells (30 rows, 40 columns; row 1 north, column 1 west) and two layers. Layer 1 spans the flat land surface at 32.0 m down to 22.0 m (silty sand, K = 8 m/d); layer 2 spans 22.0 m to -18.0 m (sand and gravel, K = 20 m/d). K is isotropic; treat both layers as convertible (water-table) cells. The west edge (column 1, both layers) is a specified head of 29.0 m and the east edge (column 40, both layers) a specified head of 23.5 m; north and south edges are no-flow. Areal recharge on land is 300 mm/yr (365.25 d/yr).

Heron Lake: the lake occupies layer 1 in rows 11-19 and columns 12-20 (a 9 x 9 block, 81 cells), with a flat bottom at 22.0 m. It is connected to the aquifer through its bottom (layer 2 cells beneath) and its sides (layer 1 cells sharing an edge with a lake cell; the shoreline lies on the cell edges). The lake bottom and sides are covered by 0.5 m of lake sediment with K = 0.05 m/d. Precipitation on the lake is 34 in/yr and lake evaporation 45 in/yr. The lake drains over a sharp-crested outlet weir (crest 27.2 m, crest length 4.0 m; Q = (2/3)·0.61·b·sqrt(2g)·H^1.5) into the downstream reach of Heron Creek.

Heron Creek: the upper creek runs along row 15 from column 1 to column 11 and discharges into the lake at its west shore; the lower creek starts at the weir and runs along row 15 from column 21 to column 40, leaving the model at the east edge. Each creek cell is one reach of 100 m length. Upper creek: width 8 m, streambed top elevation varying linearly from 29.0 m (column 1) to 27.5 m (column 11). Lower creek: width 10 m, streambed top varying linearly from 26.5 m (column 21) to 24.0 m (column 40). For both, the channel slope equals the streambed gradient, Manning's n = 0.035 (SI), the streambed is 1.0 m thick with K = 0.5 m/d, and the channel is rectangular. The upper creek receives a steady 5.0 cfs from upstream at column 1. All water leaving the upper creek enters the lake, and all weir discharge enters the first reach of the lower creek.

Well: the new well is at row 22, column 28, has a 20-inch diameter borehole/screen and is screened through the full thickness of layer 2 only (22.0 m to -18.0 m). It pumps 1,200 gpm. Use the Thiem well-to-aquifer conductance without skin.

Report the steady lake stage, the creek flow leaving the model at the east edge (the outflow of the last lower-creek reach), and the pumping water level inside the well.

Write answer.json with keys: lake_stage_m (m), gauge_flow_cfs (cfs) and wellbore_head_m (m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `lake_stage_m`
- `gauge_flow_cfs`
- `wellbore_head_m`

Compute every value from MODFLOW 6 output written by your own model run.

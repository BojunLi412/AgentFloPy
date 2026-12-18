I'm assessing how much groundwater feeds Loon Kettle, a flow-through kettle lake in glacial outwash, and would like a steady-state MODFLOW 6 model using the Lake (LAK) package.

Grid: a 3,000 m (east-west) by 2,000 m (north-south) rectangle discretized with uniform 50 m cells (40 rows, 60 columns; row 1 is the north edge, column 1 the west edge) and two layers. Layer 1 runs from the flat land surface at 120.0 m down to 100.0 m and is fine-to-medium sand with horizontal K = 6 m/d; layer 2 runs from 100.0 m to 60.0 m and is coarse outwash with horizontal K = 12 m/d. In both units the vertical hydraulic conductivity is one tenth of the horizontal value. Treat both layers as convertible (water-table) cells.

Boundaries: the whole west edge (column 1, both layers) is held at a head of 116.0 m by an upgradient moraine aquifer, and the whole east edge (column 60, both layers) at 108.0 m by a river. North and south edges are no-flow. Areal recharge on the land surface is 9 in/yr (use 365.25 d/yr); there is no recharge on the lake itself.

Lake: the lake basin is excavated through layer 1, with a flat lake bottom at 100.0 m. In plan it covers rows 15-26 and columns 22-33 (a 12 x 12 block of cells), except that at each of the four corners of that block the corner cell and its two edge neighbours in the block are dry land (e.g. at the north-west corner, cells (row 15, col 22), (15, 23) and (16, 22) are not lake), giving 132 lake cells. The shoreline follows the edges of the lake cells. The lake bottom and sides are lined with 2.0 m of organic lake sediment with a hydraulic conductivity of 0.25 ft/d. Precipitation on the lake is 33 in/yr and lake evaporation is 760 mm/yr. The lake has no surface inlet or outlet. Connect the lake to the aquifer through its bottom (to the layer 2 cells beneath the lake) and through its sides (to the layer 1 cells that share an edge with a lake cell); do not use diagonal connections.

Please report the steady lake stage and the total groundwater seepage into the lake, i.e. the sum over all lake-aquifer connections where water flows from the aquifer into the lake (do not net out the connections where the lake loses water).

Write answer.json with keys: lake_stage_m (m) and gw_inflow_to_lake_m3_per_d (m3/d, positive).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `lake_stage_m`
- `gw_inflow_to_lake_m3_per_d`

Compute every value from MODFLOW 6 output written by your own model run.

Our regional model needs a locally refined wellfield model nested inside it, coupled in one MODFLOW 6 simulation with a GWF-GWF exchange (plain exchange: no ghost-node correction, no XT3D). Steady state, one confined layer (top 30 m, bottom -20 m; treat as confined). Coordinates: x east, y north, origin at the south-west corner. Regional (parent) grid: 30 rows x 40 columns of 100 m covering x 0-4000 m, y 0-3000 m (row 1 is the northern row). K = 4 m/d except in a buried channel where cells whose centres lie between x = 1900 and 2300 m have K = 25 m/d. The west edge (column 1) is a river held at 20.0 m; the east edge (column 40) is a lake boundary with stage 24.0 m and a conductance of 150 m2/d per boundary cell. Recharge is 220 mm/yr everywhere. The local (child) model covers x 1500-2500 m, y 1000-2000 m with 20 m cells (50 x 50, same layer and the same K rule), and contains two pumping wells: W1 at (1830, 1430) pumping 25 L/s and W2 at (2110, 1690) pumping 15 L/s. Report head_MW1_m: the head in the child cell containing monitoring well MW1 at (1790, 1470), in m; and lake_seepage_m3_per_d: the net flow between the lake and the aquifer (positive = from lake into aquifer), in m3/d.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `head_MW1_m`
- `lake_seepage_m3_per_d`

Compute every value from MODFLOW 6 output written by your own model run.

Our client's groundwater model must be delivered as a MODFLOW 6 DISU model with a locally refined area over a solvent plume, and we need the steady heads for a 10 L/s recovery well. Build it as follows. Coarse grid: 25 x 25 square cells of 80 m covering 0 <= x <= 2000 m, 0 <= y <= 2000 m (row 1 is the northernmost row, column 1 the westernmost). Refined area: the 5 x 5 block of coarse cells in rows 11-15 and columns 9-13 (i.e. 640 <= x <= 1040 m, 800 <= y <= 1200 m) is replaced by 3 x 3 sub-cells each (15 x 15 cells of 26.667 m); no other refinement. Two layers, refined identically: layer 1 silty sand, top 30 m, bottom 10 m, Kh = 2 m/d, Kv = 0.1 m/d; layer 2 sand, top 10 m, bottom -20 m, Kh = 25 m/d, Kv = 2.5 m/d; both treated as confined (constant transmissivity). Fixed heads: 52.0 m in both layers of the westernmost coarse column and 47.0 m in both layers of the easternmost coarse column; north and south edges no-flow. Recharge 120 mm/yr (365 d/yr) into layer 1. The recovery well is in layer 2 in the sub-cell centred at (653.33, 1186.67) m (the north-west corner sub-cell of the refined block) and pumps 10 L/s. Include a ghost-node correction (GNC package) for every coarse-fine horizontal connection where the fine-cell centre is offset from the coarse-cell centre along the shared face, using linear interpolation between the coarse cell and its coarse neighbour on the side of the offset (one contributing cell per ghost node). Report the steady head in the well's cell (layer 2), in metres (key h_well_cell_m), and the steady head in layer 1 of the sub-cell centred at (840.00, 1186.67) m (key h_obs_layer1_m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `h_well_cell_m`
- `h_obs_layer1_m`

Compute every value from MODFLOW 6 output written by your own model run.

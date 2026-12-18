Two consultants built separate MODFLOW 6 models on either side of a terrace scarp; please run them together as one simulation joined by a GWF-GWF exchange (steady state, confined, no recharge). Model 'terrace' (west): one layer, top 50 m, bottom 20 m, K = 15 m/d, one row 200 m wide and 12 columns 100 m long; its westernmost column is a constant head of 48.0 m. Model 'flood' (east): one layer, top 50 m, bottom 25 m, K = 4 m/d, two rows each 100 m wide (together the same 200 m strip) and 6 columns 50 m long; its easternmost column is a constant head of 41.0 m in both rows. The east face of the terrace model's last column is the west face of the flood model's first column. Report seam_flow_m3_per_d (steady flow from terrace to flood across the seam, m3/d) and head_terrace_last_cell_m (head in the terrace model's easternmost cell, m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `seam_flow_m3_per_d`
- `head_terrace_last_cell_m`

Compute every value from MODFLOW 6 output written by your own model run.

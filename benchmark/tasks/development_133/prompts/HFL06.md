Our valley model is a rotated structured grid and all site data come in UTM metres. Build it in MODFLOW 6 as follows. Grid: one confined layer (top 30 m, bottom 0 m), 60 rows x 120 columns of 25 m x 25 m cells. The grid origin, i.e. the outer corner of the cell in row 60, column 1 (the model's lower-left corner when the grid is drawn unrotated), is at UTM E 612000.0, N 4255000.0. The columns run down-valley along azimuth 055 (N55E, measured clockwise from north), so column 1 is the upstream end and column 120 the downstream end; rows are numbered across the valley so that going from row 60 to row 1 means moving toward azimuth 325. Hydraulic conductivity is 40 m/d along the valley axis and 8 m/d across it (horizontal; the valley axis is the column direction). Fixed heads: 62.0 m in all cells of column 1 and 50.0 m in all cells of column 120; the valley sides (first and last rows) are no-flow. Recharge 100 mm/yr (365 d/yr). Two wells pump: W1 at E 612666.5, N 4256336.5, 15 L/s; W2 at E 613541.0, N 4256613.1, 10 L/s (each in the cell containing it). A buried fault crosses the valley along the straight trace from E 613474.5, N 4256032.4 to E 612843.5, N 4256933.5; the trace lies on cell faces of the grid, and the fault exists only between those two end points. Its clay gouge is 40 cm wide with K = 0.02 m/d; represent it with HFB on the faces along the trace. Report: the head in the cell containing monitoring well MW-3 at E 613018.6, N 4257010.3, in metres (key h_obs_m); and the total groundwater flow through the fault barrier faces, in m^3/d, positive in the down-valley direction (key q_fault_m3_per_d).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `h_obs_m`
- `q_fault_m3_per_d`

Compute every value from MODFLOW 6 output written by your own model run.

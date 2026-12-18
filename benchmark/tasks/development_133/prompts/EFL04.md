A confined gravel aquifer, 30 m thick (top 30 m, bottom 0 m), K = 12 m/d, is crossed by a vertical, clay-smeared fault zone that runs exactly perpendicular to the regional flow. Build a steady-state MODFLOW 6 model of a 500 m wide strip of the aquifer parallel to the flow: 50 columns of 40 m along the flow direction (x from 0 to 2000 m) and one row 500 m wide (more rows are fine but not needed). The heads are fixed at 40.0 m in the first column (centre x = 20 m) and 35.0 m in the last column (centre x = 1980 m); the strip sides are no-flow. The fault lies on the face at x = 1200 m between column 30 (centre 1180 m) and column 31 (centre 1220 m); the fault gouge is 60 cm wide with hydraulic conductivity 0.004 m/d, and should be represented as a horizontal flow barrier rather than as a separate column. Report the total steady flow through the strip, in m^3/d (key Q_m3_per_d), and the heads at the centres of column 30 (key h_x1180_m) and column 31 (key h_x1220_m), in metres.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `Q_m3_per_d`
- `h_x1180_m`
- `h_x1220_m`

Compute every value from MODFLOW 6 output written by your own model run.

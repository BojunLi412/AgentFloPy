A small creek runs along the western edge of a narrow alluvial terrace and we want a quick MODFLOW 6 check of how much baseflow the terrace adds to it. The terrace aquifer is a strip 1,500 m wide (west-east) and 3,000 m long (north-south); its west edge is the creek, its east edge is a bedrock contact (no flow), and the north and south ends are also no-flow. The aquifer is unconfined with a flat impermeable base at 0 m elevation, land surface at 40 m, and a horizontal hydraulic conductivity of 25 ft/d. Areal recharge over the whole strip averages 10 inches per year (use 365.25 days per year). Use a single-layer steady-state GWF model in metres and days with 50 m x 50 m cells (30 columns x 60 rows, row 1 at the north end). Simulate the creek with SFR: one reach in every cell of column 1, 60 reaches numbered from north (row 1) to south (row 60), each 50 m long, rectangular, 6 m wide, Manning n = 0.04 (SI), streambed slope 0.0005, streambed thickness 0.5 m and streambed hydraulic conductivity 1.5 m/d. The streambed top is 20.00 m at the centre of reach 1 and falls with the slope (0.025 m per reach). The creek enters the north end with a steady flow of 5.0 cfs. Converge the solution tightly (head change below 1e-6 m and a negligible budget discrepancy). Report the creek discharge leaving the south end of reach 60 in m3/s (outlet_flow_m3_per_s) and the simulated groundwater head in m in the eastern-most cell of row 30 (column 30, centred 1,475 m from the north end) (head_east_mid_m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `outlet_flow_m3_per_s`
- `head_east_mid_m`

Compute every value from MODFLOW 6 output written by your own model run.

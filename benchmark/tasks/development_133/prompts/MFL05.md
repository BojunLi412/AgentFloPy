A quarry operator will pump 1500 m^3/d from a well in a fractured, confined limestone and wants steady-state drawdowns at two monitoring boreholes. The limestone is 40 m thick (top 0 m, bottom -40 m), horizontal and homogeneous, but its horizontal hydraulic conductivity is controlled by a vertical fracture set striking N20E (azimuth 020 degrees, measured clockwise from north): K along strike is 8.0 m/d and the horizontal anisotropy ratio (K across strike / K along strike) is 0.2. Model a 4000 m x 4000 m square centred on the well (x east, y north, well at the origin), with the head fixed at 100.0 m on all four sides of the square; single layer. Use a grid fine enough near the well (e.g. 5 m cells near the well growing to <= 50 m) that the drawdowns are converged to better than 1%. Report the steady drawdowns at borehole A, located at (x, y) = (103, 282) m relative to the well (key dd_A_m), and borehole B at (282, -103) m (key dd_B_m), in metres, interpolated to those points.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `dd_A_m`
- `dd_B_m`

Compute every value from MODFLOW 6 output written by your own model run.

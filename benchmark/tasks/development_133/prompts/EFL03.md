I'm checking how foliation in a weathered schist aquifer deflects groundwater flow away from the head gradient. Consider a square block of the aquifer, 0 <= x <= 400 m (x pointing east) and 0 <= y <= 400 m (y pointing north), confined, 10 m thick (top 10 m, bottom 0 m). Horizontal hydraulic conductivity is anisotropic: the major principal value is 20 m/d along the direction rotated 30 degrees counter-clockwise from the +x (east) axis, and the minor principal value is 2 m/d perpendicular to it within the horizontal plane. Vertical flow is negligible (single layer). The head on all four sides of the block is held at h = 50.0 - 0.002*x (m), i.e. a uniform eastward head gradient of 0.002. Build a steady-state MODFLOW 6 model of the block (any reasonable uniform grid, e.g. 10 m cells, with fixed-head cells along the block edges) and report the Darcy specific discharge vector at the centre of the block (x = 200 m, y = 200 m): its east component in m/d (key qx_m_per_d) and its north component in m/d (key qy_m_per_d), positive east and north.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `qx_m_per_d`
- `qy_m_per_d`

Compute every value from MODFLOW 6 output written by your own model run.

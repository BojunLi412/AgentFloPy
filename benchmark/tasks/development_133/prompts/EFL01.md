We have a long, straight strip of irrigated farmland between two parallel lined canals that cut fully through a sandy aquifer. Canal A (west) holds a stage of 25.0 m and canal B (east), 1500 m away measured perpendicular to the canals, holds 18.0 m (both relative to the same datum). The aquifer is an unconfined fine sand with hydraulic conductivity 5.0e-5 m/s resting on a horizontal clay floor at elevation 0.0 m; ground surface is at 40.0 m. Deep percolation from irrigation recharges the water table uniformly at 300 mm/yr (use 365 days per year). The canals are long compared with their spacing, so treat flow as one-dimensional across the strip and steady. Please build a steady-state MODFLOW 6 model of a 1 m wide slice across the strip (cells no wider than 5 m in the cross-canal direction, canals represented as fixed heads at x = 0 and x = 1500 m) and report: the distance of the groundwater divide (the water-table maximum) from canal A, in metres (key x_divide_m); the groundwater discharge into canal B per metre of canal length, in m^2/d (key q_canalB_m2_per_d); and the water-table elevation midway between the canals (x = 750 m), in metres (key h_x750_m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `x_divide_m`
- `q_canalB_m2_per_d`
- `h_x750_m`

Compute every value from MODFLOW 6 output written by your own model run.

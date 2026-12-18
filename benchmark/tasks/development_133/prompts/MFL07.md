We want to use tidal fluctuations in two coastal piezometers to check our aquifer parameters, and first need a forward MODFLOW 6 model of the tidal signal. The aquifer is a confined sand 15 m thick (top -5 m, bottom -20 m) under a continuous clay cap; it crops out on the sea floor right at the shoreline, so its head at the shoreline equals sea level, and it extends 3000 m inland to a no-flow boundary. Treat flow as one-dimensional, perpendicular to the coast. Hydraulic conductivity is 9.26e-4 m/s in a coarse beach-gravel zone from the shoreline to 100 m inland and 20 m/d beyond 100 m; the storativity (storage coefficient) is 3.0e-4 throughout. Sea level follows a pure semidiurnal tide h(t) = 1.2 cos(2 pi t / 12.42 h) m about mean sea level 0 m. Run long enough for the start-up transient to vanish, and choose cell size and time step so the computed tidal range and phase at the piezometers are accurate to about 1% and 2 minutes. For the piezometer 400 m inland, report the tidal range of the head (maximum minus minimum over a tidal cycle, after start-up effects have died out), in metres (key range_w400_m), and the time lag of high water at the piezometer behind high water at the sea, in minutes (key lag_w400_min).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `range_w400_m`
- `lag_w400_min`

Compute every value from MODFLOW 6 output written by your own model run.

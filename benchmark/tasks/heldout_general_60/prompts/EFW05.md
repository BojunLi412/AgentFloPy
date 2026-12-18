Irrigation return flow infiltrates beneath a large, flat field at a steady 2.5 mm/d, starting on day 0 and continuing for 1,095 days (3 years). The water table lies 20 m below the land surface (land surface at 100 m, water table at 80 m); it is controlled by a nearby river and does not rise noticeably, so treat it as fixed at 80 m. The unsaturated sand has a saturated vertical hydraulic conductivity of 1.2 cm/h, residual water content 0.06, saturated water content 0.38 and a uniform initial water content of 0.12; use the Brooks-Corey relation K(theta) = Ks * Se^7 (exponent 7).

Simulate the unsaturated flow with the MODFLOW 6 UZF package (kinematic wave) in a single-column model: one 1 m x 1 m cell with top 100 m and bottom 60 m, one UZF cell, daily time steps. Hold the water table at 80 m with a general-head boundary of conductance 1e6 m2/d in the same cell.

Report the time (days after infiltration starts) at which the recharge rate reaching the water table first reaches 50 % of the infiltration rate, and the cumulative recharge that reaches the water table during the 1,095 days (mm).

Write answer.json with exactly these keys: "t_recharge_arrival_d", "cum_recharge_3yr_mm", plus "verified": true|false and "issues": [...] (a list of strings). Use the units given in the key names.

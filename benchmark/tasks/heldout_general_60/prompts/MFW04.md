A managed-aquifer-recharge basin will be operated for 40 days and then left dry. Estimate the groundwater mound with MODFLOW 6.

Aquifer: unconfined sand, land surface 50 m, base 0 m, K = 15 m/d (isotropic), specific yield 0.25, specific storage 1e-5 1/m; the initial water table is flat at 38.0 m. Model: one layer on a uniform grid of 101 x 101 cells of 20 m (2,020 m square), with the outermost ring of cells held at 38.0 m. The basin is the 100 m x 100 m square formed by the 5 x 5 cells at the centre of the grid. While it operates, the basin receives 6,000 m3/d of water spread uniformly over its floor; there is no other recharge.

Simulate flow through the 12 m thick unsaturated zone beneath the basin with the UZF package, one UZF cell per basin cell (land surface = model top): vertical saturated K 1.0 m/d, residual water content 0.05, saturated water content 0.30, initial water content 0.08, Brooks-Corey exponent 4.0, surface depression depth 0.5 m. Run 40 days of basin operation followed by 80 days with the basin dry, with 1-day time steps.

Report the rise of the water table beneath the basin centre (the centre cell) at the end of day 40 (m), and the rise at an observation well 160 m east of the basin centre (the centre of the cell 8 cells east of the centre cell) at the end of day 120 (m).

Write answer.json with exactly these keys: "rise_centre_40d_m", "rise_obs160_120d_m", plus "verified": true|false and "issues": [...] (a list of strings). Use the units given in the key names.

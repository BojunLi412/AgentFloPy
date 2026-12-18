An unlined irrigation canal crosses an alluvial aquifer. We need the canal's seepage loss and water depth from a coupled MODFLOW 6 channel-flow (CHF) / groundwater-flow (GWF) model with a CHF6-GWF6 exchange in one simulation. The 6.8.1 release refuses CHF, so use the nightly build /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0); flopy 3.11 has no CHF classes, so write the CHF and exchange input files yourself. Use days as the model time unit (the aquifer data are in m/d). Steady state.

Aquifer (GWF, prescribed grid): x = 0-3000 m, y = 0-2000 m (x east, y north), 100 m x 100 m cells, one unconfined layer, top 100.0 m, bottom 60.0 m, K = 15 m/d. The regional water table is held by constant heads in all edge cells: h = 98.7 - 0.0005 x (x = cell-centre coordinate in m). No recharge.
Canal (CHF): along y = 1050 m from x = 0 to x = 3000 m, 60 reaches of 50 m (DISV1D), each over the aquifer cell beneath it. Trapezoidal section: bottom width 4.0 m, side slopes 1.5 horizontal : 1 vertical, bank height 2.0 m; Manning n = 0.022 s m^-1/3; invert 99.0 m at x = 0, falling at 0.0005 m/m (reach bottoms at reach midpoints). An inflow of 1.2 m3/s enters the first reach; downstream the canal continues with the same section and slope (zero-depth-gradient outlet on the last reach).
Canal bed: K = 15 cm/d, thickness 0.5 m. Seepage from a reach = (K_bed / thickness) x wetted perimeter x reach length x (canal stage - aquifer head).

Report the total seepage loss from the canal (m3/d) and the water depth (m) in the reach centred at x = 1525 m.

Write answer.json in the working directory with exactly these keys: {"seepage_loss_m3_per_d": <number>, "depth_x1525_m": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.

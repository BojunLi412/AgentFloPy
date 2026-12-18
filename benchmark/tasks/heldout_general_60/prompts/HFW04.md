We need the streamflow depletion that an irrigation well will cause during the dry season. Use MODFLOW 6 (time unit: days) on a 2-layer grid of 60 x 60 cells of 50 m (x east 0 to 3,000 m, y north 0 to 3,000 m, row 1 in the north). Layer 1, 30 m (land surface) to 12 m: sand under water-table conditions, horizontal K 8 m/d, vertical K 0.8 m/d, specific yield 0.15, specific storage 1e-5 1/m. Layer 2, 12 to 0 m: confined gravel, horizontal K 60 m/d, vertical K 6 m/d, specific storage 2e-6 1/m. All model edges are no-flow.

A creek flows north to south through the layer-1 cells of column 21 (x = 1,025 m): 60 SFR reaches of 50 m, rectangular channel 10 m wide, Manning's n 0.03, gradient 0.0015, streambed top 25.0 m in reach 1 and 0.075 m lower in each following reach, streambed 0.5 m thick with K 0.5 m/d; 0.5 m3/s enters reach 1.

The season starts from equilibrium with the winter recharge of 350 mm/yr (365-day year) on every cell; during the 150-day dry season there is no recharge. At the start of the dry season an irrigation well screened only in the gravel, at the centre of the cell in row 31, column 27 (x = 1,325 m, y = 1,475 m; radius 0.2 m), starts pumping 25 L/s continuously. A stream gauge sits at the bridge at y = 1,000 m, at the downstream end of reach 40.

Depletion is the reduction of the gauge flow caused by the well, relative to the flow the gauge would have had without the well over the same dry season. Use time steps fine enough that the threshold time below is converged within 2 %.

Report: (a) the time after pumping starts at which the depletion at the gauge first reaches 40 % of the pumping rate (days); (b) the depletion at the gauge at the end of the 150-day season (L/s); (c) the gauge flow at the end of the season with the well pumping (m3/s).

Write answer.json with exactly these keys: "t_depletion_40pct_d", "depletion_150d_L_per_s", "q_gauge_150d_m3_per_s", plus "verified": true|false and "issues": [...] (a list of strings). Use the units given in the key names.

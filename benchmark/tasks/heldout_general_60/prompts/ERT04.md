A leaking underground storage tank releases dissolved MTBE into a confined sand aquifer at a constant 0.8 kg per year; the leak adds a negligible volume of water. The aquifer is 12 m thick (top 12 m, bottom 0 m), K = 25 m/d, effective porosity 0.25.

Model a 602.5 m (x, direction of flow) by 302.5 m area with one layer of 2.5-m square cells: 121 rows by 241 columns. Groundwater flow is steady and uniform in the +x direction: fixed heads of 101.2 m in every cell of column 1 (west edge) and 100.0 m in every cell of column 241 (east edge); the north and south edges are no-flow, and the water entering from the west contains no MTBE. Dispersivities: longitudinal 10 m, horizontal transverse 1 m; ignore diffusion. MTBE degrades with a first-order half-life of 2 years. The leak is in row 61, column 41 (1-based; row 61 is the middle row).

Simulate 20 years (365.25-day years) of continuous release with 10-day time steps and the TVD advection scheme; after 20 years the plume is at steady state. Report the MTBE concentration in ug/L in row 61, column 101 (150 m downgradient on the plume axis) and in row 55, column 101 (150 m downgradient, 15 m off the axis).

Write answer.json in the working directory with exactly these keys (units are in the key names): "conc_centerline_150m_ug_per_L", "conc_offaxis_150m_15m_ug_per_L", plus "verified": true|false and "issues": [list of strings].

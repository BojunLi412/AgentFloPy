A coastal town wants to know how long its new supply well can run before the pumped water exceeds the drinking-water limit of 250 mg/L chloride. Please answer with a 3-D MODFLOW 6 model (GWF with the buoyancy package, GWT for chloride, MAW + MWT for the well).

Aquifer: a 30-m-thick confined sand aquifer (top -20 m, bottom -50 m relative to sea level) beneath an impermeable clay cap that also extends offshore. Model area x = 0-1600 m, y = 0-1250 m; x = 0 is the inland boundary, the coast runs parallel to y, and at x = 1600 m the aquifer crops out on the sea floor. The y = 0 and y = 1250 m edges are no-flow. At the outcrop the aquifer is connected to the sea through a 5-m-wide band of silty sediment (K = 0.5 m/d): use general-head boundaries on every layer of the last column with conductance K x (cell face area) / 5 m and a stage of 0 m (sea level); the boundary water is seawater. Fresh groundwater (no chloride) enters across the inland face at 0.30 m³/d per metre of coast, spread uniformly over the aquifer thickness. Kh = 25 m/d, Kv = 2.5 m/d, specific storage 1e-5 1/m, porosity 0.30, dispersivities 5 m (longitudinal), 0.5 m (transverse horizontal) and 0.01 m (transverse vertical), diffusion 1e-9 m²/s.

Water: seawater has 35 g/L TDS, 19.4 g/L chloride and a density of 1025 kg/m³; freshwater 1000 kg/m³; density varies linearly with salinity. Before the well was installed the aquifer had been in equilibrium with the sea for centuries.

Well: at (x, y) = (925, 625) m, radius 0.15 m, screened from -20 m to -32 m, well-aquifer conductance from the Thiem equation; it pumps 450 m³/d for 30 years. The pumped water is the mixture of everything entering the screen.

Grid and time: 50-m square cells (32 columns x 25 rows) and ten 3-m layers; TVD advection; time steps of at most 90 days for any simulation before pumping and at most 10 days during pumping; metres and days.

Report (a) the time after pumping starts at which the chloride concentration of the pumped water first reaches 250 mg/L, in years (365.25 d), and (b) the chloride concentration of the pumped water 20 years after pumping starts, in mg/L.

Write answer.json with exactly these keys: "time_to_250mgL_Cl_yr", "pumped_Cl_20yr_mg_per_L", plus "verified": true|false and "issues": [...] (a list of strings; not graded).

I need the seawater wedge in a confined coastal aquifer, simulated with MODFLOW 6 (GWF + GWT with the buoyancy package) as a vertical cross-section.

The aquifer is 30 m thick (top -20 m, bottom -50 m relative to sea level) and lies under an impermeable clay cap that continues offshore. Take x along the section: x = 0 is the inland model boundary and x = 1500 m is the point where the aquifer crops out on the sea floor. At the outcrop the aquifer is connected to the sea through a 5-m-wide band of silty sediment with K = 0.5 m/d: represent it by general-head boundaries on every layer of the last column, conductance K x (cell face area) / 5 m, stage = sea level 0 m, and the boundary water is seawater. Fresh groundwater (0 TDS) enters across the inland face at 0.30 m³/d per metre of coastline, distributed uniformly over the aquifer thickness.

Properties: horizontal K = 30 m/d in the upper 15 m and 15 m/d in the lower 15 m, vertical K one tenth of horizontal; specific storage 1e-5 1/m; porosity 0.30; longitudinal dispersivity 2.0 m; transverse dispersivities 0.2 m horizontal and 0.005 m vertical; molecular diffusion 1e-9 m²/s. Seawater: TDS 35 g/L, density 1025 kg/m³; freshwater 1000 kg/m³; density varies linearly with TDS.

Grid: 10-m columns (150) and 1-m layers (30), section 1 m wide; TVD advection; 30-day time steps. Start with fresh water everywhere and simulate 200 years.

Report at 200 years: (a) the toe position, i.e. the distance from the outcrop (x = 1500 m) inland to where the 17.5 g/L (50 %) isochlor meets the base of the aquifer, evaluated along the bottom layer's cell centres with linear interpolation; (b) the TDS at the monitoring point x = 1300 m, z = -44 m (bilinear interpolation of cell-centre values).

Write answer.json with exactly these keys: "toe_distance_from_outcrop_m", "tds_obs_g_per_L", plus "verified": true|false and "issues": [...] (a list of strings; not graded).

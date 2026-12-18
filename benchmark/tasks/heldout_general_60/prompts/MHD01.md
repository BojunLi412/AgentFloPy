Please forecast the first 20 years of a low-enthalpy geothermal doublet with MODFLOW 6 (GWF + GWE, with temperature-dependent viscosity).

Geometry: a 40-m-thick confined sandstone aquifer is enclosed above and below by 60 m of clay. Groundwater flow in the clay is negligible (use K = 1e-5 m/d), but heat conducts through it. The model area is x = 0-4000 m, y = 0-3000 m. Everything starts at the native temperature of 60 °C and a head of 100 m. Along the outer edge of the domain the aquifer head is held at 100 m; any water entering there is at 60 °C.

Wells (both screened across the full aquifer): production well P at (x, y) = (1610, 1510) m pumps 50 L/s; injection well I at (2410, 1510) m re-injects the same 50 L/s at 25 °C. Observation point O at (2510, 1510) m.

Aquifer hydraulics: K = 6 m/d, except K = 18 m/d in a sand channel where |(y - 1500) - 0.35 (x - 2000)| < 100 m and K = 1.5 m/d inside a silty lens (x - 2000)² + (y - 1800)² < 250²; assign zones by cell centre; isotropic; specific storage 1e-6 1/m. These K values come from pumping tests in the native 60 °C formation water. Water viscosity follows Voss (1984): mu = 2.394e-5 x 10^(248.37/(T + 133.15)) Pa s; include its effect on flow.

Thermal data: aquifer porosity 0.22, grain density 2650 kg/m³, solids specific heat 800 J/kg/K, thermal conductivity of the water-saturated sandstone (bulk) 2.6 W/m/K, dispersivities 5 m (longitudinal) and 0.5 m (transverse). Clay porosity 0.40, grain density 2700 kg/m³, solids specific heat 900 J/kg/K, bulk saturated thermal conductivity 1.5 W/m/K. Water: 0.6 W/m/K, 1000 kg/m³, 4184 J/kg/K.

Grid and time: the aquifer is one 40-m model layer; the clay above and below is 5 layers each, 2, 4, 8, 16 and 30 m thick from the aquifer outward. Horizontal cells are 20 m x 20 m within x = 1200-2800 m, y = 1100-1900 m (so the wells and O are cell centres) and grow by a factor of at most 1.2 to at most 200 m outside. One 20-year stress period with monthly time steps; TVD advection; units metres and days.

Report after 20 years: the temperature of the water produced at P, and the head rise at O relative to the initial 100 m.

Write answer.json with exactly these keys: "production_temp_20yr_C", "head_rise_obs_20yr_m", plus "verified": true|false and "issues": [...] (a list of strings; not graded).

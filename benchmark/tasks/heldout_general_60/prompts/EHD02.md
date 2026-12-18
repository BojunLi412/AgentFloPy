We are planning a warm-water injection test in a sand aquifer and want a quick 1-D forecast of the thermal front. Model a 150-m-long horizontal strip of confined sand (cross-section 1 m wide × 1 m thick) that is initially at 10 °C. Water enters across the upstream face at a constant Darcy flux of 0.5 m/d and at a temperature of 30 °C; the upstream face is a specified-inflow boundary (the incoming water carries 30 °C; the aquifer temperature at the face is not fixed). Water leaves through a fixed-head boundary at the downstream end (any water entering there would be at 10 °C). Use MODFLOW 6 (GWF + GWE) and report the temperature 50 m downstream of the inflow face after 65 days and after 80 days.

Sand: porosity 0.36; dry bulk density 1.70 g/cm³; specific heat of the solids 840 J/kg/K; thermal conductivity of the solids 3.0 W/m/K and of water 0.6 W/m/K; longitudinal dispersivity 0.5 m. Water: 1000 kg/m³, 4184 J/kg/K.

Numerics: 0.1-m cells, 0.1-day time steps and the TVD advection scheme; units metres and days.

Write answer.json with exactly these keys: "temp_x50m_65d_C", "temp_x50m_80d_C", plus "verified": true|false and "issues": [...] (a list of strings; not graded).

A hot-water storage pit is being built directly on saturated sand. From day 0 its floor will be held at 45 °C; the sand below is initially at a uniform 12 °C and the groundwater is stagnant (no flow at all). Please set up MODFLOW 6 (a groundwater-flow model with no flow, coupled to a GWE heat-transport model) as a 1-D vertical column under the pit floor and tell me the ground temperature 1.0 m and 2.5 m below the floor after 90 days.

Sand data: porosity 0.35; thermal conductivity of the mineral grains 2.9 W/m/K and of water 0.60 W/m/K; grain (particle) density 2650 kg/m³; specific heat of the grains 0.80 kJ/kg/K; water density 1000 kg/m³ and specific heat 4.184 kJ/kg/K.

Model set-up: work in metres and days. The floor temperature acts at depth 0 (a very thin top cell held at 45 °C is fine); make the column at least 30 m deep; use cells no thicker than 5 cm in the upper 6 m and time steps no longer than 0.5 day.

Write answer.json with exactly these keys: "temp_1m_90d_C", "temp_2p5m_90d_C", plus "verified": true|false and "issues": [...] (a list of strings; not graded).

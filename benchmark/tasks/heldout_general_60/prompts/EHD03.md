A borehole temperature log through a 300-m-thick, laterally uniform sedimentary sequence is bent by upward groundwater discharge. Before interpreting it I need the theoretical steady-state profile. The sequence carries a uniform upward Darcy flux of 25 mm per year (vertically, throughout the column). The temperature is fixed at 12 °C at the top (z = 0) and at 32 °C at the base (z = 300 m below the top); water entering at the base is at 32 °C; any water entering at the top would be at 12 °C.

Sediment: porosity 0.20; thermal conductivity of the solids 2.6 W/m/K and of water 0.6 W/m/K; grain density 2700 kg/m³; solids specific heat 850 J/kg/K. Water: 1000 kg/m³, 4184 J/kg/K. Neglect thermal dispersion.

Use MODFLOW 6 (GWF + GWE) as a 1-D vertical column with cells no thicker than 1 m, working in metres and days, and report the steady-state temperatures 100 m and 150 m below the top.

Write answer.json with exactly these keys: "temp_100m_C", "temp_150m_C", plus "verified": true|false and "issues": [...] (a list of strings; not graded).

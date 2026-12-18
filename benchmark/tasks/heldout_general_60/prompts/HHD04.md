A high-temperature aquifer thermal energy storage (HT-ATES) pilot will store 75 °C water through a single well. Forecast the first two annual cycles with MODFLOW 6: GWF with a multi-aquifer well, buoyancy (BUY) and temperature-dependent viscosity (VSC), coupled to GWE with MWE.

Aquifer: confined sand from -100 m to -125 m, Kh = 15 m/d and Kv = 3 m/d (both valid for the native 15 °C water), specific storage 1e-5 1/m, porosity 0.30. It is bounded above and below by 10 m of clay (Kh 1e-4 m/d, Kv 1e-5 m/d, porosity 0.45) that conducts heat. Native temperature 15 °C and initial head 10 m everywhere. Far boundaries (aquifer layers only, at the grid edge): fixed head 10 m, inflowing water at 15 °C.

Heat: volumetric heat capacity of the water-saturated aquifer 2.7 MJ/m³/K and of the saturated clay 2.9 MJ/m³/K; thermal conductivity of the saturated aquifer 2.5 W/m/K and of the saturated clay 1.6 W/m/K; grain density 2650 kg/m³; water 0.6 W/m/K, 4184 J/kg/K; dispersivity 2 m longitudinal, 0.2 m transverse (all directions).

Fluid: density 999.1 kg/m³ at 15 °C with a volumetric thermal expansion coefficient of 4.1e-4 1/K (density linear in temperature, increasing temperature lowers density); viscosity mu = 2.394e-5 x 10^(248.37/(T + 133.15)) Pa s (Voss).

Well: radius 0.2 m at the centre of the grid, screened over the full aquifer, Thiem conductance, no conductive exchange between well bore and aquifer. Each 365.25-day cycle: inject 1200 m³/d of 75 °C water for 120 d, rest 60 d, extract 1200 m³/d for 120 d, rest 65.25 d.

Grid and time: 5-m square cells within 60 m of the well (the well cell is a 5-m cell centred on the well), widths growing by a factor 1.3 beyond that out to at least 500 m; the aquifer in ten 2.5-m layers; the clay above as two layers (8 m on top, then 2 m) and below as two layers (2 m, then 8 m); daily time steps; TVD advection; metres and days.

Report (a) the cycle-2 thermal recovery efficiency, sum(Q dt (T_out - 15)) over the cycle-2 extraction divided by sum(Q dt (75 - 15)) over the cycle-2 injection, using the temperature of the produced water; and (b) the produced-water temperature at the end of the cycle-2 extraction.

Write answer.json with exactly these keys: "recovery_efficiency_cycle2", "production_temp_end_cycle2_C", plus "verified": true|false and "issues": [...] (a list of strings; not graded).

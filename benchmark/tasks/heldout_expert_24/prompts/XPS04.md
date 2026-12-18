Hot-water injection test at the Aldridge sandstone ATES pilot: wellbore response and thermal plume with MODFLOW 6 (GWF + GWE, temperature-dependent density and viscosity).

A 30-day hot-water injection test is planned in the confined Aldridge sandstone. Predict the injection-well water level, the pressure response 30 m away and the thermal plume.

Units: metres, days, degrees C; elevations relative to sea level.
Layering (laterally uniform): cap shale -280 to -300 m (two model layers of 10 m), Aldridge sandstone -300 to -340 m (four layers of 10 m), base shale -340 to -360 m (two layers of 10 m).
Hydraulic properties (for water at 15 C): sandstone Kh 6.0 m/d, Kv 0.6 m/d, specific storage 5e-6 1/m, porosity 0.22; shales K 1e-5 m/d (horizontal and vertical), specific storage 1e-5 1/m, porosity 0.10.
Grid: a square model centred on the injection well. inputs/grid_widths.csv (index, width_m) lists the 93 column widths from west to east; the row widths from north to south are the same list. The centre cell (index 47, 1 m x 1 m) contains the well.
Initial state: hydrostatic at 15 C with head 0 m everywhere. Outer boundary: the outermost ring of cells in every layer has a constant head of 0 m; water entering there is at 15 C.
Injection well IW-1: multi-aquifer well of radius 0.10 m screened through the whole sandstone (-300 to -340 m, one connection per sandstone layer) with a damaged zone (skin) of radius 0.30 m and hydraulic conductivity 0.6 m/d. inputs/injection_schedule.csv (start_day, end_day, rate_m3_per_h, injection_temp_C) gives the injection rate and the temperature of the injected water; the well bore is filled with the injected water. Neglect heat exchange between the well-bore fluid and the casing.
Fluid properties: density 999.1 kg/m3 at 15 C, decreasing linearly by 0.3533 kg/m3 per C; dynamic viscosity 1.138e-3 Pa s at 15 C, varying with temperature according to MODFLOW 6's nonlinear (Voss 1984) relation with its default coefficients (A2 = 10, A3 = 248.37, A4 = 133.15 C). Include both effects everywhere (aquifer, shales, well bore).
Thermal properties: water heat capacity 4,184 J/kg/C and density 1,000 kg/m3 for heat storage; grain heat capacity 840 J/kg/C and grain density 2,650 kg/m3 (all rocks); thermal conductivity of water 0.58 W/m/C and of the solid grains 2.6 W/m/C (all rocks); dispersivity 2.0 m longitudinal and 0.2 m transverse in every direction; TVD advection.
Time: 30 days in three 10-day stress periods following the schedule; time steps of 0.5 d or shorter.

Report in answer.json (end of day 30):
- maw_head_rise_m: rise of the water level in the injection well (the hydraulic head of the well-bore fluid) above its initial value;
- ow1_head_rise_m: rise of the head 30 m east of the well, averaged over the four sandstone layers (interpolate linearly between cell centres along the well's row);
- temp_top_8m_C: temperature 8 m east of the well in the top sandstone layer (-300 to -310 m);
- r_37p5C_mid_m: distance east of the well at which the temperature averaged over the two middle sandstone layers falls to 37.5 C (interpolate linearly between cell centres);
- temp_caprock_4m_C: temperature 4 m east of the well in the lower cap-shale layer (-290 to -300 m).
Write answer.json with exactly these keys (numbers in the units named by the key) plus "verified": true|false (did you verify your model and answer) and "issues": [short strings: problems found in the request or data and what you did about them].

Aldermoor landfill: chloride at compliance piezometer CP-2.

The regulator asks when chloride from the Aldermoor landfill will exceed 250 mg/L at compliance piezometer CP-2, how reliable that date is, and which parameters matter most. Please build a MODFLOW 6 flow and transport model of the vertical section along the flow line through the landfill and CP-2 and report the numbers listed at the end.

Section. The section is 600 m long (x from 0 at the upgradient end), 30 m thick (elevation 0 to 30 m) and 1 m wide. Use 120 columns of 5 m and 30 layers of 1 m. Treat it as fully saturated with constant thickness. Hydraulic conductivity, in all units with a horizontal-to-vertical ratio of 10:
- upper sand, above elevation 14 m: Kh = 1.0e-2 cm/s;
- lower gravelly sand, below 14 m: Kh = 3.0e-2 cm/s;
- a silt lens between elevations 14 m and 18 m from x = 100 m to x = 400 m: Kh = 2.0e-5 cm/s.
Porosity is 0.30 everywhere.

Flow is steady. The head is fixed over the whole thickness at both ends: 31.5 m in the first column and 30.0 m in the last column. Recharge on the top is 250 mm/yr, except under the landfill, between x = 60 m and x = 140 m, where 180 mm/yr infiltrates through the waste. Use 365.25 days per year.

Chloride. The native groundwater has 40 mg/L: this is the initial concentration and also the concentration of the recharge outside the landfill and of the groundwater that enters at the ends of the section. The water that infiltrates through the landfill carries 3,000 mg/L from time zero on. Chloride is conservative (no sorption, no decay). The longitudinal dispersivity is 3 m for every flow direction, the horizontal transverse dispersivity 0.3 m and the vertical transverse dispersivity 0.1 m (as in the dispersion tensor of MT3DMS: it governs the vertical spreading of horizontally flowing water and the transverse spreading of vertically flowing water); the effective molecular diffusion coefficient is 1.0e-9 m2/s. Use the full dispersion tensor including its cross terms and a TVD (higher-order) advection scheme. Simulate 30 years with 36 equal time steps per year.

CP-2 is a short-screened piezometer at x = 452.5 m and elevation 20.5 m: read the concentration of the model cell that contains this point at the end of every time step.

Predictions:
- t250: the time in days at which the concentration at CP-2 first reaches 250 mg/L, by linear interpolation between the time-step values (40 mg/L at time zero);
- c30: the concentration at CP-2 at the end of year 30.

Sensitivities and uncertainty. The uncertain parameters are (1) the Kh of the upper sand, with its vertical K following at the fixed ratio, (2) the porosity, (3) the longitudinal dispersivity, (4) the vertical transverse dispersivity and (5) the infiltration rate through the landfill. Multiply one parameter at a time by 1.02, with the others at their base values, rerun flow and transport and compute the sensitivity per log10 cycle of the parameter,

s = [ y(1.02 p) - y(p) ] / log10(1.02),

for y = t250 and for y = c30. The uncertainty of the parameters is described by the standard deviations of log10(p): 0.15 for the sand K, 0.04 for the porosity, 0.20 for the longitudinal dispersivity, 0.30 for the vertical transverse dispersivity and 0.10 for the landfill infiltration, with correlation coefficients of the log10 values of +0.4 between sand K and porosity and +0.7 between the two dispersivities; all other pairs are uncorrelated. The first-order standard deviation of a prediction is sd = sqrt(s' C s), with s the vector of its five sensitivities and C the covariance matrix of the log10 parameters.

Write `answer.json` in the working directory with exactly these keys: `t250_d` (time at which CP-2 first reaches 250 mg/L, base case), `c30_mgL` (concentration at CP-2 after 30 years, base case), `s_t250_ksand_d` (sensitivity of t250 per log10 cycle of the sand K), `s_t250_porosity_d` (sensitivity of t250 per log10 cycle of the porosity), `s_c30_atv_mgL` (sensitivity of c30 per log10 cycle of the vertical transverse dispersivity), `s_c30_leach_mgL` (sensitivity of c30 per log10 cycle of the landfill infiltration rate), `sd_t250_d` (first-order standard deviation of t250), `sd_c30_mgL` (first-order standard deviation of c30), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.

Salt-water upconing under supply well W-7 on Sandbar Island

The island water utility wants to run its well W-7 as an interim supply for three operating years and needs to know when the pumped water turns salty. Two ways of operating the well are on the table.

Site and data
- Aquifer: sand from elevation 0 ft down to -160 ft (datum: mean sea level). Treat it as confined with a constant saturated thickness; storage can be neglected (the flow field adjusts instantly).
- Horizontal hydraulic conductivity 60 ft/d, except in the shell bed between -40 ft and -50 ft, where it is 240 ft/d. Vertical conductivity is one tenth of the horizontal value everywhere. Porosity 0.25.
- Longitudinal dispersivity 10 ft, transverse dispersivity 1 ft (the same in every transverse direction); no molecular diffusion.
- Water quality at the start: fresh water (0 mg/L chloride) down to -120 ft, sea water (19,000 mg/L chloride) below, with a sharp contact.
- Density: fresh water 62.40 lb/ft3, sea water 63.96 lb/ft3, linear in chloride.
- Model area: a square of 1,360 ft by 1,360 ft with the well in its centre. Along all four sides (the outermost ring of cells, every layer) the aquifer stays in its undisturbed state: these cells keep their initial chloride, and their pressure stays hydrostatic for the initial salinity profile, with a head of +2.00 ft in the fresh water.
- Well W-7: radius 0.5 ft, screened from -20 ft to -50 ft, no skin. Simulate it as a multi-node well: the screened cells are connected through the well bore (well-to-cell conductance from the Thiem equation) and the pumped water is the mixture of what enters the screen.

Operating schedules (an operating year has 360 days)
- A, seasonal: 180 US gallons per minute during the first 150 days of each operating year, pump off for the remaining 210 days, for three operating years (1,080 days).
- B, continuous: 20 US gallons per minute without interruption for the same 1,080 days.

Numerical set-up (report the values of exactly this set-up; do not refine the grid or the time step): 17 columns and 17 rows with the widths 250, 150, 100, 60, 40, 30, 20, 20, 20, 20, 20, 30, 40, 60, 100, 150, 250 ft (the well is in the centre cell, row 9, column 9); 16 layers of 10 ft; time steps of 5 days; TVD advection scheme; dispersion with the full dispersion tensor (the MODFLOW 6 default XT3D formulation, not XT3D_OFF); chloride in mg/L as the transported quantity. Required accuracy: the volumetric budget discrepancy of the flow model must stay below 0.01 % in every time step.

Report
- `days_to_250_seasonal`: schedule A, the number of days after the first start of the pump until the chloride of the pumped water first exceeds 250 mg/L (linear interpolation between the ends of consecutive time steps while the pump is running).
- `cl_end_season2_mgL`: schedule A, chloride of the pumped water at the end of the second pumping season (day 510).
- `days_to_250_continuous`: schedule B, the number of days until the chloride of the pumped water first exceeds 250 mg/L within the 1,080 days.

Write `answer.json` in the working directory with exactly these keys: `days_to_250_seasonal` (days), `cl_end_season2_mgL` (mg/L chloride), `days_to_250_continuous` (days), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.

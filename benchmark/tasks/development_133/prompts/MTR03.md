We are designing pump-and-treat for a TCE plume in an alluvial aquifer that contains many silt lenses. Use MODFLOW 6 (GWF + GWT) through FloPy. Use a one-layer confined plan-view model 600 m (x) by 400 m (y), 12 m thick, 10 m cells. K = 20 m/d except 6 m/d where y > 240 m and x > 150 m, and 45 m/d where 380 < x < 460 m and y < 150 m (by cell centre). The west and east columns are constant heads of 40.0 m and 38.8 m with TCE-free inflow; north and south edges are no-flow. The plume today: 1.2 mg/L TCE in every cell whose centre lies inside the ellipse centred at (250, 200) m with semi-axes 120 m (x) and 50 m (y), zero elsewhere. Tracer tests and cores give: total porosity 0.30; the mobile (flowing) pore water occupies 0.12 of the aquifer volume; the remaining pore water is stagnant and sits in silt lenses that make up 40 % of the aquifer volume. Solute exchange between flowing and stagnant water follows dC_im/dt = alpha (C - C_im) with alpha = 0.8 per year, where C_im is the concentration of the stagnant water. The plume is decades old, so the stagnant water is at the same concentration as the flowing water today. No sorption or degradation. Dispersivities 6 m (longitudinal) and 0.6 m (transverse), no diffusion. Starting now, one extraction well pumps 60 US gpm from the cell centred at (305, 195) m. Use TVD advection and 10-day time steps for 40 years. Use years of 365.25 days. How long until the TCE concentration in the extracted water falls below 5 ug/L (linear interpolation between steps), and what is it after 3 years of pumping? Report answer.json with keys time_to_mcl_5ug_yr (years) and tce_pumped_3yr_ug_per_L (ug/L).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `time_to_mcl_5ug_yr`
- `tce_pumped_3yr_ug_per_L`

Compute every value from MODFLOW 6 output written by your own model run.

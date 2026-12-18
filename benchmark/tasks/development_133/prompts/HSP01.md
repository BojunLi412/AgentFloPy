A coastal town wants to know when its new infiltration gallery will turn brackish. Model a vertical cross-section 1 m wide (per metre of coastline) in MODFLOW 6 with GWF + GWT and density coupling. The confined aquifer lies between -2 m and -42 m (sea level = 0 m) and runs from an inland boundary at x = 0 to the coast at x = 600 m, where its vertical face is in direct contact with the sea (sea level 0.0 m; seawater 35 g/L TDS, density 1025 kg/m3, chloride 19.4 g/L; density varies linearly with TDS from 1000 kg/m3, and chloride is proportional to TDS). Kh = 30 m/d, Kv = 6 m/d, porosity 0.30, longitudinal dispersivity 2.5 m, transverse 0.25 m, molecular diffusion 1e-9 m2/s. Fresh water (0 g/L) enters across the inland face at 27.8 L/s per km of coastline, uniformly over depth. Pumping starts from the natural (pre-development) steady-state salt distribution: the gallery at x = 420 m then extracts 1.2 m3/d per metre of gallery for 20 years, drawing equally from the six 1-m layers between -14 m and -20 m. Use 5 m columns and 1 m layers (120 x 40 cells), 15-day time steps and TVD advection. Report chloride_pumped_year10_mg_per_L (chloride in the pumped water 10 years after pumping starts, mg/L) and time_chloride_exceeds_250_yr (years after pumping starts when the chloride in the pumped water first exceeds 250 mg/L).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `chloride_pumped_year10_mg_per_L`
- `time_chloride_exceeds_250_yr`

Compute every value from MODFLOW 6 output written by your own model run.

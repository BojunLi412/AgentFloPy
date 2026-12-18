A utility is piloting aquifer storage and recovery (ASR) in a brackish confined aquifer. Use MODFLOW 6 (GWF + GWT) through FloPy. Build a 400 m x 400 m model with 5 m cells and three confined layers: 40-35 m, 35-20 m (the storage zone) and 20-15 m. All layers have Kh = 30 m/d, Kv = 3 m/d, specific storage 1e-5 1/m and porosity 0.25. A regional gradient of 0.001 toward +x is maintained by constant heads on the west and east columns (all layers; 60.0 m at the west column centre, decreasing by 0.001 m per m); water entering there is native groundwater with 1,200 mg/L chloride, which is also the initial chloride everywhere. North and south edges are no-flow. The ASR well is in the central cell (row 41, column 41 of 80, counting from the north-west corner) and is screened in the middle layer only. Cycle: inject treated water (60 mg/L chloride) at 0.30 MGD for 120 days, store 30 days (well idle), then recover at 0.30 MGD. Dispersivities: longitudinal 6.5 ft, horizontal transverse 0.65 ft, vertical transverse 0.065 ft; no diffusion. Use transient flow, TVD advection and 1-day time steps. How many days of recovery (counted from the start of recovery) can be pumped before the recovered water reaches 250 mg/L chloride (linear interpolation between steps), and what is the flow-weighted mean chloride concentration of all water recovered up to that moment? Report answer.json with keys recovery_days_to_250mg_L (days) and mean_cl_recovered_mg_per_L (mg/L).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `recovery_days_to_250mg_L`
- `mean_cl_recovered_mg_per_L`

Compute every value from MODFLOW 6 output written by your own model run.

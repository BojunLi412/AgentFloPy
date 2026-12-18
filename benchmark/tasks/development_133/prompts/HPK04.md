Our client owns a former herbicide formulation plant. From January 1975 to January 1995 an unlined process-water lagoon leaked mecoprop into the sand-and-gravel aquifer, and the regulator now wants to know how much mecoprop has reached Cooper Brook and how high the in-stream concentration got. Please set up a MODFLOW 6 groundwater flow + transport model with the brook as an SFR/SFT stream network and report the results below. Time zero is 1 January 1975.

Grid and aquifer: rectangular area 1,500 m west-east (x = 0 to 1,500 m) by 1,000 m south-north (y = 0 to 1,000 m), one layer of 25 m x 25 m cells (40 rows x 60 columns), top 108 m, bottom 78 m, treated as confined (constant transmissivity over the full 30 m). Horizontal K is 45 ft/d, except a silty lens (500 m < x < 1,100 m, y < 300 m) with K = 8 ft/d. Porosity 0.32 (use it as the transport porosity), aquifer grains have a density of 2.65 g/cm3, longitudinal and transverse dispersivity 25 m and 2.5 m, no diffusion. The westernmost column of cells is a fixed head of 104.5 m with clean inflow; the north, south and east edges are no-flow. Areal recharge is 250 mm/yr of clean water everywhere.

Lagoon: footprint 700 m < x < 850 m, 400 m < y < 550 m (36 cells). From 1975 to 1995 it leaked 0.60 m/yr of process water at 3,000 ug/L mecoprop, in addition to the areal recharge; it was closed and backfilled on 1 January 1995 and has added nothing since. Treat groundwater flow as steady within each of the two periods (lagoon on / lagoon off). Mecoprop sorbs linearly with Kd = 0.35 mL/g and biodegrades with a half-life of 10 years in the dissolved phase; mecoprop sorbed to the sediment does not degrade. Nothing reacts in the brook.

Cooper Brook flows north to south through the column of cells spanning x = 1,400-1,425 m: one SFR reach per row (40 reaches, reach 1 in the northernmost row), each 25 m long and 6 m wide, rectangular channel, slope 0.002 m/m, Manning's n = 0.04 (SI, s/m^(1/3)), streambed 0.3 m thick with vertical K = 0.5 m/d. The streambed top at the midpoint of reach i is 101.0 - 0.05 x (i - 0.5) m. Clean water enters reach 1 from upstream at 0.04 m3/s. The gauge is at the outlet of reach 40.

Run transport from 1975 through 2100 with quarterly (0.25-yr) time steps and the TVD advection scheme, starting with no mecoprop anywhere. Report in answer.json:
- cum_mass_to_creek_1975_2030_kg: total mecoprop mass discharged from the aquifer into the brook between 1 Jan 1975 and 1 Jan 2030 (net, all reaches), in kg
- peak_conc_gauge_ug_per_L: the highest mecoprop concentration of the water leaving reach 40 at any time between 1975 and 2100, in ug/L

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `cum_mass_to_creek_1975_2030_kg`
- `peak_conc_gauge_ug_per_L`

Compute every value from MODFLOW 6 output written by your own model run.

Three pumping scenarios for the Elm Street extensometer, 2026 to 2045

We are the groundwater sustainability agency of a small alluvial basin. For our plan update we have to say how much more the aquifer system will compact at our Elm Street extensometer under three scenarios. We hand you our basin model and ask you to run the three scenarios and report the numbers listed at the end.

The model. `inputs/model/` is our MODFLOW 6 model (feet and days) with the basin outline as its active area. Layer 1 is the water-table alluvium with a shallow clay, layers 2 and 3 are the upper and the lower confined aquifer; all three contain compressible clay interbeds, set up in the CSUB package with the effective-stress formulation by our previous consultant. Stress period 1 is a steady state for 2015; stress periods 2 to 31 are the calendar years 2016 to 2045. The years 2016 to 2025 are history as pumped, the years 2026 to 2045 are our baseline projection, in which municipal pumping keeps growing by 1.5 % per year and everything else stays as it is. The four municipal wells M-1 to M-4 are multi-aquifer wells open to layers 2 and 3; irrigation wells pump from layer 1. The grid is georeferenced, and all coordinates below are in the coordinate system of the model. Do not change the grid, the time steps or the solver settings.

One correction for all scenarios. The specific gravities of the sediments were left at the program defaults. Laboratory unit weights are now available and are to be used in all three scenarios: 118 lb/ft3 for moist sediment above the water table and 131 lb/ft3 for saturated sediment (water: 62.4 lb/ft3).

Scenarios for 2026 to 2045:
- A, baseline: the model as delivered.
- B, drought: `inputs/scenario_B.csv` lists for every calendar year a `recharge_factor` and an `irrigation_pumping_factor`. Multiply the recharge of the model and the rates of all irrigation wells by these factors in the given years. Municipal pumping as in A.
- C, in-lieu supply: from 1 January 2031 municipal well M-1 is taken out of service (pump removed, casing left open). Its supply is replaced by the two new shallow wells of `inputs/replacement_wells.csv` (columns `well`, `easting_ft`, `northing_ft`, `layer`, `rate_acre_ft_per_yr`), which pump at their constant rates from 1 January 2031. Everything else as in A.

Observation points:
- Elm Street extensometer: easting 6275650 ft, northing 2197900 ft. It measures the compaction between the top of layer 2 and the base of layer 3, that is the compaction of layers 2 and 3 in the cell that contains it.
- MW-7, a water-table well in layer 1: easting 6271780 ft, northing 2208380 ft.

Report:
- subsidence_A_ft: the compaction measured by the extensometer in scenario A between the end of 2025 and the end of 2045, in ft;
- extra_subsidence_B_ft: that compaction in scenario B minus that in scenario A, in ft;
- change_subsidence_C_ft: that compaction in scenario C minus that in scenario A (negative if scenario C compacts less), in ft;
- watertable_change_C_ft: the head in layer 1 at MW-7 at the end of 2045 in scenario C minus that in scenario A (positive if the water table is higher in C), in ft.

Write `answer.json` in the working directory with exactly these keys: `subsidence_A_ft` (compaction measured by the extensometer in scenario A from the end of 2025 to the end of 2045, ft), `extra_subsidence_B_ft` (the same compaction in scenario B minus scenario A, ft), `change_subsidence_C_ft` (the same compaction in scenario C minus scenario A, ft), `watertable_change_C_ft` (head in layer 1 at MW-7 at the end of 2045 in scenario C minus scenario A, ft), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.

Cinder Lake Wildlife Refuge - drought assessment. We are the state water agency and need numbers for a hearing on the Cinder Creek irrigation right.

The model. `inputs/model/` is our MODFLOW 6 flow and transport model of the Cinder Lake basin (feet and days; dissolved solids, TDS, in mg/L). It has two layers on 36 rows and 30 columns of 600 ft cells inside an irregular basin outline. Cinder Creek enters at the north edge, loses water to the alluvial fan, passes the head gate of the irrigation district and ends in Cinder Lake; the lake spills to an outlet stream that leaves the basin to the south. Creek, canal and outlet stream are in the SFR package, the lake is in the LAK package, the mover hands the creek water to the lake and the lake spill to the outlet stream, and the stream, lake and mover transport packages carry the TDS. Recharge is a time-array series of quarterly arrays. The model runs the five years 2025 to 2029 as 20 quarters of 91.25 days with 3 time steps each, with average climate, and starts from heads, lake stage and concentrations that are in balance with that climate.

Two facts about the basin that every run must respect:
- The lake outlet. Until 2024 the lake was regulated by a gated culvert, which the model still represents as a fixed release. The culvert has been removed. From 2025 on the lake spills freely over the rock sill; represent it with the weir outlet of the lake package, crest 4196.0 ft, width 8 ft.
- The water right. The irrigation district holds the senior right on Cinder Creek: from 1 April to 30 September (the second and third quarter) it diverts 3 cfs at the head gate into its canal, or the whole creek if the creek carries less than that at the gate. It diverts nothing in the first and fourth quarter. The canal is lined and takes the water out of the basin.

Runs.
A. Average climate: the climate inputs of the model as they are.
B. Drought in all five years: recharge from `inputs/drought_recharge_q1.txt` to `_q4.txt` (one array per quarter, 36 rows from north to south and 30 columns from west to east, in inches per quarter; the product covers the whole rectangle, use it for the active cells; the TDS of recharge stays as in the model), and creek inflow (cfs), TDS of the creek inflow (mg/L), lake rainfall and lake evaporation (inches per quarter) from `inputs/drought_climate.csv`. The same four quarterly values apply in each of the five years.
C. As B, with the water right cut by half (1.5 cfs).
Keep the time steps of the model in all runs.

The refuge managers also ask for the smallest cut of the water right, in steps of 10 % (0, 10, ... 100 %), that keeps the lake stage in the drought at or above 4195.5 ft at the end of every time step of the five years.

Please report:
- stage_base_end_ft: lake stage at the end of run A (31 December 2029), ft;
- stage_drop_drought_ft: lake stage at the end of A minus lake stage at the end of B, ft;
- stage_gain_cut_ft: lake stage at the end of C minus lake stage at the end of B, ft;
- lake_tds_rise_mgL: TDS of the lake water at the end of B minus that at the end of A, mg/L;
- creek_to_lake_change_acft: volume of creek water delivered to the lake over the five years in B minus that in A, in acre-ft (1 acre-ft = 43,560 ft3);
- diverted_change_acft: volume diverted into the canal over the five years in B minus that in A, in acre-ft;
- min_cut_pct: the smallest cut asked for by the refuge managers, in percent.

Write `answer.json` in the working directory with exactly these keys: `stage_base_end_ft` (lake stage at the end of run A, ft), `stage_drop_drought_ft` (lake stage at the end of A minus that at the end of B, ft), `stage_gain_cut_ft` (lake stage at the end of C minus that at the end of B, ft), `lake_tds_rise_mgL` (lake TDS at the end of B minus that at the end of A, mg/L), `creek_to_lake_change_acft` (creek water delivered to the lake over five years, B minus A, acre-ft), `diverted_change_acft` (water diverted into the canal over five years, B minus A, acre-ft), `min_cut_pct` (smallest cut of the water right that keeps the lake at or above 4195.5 ft, percent), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.

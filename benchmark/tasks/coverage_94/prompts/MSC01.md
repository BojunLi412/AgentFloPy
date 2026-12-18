The Hollin valley water board needs drought numbers for its alluvial aquifer before the next planning round. Please build a MODFLOW 6 model from the description below and compare three situations.

Aquifer and grid. The valley floor is a rectangle 4.0 km wide (west to east) and 6.0 km long (north to south). Use 30 rows and 20 columns of 200 m square cells and two layers; rows are counted from the north, columns from the west. The top of layer 1 is at 60 m, the bottom of layer 1 at 30 m and the bottom of layer 2 at 5 m (metres above datum), everywhere. Layer 1 is the unconfined alluvium (a water-table layer whose saturated thickness follows the head): horizontal hydraulic conductivity 60 m/d in the channel belt (columns 8 to 13) and 10 m/d on the terraces (columns 1 to 7 and 14 to 20), specific yield 0.20. Layer 2 is older sand, confined, horizontal hydraulic conductivity 4 m/d. In both layers the vertical hydraulic conductivity is one tenth of the horizontal one and the specific storage is 1e-5 per metre. The valley walls in the west and east, the north end and the base are impermeable.

Outflow at the south end. Groundwater leaves the valley through layer 2 only: every cell of row 30 in layer 2 is a general-head boundary with a head of 38.0 m and a conductance of 30 m2/d per cell.

Stream. The Hollin stream runs from north to south in column 10 through all 30 rows, in layer 1: 30 reaches of 200 m, rectangular channel 6 m wide, Manning roughness 0.035 s/m^(1/3), bed slope 0.001, top of the streambed at 47.9 m in the reach of row 1 and 0.2 m lower in each following reach (42.1 m in row 30), streambed 0.5 m thick with a hydraulic conductivity of 0.3 m/d. Use the SFR package, so that the stage follows the discharge. The upstream catchment delivers its water to the first reach; what arrives at the end of reach 30 leaves the model.

Wells. Three supply wells pump from layer 2: P1 (row 8, column 13), P2 (row 16, column 4) and P3 (row 23, column 17).

Situations.
A. Average year, steady state: recharge 180 mm/yr on the whole valley floor, stream inflow 250 L/s, each well 12 L/s.
B. Drought: starts from the steady state of A and lasts two years. Recharge 63 mm/yr, stream inflow 90 L/s, wells as in A.
C. Drought with emergency pumping: as B, but from the start of the second drought year P2 and P3 pump 25 L/s each; P1 stays at 12 L/s.

A year has 365 days. Simulate each drought year as one stress period with 24 time steps of equal length. "End of B" and "end of C" mean the last time step of the second drought year.

Please report:
- outflow_base_Ls: discharge of the stream leaving reach 30 in situation A, in L/s;
- gain_change_drought_Ls: the net gain of the stream from groundwater, summed over all 30 reaches (groundwater flowing into the stream minus stream water leaking into the aquifer), at the end of B minus the same quantity in A, in L/s (negative if the stream gains less);
- depletion_emergency_Ls: discharge leaving reach 30 at the end of B minus the discharge leaving reach 30 at the end of C, in L/s;
- drawdown_obs_m: head in layer 1 at row 12, column 15 in situation A minus the head in the same cell at the end of C, in m.

Write `answer.json` in the working directory with exactly these keys: `outflow_base_Ls` (stream discharge leaving reach 30 in situation A, L/s), `gain_change_drought_Ls` (net stream gain from groundwater at the end of B minus that in A, L/s), `depletion_emergency_Ls` (discharge leaving reach 30 at the end of B minus that at the end of C, L/s), `drawdown_obs_m` (head decline in layer 1, row 12, column 15 from A to the end of C, m), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.

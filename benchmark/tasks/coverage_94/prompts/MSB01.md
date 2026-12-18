Subsidence check for our two new production wells (hospital site)

We are the water utility of a small town in an alluvial valley. Two production wells in the deep confined aquifer go on line next year, and the regional hospital stands between them. Before that we need an estimate of the land subsidence at the hospital, and of how much of it would remain if we later had to shut the wells down. Please build a MODFLOW 6 model as described below and report the three numbers listed at the end.

Model area and grid. A rectangle 12 km east-west by 9 km north-south, 40 columns by 30 rows of 300 m square cells. Rows are counted from the north, columns from the west. Three flat layers: the top of layer 1 (land surface) is at 45 m above datum, the layer bottoms are at 15 m, 5 m and -55 m.

Layer 1, water-table aquifer (unconfined): horizontal hydraulic conductivity 6 m/d, vertical 0.6 m/d, specific yield 0.15, porosity 0.28. Its skeleton is taken as incompressible (no compaction in layer 1).

Layer 2, confining clay (confined, 10 m thick): horizontal hydraulic conductivity 1e-3 m/d, vertical 4e-5 m/d. The clay is compressible over its full thickness: elastic skeletal specific storage 8e-6 1/m, inelastic skeletal specific storage 4e-4 1/m, porosity 0.42.

Layer 3, confined sand and gravel (60 m thick): horizontal hydraulic conductivity 9 m/d in a buried channel that runs north-south through the whole model in columns 15 to 24, and 2.5 m/d everywhere else; vertical conductivity one tenth of the horizontal value. The sand has an elastic skeletal specific storage of 3e-6 1/m and a porosity of 0.28. Thin clay interbeds are spread through the layer; their aggregate thickness is 6 m inside the channel and 15 m outside it. Interbed clay: elastic skeletal specific storage 6e-6 1/m, inelastic skeletal specific storage 2.5e-4 1/m, porosity 0.42. The interbeds are thin enough to drain without delay.

Boundaries. In layer 1 the head is fixed at 40 m along the whole west edge (column 1) and at 33 m along the whole east edge (column 40, a river). All other edges and the base of the model are no-flow. Recharge of 6e-5 m/d enters layer 1 everywhere.

Wells (layer 3): W1 in row 12, column 17 pumps 38 L/s; W2 in row 19, column 22 pumps 26 L/s. Both pump continuously for 12 years and are then shut down; simulate 8 further years of recovery. Use 365.25 days per year.

Starting condition. Before pumping the system is in steady state with the same boundaries and recharge and no wells. Subsidence and drawdown are measured from this pre-development state.

Compaction. Use the CSUB package with the head-based formulation (skeletal specific storage values that stay constant in time). Represent the layer-2 clay (whole layer thickness) and the layer-3 interbeds (aggregate thickness) as no-delay interbeds. Earlier water-level lows have pre-stressed the clays: the preconsolidation head of the layer-2 clay and of the layer-3 interbeds lies 4 m below the pre-development head of the same cell. Include the compressibility of water (4.65e-10 1/Pa).

Time steps. 60 steps in the pumping period and 40 steps in the recovery period, each step 1.08 times as long as the one before, are fine enough.

Report for the hospital cell (row 15, column 20):
- subsidence_end_pumping_mm: land subsidence at the end of the 12 years of pumping, that is the sum of the compaction of all three layers at that cell since the pre-development state, in mm;
- residual_subsidence_mm: the same sum at the end of the 8 recovery years, in mm;
- drawdown_l3_hospital_m: pre-development head minus the head at the end of pumping, in layer 3, in m.

Write `answer.json` in the working directory with exactly these keys: `subsidence_end_pumping_mm` (land subsidence at the hospital cell at the end of the 12 years of pumping, mm), `residual_subsidence_mm` (land subsidence at the hospital cell at the end of the 8 recovery years, mm), `drawdown_l3_hospital_m` (drawdown in layer 3 at the hospital cell at the end of pumping, m), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.

Market Square station: subsidence history and rebound after the wellfield shutdown

We are designing an underground station at Market Square for the city's transit authority. The industrial wellfield next to it has lowered the water levels in the deep aquifer for decades and will be shut down for good on 1 January 2031. For the design we need the compaction that has taken place since the survey of 1 January 2000, and what the ground will do after the shutdown: the structural team would like to assume that the surface comes back to within 50 mm of its level of 2000. Please build a MODFLOW 6 model as described below and report the numbers listed at the end. Work in metres and days.

Grid and layers. A rectangle 7.2 km east-west by 5.6 km north-south, 36 columns by 28 rows of 200 m square cells; rows are counted from the north, columns from the west. Three flat layers: land surface (top of layer 1) at 8 m above sea level, layer bottoms at -12 m, -22 m and -72 m.
- Layer 1, sand (unconfined): hydraulic conductivity 25 m/d horizontal and 2.5 m/d vertical, specific yield 0.20, void ratio 0.55, incompressible skeleton.
- Layer 2, soft clay (confined, 10 m): hydraulic conductivity 1e-3 m/d horizontal and 2e-4 m/d vertical. It compacts over its whole thickness without delay: compression index 0.30, recompression index 0.03, void ratio 1.10.
- Layer 3, deep aquifer (confined, 50 m): hydraulic conductivity 3 m/d horizontal and 0.3 m/d vertical. Sand: recompression index 0.004, void ratio 0.55. Everywhere in the layer there are two clay beds of 6 m each that drain slowly to the sand on both of their faces (delay interbeds): vertical hydraulic conductivity 3e-6 m/d, compression index 0.20, recompression index 0.02, void ratio 0.85.

Unit weights from the site investigation, for all layers: 16.5 kN/m3 for moist sediment above the water table, 18.6 kN/m3 for saturated sediment; water 9.81 kN/m3. Include the compressibility of water (4.65e-10 1/Pa).

Compaction model. CSUB package with the effective-stress formulation and with compression and recompression indices as given above (the oedometer values; the void ratios are the initial ones).

Boundaries. In layer 1 the head is fixed at 4.0 m along the whole west edge (column 1, the river) and at 3.0 m along the whole east edge (column 36, a canal). In layer 3 every cell of the east edge (column 36) has a general-head boundary with a head of 5.0 m and a conductance of 20 m2/d. All other edges and the base are no-flow. Recharge to layer 1 is 1.2e-4 m/d everywhere.

Wells (layer 3): PW-1 in row 10, column 14; PW-2 in row 14, column 20; PW-3 in row 17, column 15. `inputs/pumping_record.csv` gives the mean pumping rate of each well for every calendar year from 2000 to 2025 (columns `year`, `pw1_m3_per_h`, `pw2_m3_per_h`, `pw3_m3_per_h`); each value applies to the whole of its year. From 2026 to the end of 2030 the wells keep their rates of 2025; from 1 January 2031 they are off. Simulate from 1 January 2000 to the end of 2080, with years of 365.25 days.

State on 1 January 2000.
- The aquifers and the layer-2 clay are in steady state with the pumping rates of the year 2000.
- The preconsolidation stress of the layer-2 clay is 20 kPa above its effective stress of that day.
- The clay beds of layer 3 are not in equilibrium. They still hold the pore pressure of the 1980s, when the wellfield pumped 40 % of its year-2000 rates and the system was in steady state with that: on 1 January 2000 the head throughout each bed equals the layer-3 head of that earlier steady state in the same cell (same boundaries and recharge). The beds have never carried a higher effective stress than they do at this pore pressure, that is, they are normally consolidated at their own pore pressure.

Accuracy. Choose time steps short enough that halving them changes the reported numbers by less than 0.5 %, and keep the percent discrepancy of the volumetric budget below 0.1 % in every time step.

Report for the cell of Market Square (row 13, column 17). Subsidence is the sum of the compaction of all layers in that cell since 1 January 2000.
- compaction_l2_2025_mm: compaction of layer 2 from 1 January 2000 to the end of 2025, in mm;
- compaction_l3_2025_mm: compaction of layer 3 (sand and clay beds together) over the same time, in mm;
- days_to_100mm: number of days after 1 January 2000 at which the subsidence first reached 100 mm (linear interpolation between the time steps just before and just after);
- residual_subsidence_2080_mm: the subsidence at the end of 2080, in mm;
- days_after_shutdown_back_to_50mm: number of days after the shutdown of 1 January 2031 at which the subsidence has fallen back to 50 mm or less, within the simulated time.

Write `answer.json` in the working directory with exactly these keys: `compaction_l2_2025_mm` (compaction of layer 2 at Market Square from 1 January 2000 to the end of 2025, mm), `compaction_l3_2025_mm` (compaction of layer 3 at Market Square from 1 January 2000 to the end of 2025, mm), `days_to_100mm` (days after 1 January 2000 at which the subsidence at Market Square first reached 100 mm), `residual_subsidence_2080_mm` (subsidence at Market Square at the end of 2080, mm), `days_after_shutdown_back_to_50mm` (days after the shutdown of 1 January 2031 at which the subsidence at Market Square has fallen back to 50 mm or less), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
